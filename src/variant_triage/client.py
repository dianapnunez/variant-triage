"""Ensembl VEP REST API client with SQLite caching and rate-limit retries."""

import json
import sqlite3
import time
from pathlib import Path
import requests
from variant_triage.models import Variant


class EnsemblVEPClient:
    """Query the Ensembl VEP REST API and cache responses in a local SQLite database."""

    BASE_URLS = {
        "hg38": "https://rest.ensembl.org",
        "GRCh38": "https://rest.ensembl.org",
        "hg19": "https://grch37.rest.ensembl.org",
        "GRCh37": "https://grch37.rest.ensembl.org",
    }

    def __init__(
        self,
        assembly: str = "hg38",
        cache_path: str | Path = "vep_cache.sqlite",
        session: requests.Session | None = None,
        max_retries: int = 3,
    ) -> None:
        """Initialize the VEP client for a target genome assembly and SQLite cache path.

        @param assembly: human genome assembly build ('hg38', 'GRCh38', 'hg19', or 'GRCh37')
        @param cache_path: filesystem path to the SQLite cache file
        @param session: optional requests.Session instance for HTTP connection reuse or mocking
        @param max_retries: maximum retry attempts when receiving HTTP 429 rate limits
        """
        if assembly not in self.BASE_URLS:
            raise ValueError(f"Unsupported assembly: {assembly}. Use hg38 or hg19.")
        self.assembly = assembly
        self.base_url = self.BASE_URLS[assembly]
        self.cache_path = Path(cache_path)
        self.session = session or requests.Session()
        self.max_retries = max_retries
        self._init_db()

    def _init_db(self) -> None:
        """Create the SQLite cache table if it does not already exist."""
        with sqlite3.connect(self.cache_path) as conn:
            conn.execute(
                """
                CREATE TABLE IF NOT EXISTS vep_cache (
                    assembly TEXT NOT NULL,
                    region TEXT NOT NULL,
                    response_json TEXT NOT NULL,
                    PRIMARY KEY (assembly, region)
                )
                """
            )

    def _get_cached(self, region: str) -> dict | None:
        """Retrieve a cached VEP annotation payload for a region if available.

        @param region: Ensembl-formatted variant region string
        @return: decoded JSON dictionary if found in cache, otherwise None
        """
        with sqlite3.connect(self.cache_path) as conn:
            row = conn.execute(
                "SELECT response_json FROM vep_cache WHERE assembly = ? AND region = ?",
                (self.assembly, region),
            ).fetchone()
        return json.loads(row[0]) if row else None

    def _set_cached(self, region: str, payload: dict) -> None:
        """Store or overwrite a VEP annotation payload in the SQLite cache.

        @param region: Ensembl-formatted variant region string
        @param payload: decoded VEP annotation dictionary to serialize and save
        """
        with sqlite3.connect(self.cache_path) as conn:
            conn.execute(
                "INSERT OR REPLACE INTO vep_cache (assembly, region, response_json) "
                "VALUES (?, ?, ?)",
                (self.assembly, region, json.dumps(payload)),
            )

    def clear_cache(self) -> int:
        """Delete all cached VEP entries for the active genome assembly.

        @return: number of cached rows removed from SQLite
        """
        with sqlite3.connect(self.cache_path) as conn:
            cursor = conn.execute(
                "DELETE FROM vep_cache WHERE assembly = ?",
                (self.assembly,),
            )
            return cursor.rowcount

    def annotate(self, variants: list[Variant]) -> dict[str, dict]:
        """Annotate a list of Variant records using cached or live Ensembl VEP data.

        @param variants: list of Variant objects to annotate
        @return: mapping from Ensembl region strings to their VEP response dictionaries
        """
        results: dict[str, dict] = {}
        missing_regions: list[str] = []

        for variant in variants:
            region = variant.ensembl_vep_region
            cached = self._get_cached(region)
            if cached is not None:
                results[region] = cached
            elif region not in missing_regions:
                missing_regions.append(region)

        if missing_regions:
            fetched = self._post_vep_batch(missing_regions)
            for item in fetched:
                region = item.get("input")
                if region:
                    self._set_cached(region, item)
                    results[region] = item

        return results

    def _post_vep_batch(self, regions: list[str]) -> list[dict]:
        """Send a batch POST request to the Ensembl VEP region endpoint with 429 retries.

        @param regions: list of uncached Ensembl region strings to query
        @return: list of VEP annotation dictionaries returned by the API
        """
        url = f"{self.base_url}/vep/human/region"
        headers = {"Content-Type": "application/json", "Accept": "application/json"}

        for _attempt in range(self.max_retries):
            response = self.session.post(
                url,
                headers=headers,
                json={"variants": regions},
                timeout=30,
            )
            if response.status_code == 429:
                wait_seconds = float(response.headers.get("Retry-After", 1.0))
                time.sleep(wait_seconds)
                continue
            response.raise_for_status()
            return response.json()

        raise RuntimeError(f"Ensembl VEP rate limit exceeded after {self.max_retries} retries")
