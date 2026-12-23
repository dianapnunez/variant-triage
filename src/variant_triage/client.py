import json
import sqlite3
import time
from pathlib import Path
import requests
from variant_triage.models import Variant

class EnsemblVEPClient:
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
        if assembly not in self.BASE_URLS:
            raise ValueError(f"Unsupported assembly: {assembly}. Use hg38 or hg19.")
        self.assembly = assembly
        self.base_url = self.BASE_URLS[assembly]
        self.cache_path = Path(cache_path)
        self.session = session or requests.Session()
        self.max_retries = max_retries
        self._init_db()

    def _init_db(self) -> None:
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
        with sqlite3.connect(self.cache_path) as conn:
            row = conn.execute(
                "SELECT response_json FROM vep_cache WHERE assembly = ? AND region = ?",
                (self.assembly, region),
            ).fetchone()
        return json.loads(row[0]) if row else None

    def _set_cached(self, region: str, payload: dict) -> None:
        with sqlite3.connect(self.cache_path) as conn:
            conn.execute(
                "INSERT OR REPLACE INTO vep_cache (assembly, region, response_json) VALUES (?, ?, ?)",
                (self.assembly, region, json.dumps(payload)),
            )

    def annotate(self, variants: list[Variant]) -> dict[str, dict]:
        results: dict[str, dict] = {}
        missing_regions: list[str] = []

        for v in variants:
            region = v.ensembl_vep_region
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
        url = f"{self.base_url}/vep/human/region"
        headers = {"Content-Type": "application/json", "Accept": "application/json"}

        for attempt in range(self.max_retries):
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
