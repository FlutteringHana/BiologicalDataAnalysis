from __future__ import annotations

import json
import shutil
from typing import Any
from urllib.request import Request, urlopen

from .config import NCBIConfig
from .rate_limit import RateLimiter


def _to_plain_json(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _to_plain_json(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_to_plain_json(item) for item in value]
    if isinstance(value, tuple):
        return [_to_plain_json(item) for item in value]
    return str(value) if value.__class__.__module__.startswith("Bio.") else value


class NCBIClient:
    def __init__(self, config: NCBIConfig, limiter: RateLimiter) -> None:
        self.config = config
        self.limiter = limiter
        self.api_key = config.resolved_api_key
        try:
            from Bio import Entrez
        except ImportError as exc:
            raise RuntimeError(
                "Biopython is required. Install it with `pip install biopython` "
                "or recreate the conda env from environment.yml."
            ) from exc
        self.entrez = Entrez
        self.entrez.tool = config.tool
        self.entrez.email = config.email or None
        if self.api_key:
            self.entrez.api_key = self.api_key

    @property
    def has_api_key(self) -> bool:
        return bool(self.api_key)

    def _read_text(self, handle: Any) -> str:
        data = handle.read()
        if isinstance(data, bytes):
            return data.decode("utf-8", errors="replace")
        return data

    def esearch(self, db: str, term: str, retmax: int, sort: str) -> dict[str, Any]:
        self.limiter.wait()
        with self.entrez.esearch(
            db=db,
            term=term,
            retmax=retmax,
            sort=sort,
            retmode="json",
        ) as handle:
            text = self._read_text(handle)
        return json.loads(text)

    def esummary(self, db: str, ids: list[str]) -> dict[str, Any]:
        self.limiter.wait()
        with self.entrez.esummary(db=db, id=",".join(ids), retmode="json") as handle:
            text = self._read_text(handle)
        return json.loads(text)

    def elink(self, dbfrom: str, db: str, ids: list[str]) -> list[dict[str, Any]]:
        self.limiter.wait()
        with self.entrez.elink(dbfrom=dbfrom, db=db, id=",".join(ids)) as handle:
            return _to_plain_json(self.entrez.read(handle))

    def efetch(self, db: str, ids: list[str], rettype: str, retmode: str) -> str:
        self.limiter.wait()
        with self.entrez.efetch(
            db=db,
            id=",".join(ids),
            rettype=rettype,
            retmode=retmode,
        ) as handle:
            return self._read_text(handle)

    def download_url(self, url: str, output_path: str) -> None:
        request: str | Request
        if url.lower().startswith(("http://", "https://")):
            request = Request(url, headers={"User-Agent": self.config.tool})
        else:
            request = url
        self.limiter.wait()
        with urlopen(request, timeout=120) as response, open(output_path, "wb") as handle:
            shutil.copyfileobj(response, handle)
