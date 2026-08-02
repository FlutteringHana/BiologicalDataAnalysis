from __future__ import annotations

import json
from typing import Any
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from .config import NCBIConfig
from .rate_limit import RateLimiter


class NCBIClient:
    BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

    def __init__(self, config: NCBIConfig, limiter: RateLimiter) -> None:
        self.config = config
        self.limiter = limiter
        self.api_key = config.resolved_api_key

    @property
    def has_api_key(self) -> bool:
        return bool(self.api_key)

    def _common_params(self) -> dict[str, str]:
        params = {"tool": self.config.tool}
        if self.config.email:
            params["email"] = self.config.email
        if self.api_key:
            params["api_key"] = self.api_key
        return params

    def _get_text(self, endpoint: str, params: dict[str, Any]) -> str:
        merged = {**params, **self._common_params()}
        url = f"{self.BASE_URL}/{endpoint}?{urlencode(merged, doseq=True)}"
        request = Request(url, headers={"User-Agent": self.config.tool})
        self.limiter.wait()
        with urlopen(request, timeout=60) as response:
            return response.read().decode("utf-8", errors="replace")

    def esearch(self, db: str, term: str, retmax: int, sort: str) -> dict[str, Any]:
        text = self._get_text(
            "esearch.fcgi",
            {
                "db": db,
                "term": term,
                "retmax": retmax,
                "sort": sort,
                "retmode": "json",
            },
        )
        return json.loads(text)

    def esummary(self, db: str, ids: list[str]) -> dict[str, Any]:
        text = self._get_text(
            "esummary.fcgi",
            {"db": db, "id": ",".join(ids), "retmode": "json"},
        )
        return json.loads(text)

    def efetch(self, db: str, ids: list[str], rettype: str, retmode: str) -> str:
        return self._get_text(
            "efetch.fcgi",
            {
                "db": db,
                "id": ",".join(ids),
                "rettype": rettype,
                "retmode": retmode,
            },
        )
