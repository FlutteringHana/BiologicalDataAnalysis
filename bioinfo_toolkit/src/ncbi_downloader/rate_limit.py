from __future__ import annotations

import time

from .config import RateLimitConfig


class RateLimiter:
    def __init__(self, config: RateLimitConfig, has_api_key: bool) -> None:
        requests_per_second = (
            config.with_api_key_requests_per_second
            if has_api_key
            else config.without_api_key_requests_per_second
        )
        safe_rate = max(0.1, requests_per_second * config.safety_factor)
        self.interval_seconds = 1.0 / safe_rate
        self._last_request_at = 0.0

    def wait(self) -> None:
        now = time.monotonic()
        elapsed = now - self._last_request_at
        if elapsed < self.interval_seconds:
            time.sleep(self.interval_seconds - elapsed)
        self._last_request_at = time.monotonic()
