#!/usr/bin/env python3
"""NCBI Datasets HTTP helper with rate limiting, retries, backoff, and jitter.

NCBI asks for at most ~3 requests/second without an API key and ~10 with one.
A transient 429/5xx must not be treated as "this genome does not exist".
"""

from __future__ import annotations

import json
import os
import random
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Optional


RETRYABLE_STATUS = {408, 425, 429, 500, 502, 503, 504}


class NcbiRequestError(Exception):
    """Raised when an NCBI request fails after retries."""

    def __init__(self, url: str, message: str, status: Optional[int] = None):
        super().__init__(message)
        self.url = url
        self.status = status


class NcbiClient:
    def __init__(
        self,
        api_key: Optional[str] = None,
        max_retries: int = 6,
        timeout: int = 60,
    ):
        self.api_key = api_key or os.environ.get("NCBI_API_KEY") or ""
        self.max_retries = max_retries
        self.timeout = timeout
        self.min_interval = 0.11 if self.api_key else 0.34
        self._last_request = 0.0

    def _throttle(self) -> None:
        elapsed = time.time() - self._last_request
        if elapsed < self.min_interval:
            time.sleep(self.min_interval - elapsed)

    def _with_api_key(self, url: str) -> str:
        if not self.api_key:
            return url
        parts = urllib.parse.urlsplit(url)
        query = urllib.parse.parse_qsl(parts.query, keep_blank_values=True)
        if not any(k == "api_key" for k, _ in query):
            query.append(("api_key", self.api_key))
        return urllib.parse.urlunsplit(
            (parts.scheme, parts.netloc, parts.path, urllib.parse.urlencode(query), parts.fragment)
        )

    def get(self, url: str, timeout: Optional[int] = None, accept: str = "application/json") -> bytes:
        url = self._with_api_key(url)
        last_error = "unknown error"
        last_status = None
        for attempt in range(1, self.max_retries + 1):
            self._throttle()
            req = urllib.request.Request(
                url,
                headers={
                    "Accept": accept,
                    "User-Agent": "species-id-nf/1.0.1",
                },
            )
            try:
                self._last_request = time.time()
                with urllib.request.urlopen(req, timeout=timeout or self.timeout) as resp:
                    if resp.status == 200:
                        return resp.read()
                    last_status = resp.status
                    last_error = f"HTTP {resp.status}"
                    if resp.status not in RETRYABLE_STATUS:
                        raise NcbiRequestError(url, last_error, resp.status)
            except urllib.error.HTTPError as exc:
                last_status = exc.code
                last_error = f"HTTP {exc.code}"
                if exc.code in {400, 404}:
                    raise NcbiRequestError(url, last_error, exc.code) from exc
                if exc.code not in RETRYABLE_STATUS:
                    raise NcbiRequestError(url, last_error, exc.code) from exc
                retry_after = exc.headers.get("Retry-After") if exc.headers else None
                if retry_after:
                    try:
                        time.sleep(min(60.0, float(retry_after)))
                        continue
                    except ValueError:
                        pass
            except NcbiRequestError:
                raise
            except Exception as exc:
                last_error = str(exc)

            # Exponential backoff with full jitter.
            sleep_for = min(30.0, (2 ** (attempt - 1)) * 0.5)
            sleep_for = random.uniform(0, sleep_for) + 0.1
            time.sleep(sleep_for)

        raise NcbiRequestError(url, f"{last_error} after {self.max_retries} attempts", last_status)

    def get_json(self, url: str) -> dict[str, Any]:
        raw = self.get(url, timeout=30, accept="application/json")
        return json.loads(raw.decode("utf-8"))
