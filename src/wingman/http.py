# SPDX-License-Identifier: GPL-3.0-or-later
"""HTTP layer: per-host rate limiting, retries, an on-disk SQLite cache, offline mode.

See SPEC.md section 3, "Cross-cutting requirements". The cache is keyed per
item (endpoint, ID, options, release namespace), not per request, so a batch
POST is stored as one entry per ID. The same cache file, opened read-only in
offline mode, is the test fixture format.
"""

from __future__ import annotations

import json
import os
import sqlite3
import threading
import time
import zlib
from collections import Counter
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Self
from urllib.parse import parse_qsl, urlencode, urlsplit, urlunsplit

import httpx
import platformdirs

from wingman import __version__

USER_AGENT = f"wingman/{__version__}"
CACHE_FILENAME = "http_cache.sqlite"

# Requests per second, per host (SPEC.md section 2).
HOST_RATES: dict[str, float] = {
    "www.alliancegenome.org": 3,
    "fms.alliancegenome.org": 3,
    "rest.ensembl.org": 10,
    "api.flybase.org": 3,
    "s3ftp.flybase.org": 3,
    "eutils.ncbi.nlm.nih.gov": 3,
}
DEFAULT_RATE = 3.0
NCBI_HOST = "eutils.ncbi.nlm.nih.gov"
NCBI_KEY_RATE = 10.0

RETRY_STATUS = {408, 429, 500, 502, 503, 504}
PRIVATE_PARAMS = {"api_key", "email"}  # never written to the cache or the log
MAX_RETRY_AFTER = 120.0


class HttpError(Exception):
    """A request failed in a way that must not be cached (transport, 429, 5xx, bad body)."""


class CacheMiss(HttpError):
    """Offline mode and the item is not in the cache."""


class CacheError(Exception):
    """The cache file cannot be opened, read or written (permissions, not a database).

    Not an ``HttpError``: it is a problem with the setup, not with one request, so
    it ends a batch instead of failing one query.
    """


@dataclass(frozen=True)
class Key:
    """Cache key for one item."""

    endpoint: str  # e.g. "alliance.gene"
    item: str  # the ID or query the entry is about
    options: str = ""  # anything else that changes the answer, e.g. "type=cds"
    namespace: str = ""  # data release, so a new release does not reuse old entries

    def __str__(self) -> str:
        return f"{self.endpoint}|{self.item}|{self.options}|{self.namespace}"


@dataclass(frozen=True)
class Result:
    """One item's answer. ``ok`` is False for a cached or fresh negative result."""

    ok: bool
    data: Any  # parsed JSON, or str for text; None when not ok
    reason: str | None  # why it is negative, e.g. "http_404", "not_returned"
    from_cache: bool
    url: str
    fetched_at: float  # epoch seconds

    @property
    def retrieved(self) -> str:
        """Retrieval date, ISO format (UTC)."""
        return datetime.fromtimestamp(self.fetched_at, UTC).date().isoformat()


# --------------------------------------------------------------------- rate limiting


class RateLimiter:
    """Spaces calls at least ``1 / rate`` seconds apart. Safe across threads."""

    def __init__(
        self,
        rate: float,
        clock: Callable[[], float] = time.monotonic,
        sleep: Callable[[float], None] = time.sleep,
    ) -> None:
        self.interval = 1.0 / rate
        self._clock = clock
        self._sleep = sleep
        self._lock = threading.Lock()
        self._next = 0.0

    def wait(self) -> None:
        with self._lock:
            now = self._clock()
            start = max(now, self._next)
            self._next = start + self.interval
        if start > now:
            self._sleep(start - now)


_limiters: dict[tuple[str, float], RateLimiter] = {}
_limiters_lock = threading.Lock()


def host_rate(host: str) -> float:
    if host == NCBI_HOST and os.environ.get("NCBI_API_KEY"):
        return NCBI_KEY_RATE
    return HOST_RATES.get(host, DEFAULT_RATE)


def limiter_for(host: str) -> RateLimiter:
    """The process-wide limiter for a host, shared by every client and thread."""
    key = (host, host_rate(host))
    with _limiters_lock:
        if key not in _limiters:
            _limiters[key] = RateLimiter(key[1])
        return _limiters[key]


def ncbi_params() -> dict[str, str]:
    """NCBI credentials as request parameters. Empty unless the user set them."""
    params = {}
    if key := os.environ.get("NCBI_API_KEY"):
        params["api_key"] = key
    if email := os.environ.get("NCBI_EMAIL"):
        params["email"] = email
        params["tool"] = "wingman"
    return params


# ----------------------------------------------------------------------------- cache


def resolve_cache_dir(cache_dir: str | os.PathLike[str] | None = None) -> Path:
    """``cache_dir``, then ``WINGMAN_CACHE_DIR``, then the per-user cache directory."""
    if cache_dir is not None:
        return Path(cache_dir)
    if env := os.environ.get("WINGMAN_CACHE_DIR"):
        return Path(env)
    return Path(platformdirs.user_cache_dir("wingman"))


@dataclass(frozen=True)
class _Entry:
    ok: bool
    reason: str | None
    kind: str
    body: bytes | None
    url: str
    fetched_at: float


class Cache:
    """SQLite store of per-item entries. One connection per thread; safe across processes."""

    def __init__(self, path: Path, readonly: bool = False) -> None:
        self.path = path
        self.readonly = readonly
        self._local = threading.local()
        if not readonly:
            try:
                path.parent.mkdir(parents=True, exist_ok=True)
                with self._conn() as conn:
                    conn.execute(
                        "CREATE TABLE IF NOT EXISTS entries ("
                        "key TEXT PRIMARY KEY, ok INTEGER NOT NULL, reason TEXT, "
                        "kind TEXT NOT NULL, body BLOB, url TEXT NOT NULL, "
                        "fetched_at REAL NOT NULL)"
                    )
            except (OSError, sqlite3.Error) as e:
                raise self._error("open", e) from e

    def _error(self, action: str, error: Exception) -> CacheError:
        return CacheError(f"cannot {action} the HTTP cache {self.path}: {error}. Use another "
                          "directory (--cache-dir or WINGMAN_CACHE_DIR), or delete the file "
                          "if it is damaged")

    def _conn(self) -> sqlite3.Connection:
        conn = getattr(self._local, "conn", None)
        if conn is None:
            if self.readonly:
                conn = sqlite3.connect(f"{self.path.resolve().as_uri()}?mode=ro", uri=True)
            else:
                conn = sqlite3.connect(self.path, timeout=30.0)
            self._local.conn = conn
        return conn

    def get(self, key: Key) -> _Entry | None:
        if self.readonly and not self.path.is_file():
            return None
        try:
            row = self._conn().execute(
                "SELECT ok, reason, kind, body, url, fetched_at FROM entries WHERE key = ?",
                (str(key),),
            ).fetchone()
            if row is None:
                return None
            body = zlib.decompress(row[3]) if row[3] is not None else None
        except (OSError, sqlite3.Error, zlib.error) as e:
            raise self._error("read", e) from e
        return _Entry(bool(row[0]), row[1], row[2], body, row[4], row[5])

    def put(self, key: Key, entry: _Entry) -> None:
        body = zlib.compress(entry.body, 9) if entry.body is not None else None
        try:
            with self._conn() as conn:
                conn.execute(
                    "INSERT OR REPLACE INTO entries VALUES (?, ?, ?, ?, ?, ?, ?)",
                    (str(key), int(entry.ok), entry.reason, entry.kind, body, entry.url,
                     entry.fetched_at),
                )
        except (OSError, sqlite3.Error) as e:
            raise self._error("write", e) from e

    def close(self) -> None:
        conn = getattr(self._local, "conn", None)
        if conn is not None:
            conn.close()
            self._local.conn = None


# ---------------------------------------------------------------------------- client

Validator = Callable[[Any], str | None]


class Client:
    """Cached, rate-limited HTTP access.

    ``offline`` never touches the network and raises ``CacheMiss`` for an item
    that is not cached. ``refresh`` fetches every item again, once per client.
    """

    def __init__(
        self,
        cache_dir: str | os.PathLike[str] | None = None,
        *,
        offline: bool = False,
        refresh: bool = False,
        transport: httpx.BaseTransport | None = None,
        max_tries: int = 4,
        sleep: Callable[[float], None] = time.sleep,
        limiter: Callable[[str], RateLimiter] = limiter_for,
    ) -> None:
        if offline and refresh:
            raise ValueError("offline and refresh cannot be combined")
        self.offline = offline
        self.refresh = refresh
        self.cache = Cache(resolve_cache_dir(cache_dir) / CACHE_FILENAME, readonly=offline)
        self._http = None if offline else httpx.Client(
            headers={"User-Agent": USER_AGENT},
            timeout=httpx.Timeout(30.0, read=120.0),
            follow_redirects=True,
            transport=transport,
        )
        self._max_tries = max_tries
        self._sleep = sleep
        self._limiter = limiter
        self._refreshed: set[str] = set()
        self.log: list[str] = []
        self.stats: Counter[str] = Counter()

    def close(self) -> None:
        if self._http is not None:
            self._http.close()
        self.cache.close()

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    # -- cache side

    def _cached(self, key: Key, ttl: float | None) -> Result | None:
        if self.refresh and str(key) not in self._refreshed:
            return None
        entry = self.cache.get(key)
        if entry is None:
            return None
        # An expired entry is still used offline: there is nothing newer to be had.
        if ttl is not None and not self.offline and time.time() - entry.fetched_at > ttl:
            return None
        self.stats["cache_hits"] += 1
        self.log.append(f"cache hit {key}")
        return _result(entry, from_cache=True)

    def _store(self, key: Key, ok: bool, reason: str | None, kind: str,
               body: bytes | None, url: str) -> Result:
        entry = _Entry(ok, reason, kind, body, url, time.time())
        self.cache.put(key, entry)
        self._refreshed.add(str(key))
        if not ok:
            self.stats["negative"] += 1
            self.log.append(f"negative {key}: {reason}")
        return _result(entry, from_cache=False)

    def _miss(self, key: Key, url: str) -> CacheMiss:
        self.log.append(f"cache miss (offline) {key}")
        return CacheMiss(f"offline and not cached: {key} ({url})")

    # -- network side

    def _send(self, method: str, url: str, **kwargs: Any) -> httpx.Response:
        assert self._http is not None
        host = urlsplit(url).hostname or ""
        last = "no attempt made"
        for attempt in range(self._max_tries):
            self._limiter(host).wait()
            self.stats["requests"] += 1
            delay = 2.0**attempt
            try:
                response = self._http.request(method, url, **kwargs)
            except httpx.TransportError as e:
                last = f"{type(e).__name__}: {e}"
            else:
                if response.status_code not in RETRY_STATUS:
                    self.log.append(f"{method} {scrub(response.url)} -> {response.status_code}")
                    return response
                last = f"HTTP {response.status_code}"
                delay = _retry_after(response) or delay
            self.log.append(f"{method} {scrub(url)} failed ({last}), attempt {attempt + 1}")
            if attempt + 1 < self._max_tries:
                self._sleep(delay)
        self.stats["failures"] += 1
        raise HttpError(f"{method} {scrub(url)}: {last} after {self._max_tries} attempts")

    def get(
        self,
        url: str,
        key: Key,
        *,
        params: Mapping[str, Any] | None = None,
        kind: str = "json",
        ttl: float | None = None,
        validate: Validator | None = None,
    ) -> Result:
        """GET one item. ``kind`` is "json" or "text".

        A 4xx answer (other than 408 and 429) is a negative result and is
        cached. ``validate`` may return a reason to turn a 200 into a negative
        result, for APIs that report errors in the body. An empty or non-JSON
        200 is raised as ``HttpError`` and not cached.
        """
        if (hit := self._cached(key, ttl)) is not None:
            return hit
        if self.offline:
            raise self._miss(key, url)
        headers = {"Accept": "application/json"} if kind == "json" else None
        response = self._send("GET", url, params=params, headers=headers)
        full_url = scrub(response.url)
        if response.status_code >= 400:
            return self._store(key, False, f"http_{response.status_code}", kind, None, full_url)
        data = _parse(response, kind)
        if validate is not None and (reason := validate(data)) is not None:
            return self._store(key, False, reason, kind, None, full_url)
        return self._store(key, True, None, kind, response.content, full_url)

    def post_ids(
        self,
        url: str,
        ids: Iterable[str],
        key_for: Callable[[str], Key],
        split: Callable[[Any], Mapping[str, Any]],
        *,
        params: Mapping[str, Any] | None = None,
        chunk: int = 50,
        body_key: str = "ids",
    ) -> dict[str, Result]:
        """POST IDs in chunks, caching one entry per ID.

        ``split`` turns a response into ``{id: item}``. An ID that is missing
        from the response, or mapped to None, becomes a cached negative result
        with reason ``not_returned``. Results come back in input order.
        """
        ids = list(dict.fromkeys(ids))
        results: dict[str, Result | None] = {}
        for item in ids:
            results[item] = self._cached(key_for(item), None)
        todo = [item for item in ids if results[item] is None]
        if todo and self.offline:
            raise self._miss(key_for(todo[0]), url)
        for start in range(0, len(todo), chunk):
            batch = todo[start:start + chunk]
            response = self._send(
                "POST", url, params=params, json={body_key: batch},
                headers={"Accept": "application/json", "Content-Type": "application/json"},
            )
            if response.status_code >= 400:
                self.stats["failures"] += 1
                raise HttpError(f"POST {scrub(response.url)}: HTTP {response.status_code}")
            items = split(_parse(response, "json"))
            for item in batch:
                value = items.get(item)
                if value is None:
                    results[item] = self._store(
                        key_for(item), False, "not_returned", "json", None, scrub(response.url))
                else:
                    body = json.dumps(value, separators=(",", ":")).encode()
                    results[item] = self._store(
                        key_for(item), True, None, "json", body, scrub(response.url))
        return {item: result for item, result in results.items() if result is not None}


def scrub(url: str | httpx.URL) -> str:
    """``url`` without credentials in its query string."""
    parts = urlsplit(str(url))
    query = [(k, v) for k, v in parse_qsl(parts.query, keep_blank_values=True)
             if k not in PRIVATE_PARAMS]
    return urlunsplit(parts._replace(query=urlencode(query)))


def _result(entry: _Entry, from_cache: bool) -> Result:
    data: Any = None
    if entry.ok and entry.body is not None:
        data = json.loads(entry.body) if entry.kind == "json" else entry.body.decode()
    return Result(entry.ok, data, entry.reason, from_cache, entry.url, entry.fetched_at)


def _parse(response: httpx.Response, kind: str) -> Any:
    """The body as JSON or text. An empty or non-JSON 200 is a failure, never a result."""
    if not response.content.strip():
        raise HttpError(f"{response.request.method} {scrub(response.url)}: empty body")
    if kind != "json":
        return response.text
    try:
        return response.json()
    except ValueError as e:
        raise HttpError(
            f"{response.request.method} {scrub(response.url)}: body is not JSON") from e


def _retry_after(response: httpx.Response) -> float | None:
    try:
        return min(float(response.headers["Retry-After"]), MAX_RETRY_AFTER)
    except (KeyError, ValueError):
        return None
