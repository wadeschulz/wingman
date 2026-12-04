"""Offline tests for wingman.http, using an httpx mock transport."""

import json

import httpx
import pytest

from wingman import http
from wingman.http import CacheError, CacheMiss, Client, HttpError, Key, RateLimiter

URL = "https://api.example/thing"


def no_limit(_host):
    return RateLimiter(1e9)


def make(tmp_path, handler, **kw):
    sleeps = []
    client = Client(tmp_path, transport=httpx.MockTransport(handler), sleep=sleeps.append,
                    limiter=no_limit, **kw)
    return client, sleeps


def counting(response_for):
    calls = []

    def handler(request):
        calls.append(request)
        return response_for(request, len(calls))

    return handler, calls


def test_get_is_cached_and_sends_generic_user_agent(tmp_path):
    handler, calls = counting(lambda req, n: httpx.Response(200, json={"n": n}))
    client, _ = make(tmp_path, handler)
    key = Key("ex.thing", "A", "opt=1", "r1")
    first = client.get(URL, key, params={"q": "A"})
    second = client.get(URL, key, params={"q": "A"})
    assert first.data == second.data == {"n": 1}
    assert (first.from_cache, second.from_cache) == (False, True)
    assert len(calls) == 1
    assert calls[0].headers["user-agent"] == http.USER_AGENT
    assert first.url == f"{URL}?q=A"
    # A different namespace (a new data release) is a different item.
    assert client.get(URL, Key("ex.thing", "A", "opt=1", "r2")).data == {"n": 2}
    assert client.stats["requests"] == 2 and client.stats["cache_hits"] == 1


def test_offline_reads_cache_and_raises_on_miss(tmp_path):
    client, _ = make(tmp_path, lambda req: httpx.Response(200, json=[1]))
    client.get(URL, Key("ex", "A"))
    client.close()

    offline = Client(tmp_path, offline=True)
    assert offline.get(URL, Key("ex", "A")).data == [1]
    with pytest.raises(CacheMiss, match="ex\\|B"):
        offline.get(URL, Key("ex", "B"))
    with pytest.raises(CacheMiss):
        offline.post_ids(URL, ["B"], lambda i: Key("ex", i), dict)
    # No cache file at all is also a miss, and offline mode must not create one.
    empty = tmp_path / "nothing"
    with pytest.raises(CacheMiss):
        Client(empty, offline=True).get(URL, Key("ex", "A"))
    assert not empty.exists()


def test_4xx_is_a_cached_negative_result(tmp_path):
    handler, calls = counting(lambda req, n: httpx.Response(404, text="<html>no</html>"))
    client, _ = make(tmp_path, handler)
    for _ in range(2):
        r = client.get(URL, Key("ex", "gone"))
        assert (r.ok, r.data, r.reason) == (False, None, "http_404")
    assert len(calls) == 1


def test_validate_turns_a_200_into_a_cached_negative(tmp_path):
    handler, calls = counting(lambda req, n: httpx.Response(200, text="Error: bad id\n"))
    client, _ = make(tmp_path, handler)
    check = lambda text: None if text.startswith(">") else "ncbi_error"
    for _ in range(2):
        r = client.get(URL, Key("ex", "bad"), kind="text", validate=check)
        assert (r.ok, r.reason) == (False, "ncbi_error")
    assert len(calls) == 1


@pytest.mark.parametrize("body", [b"", b"   ", b"<html>Not Found</html>"])
def test_empty_or_non_json_200_is_an_error_and_not_cached(tmp_path, body):
    client, _ = make(tmp_path, lambda req: httpx.Response(200, content=body))
    with pytest.raises(HttpError):
        client.get(URL, Key("ex", "A"))
    assert client.cache.get(Key("ex", "A")) is None


def test_retries_with_retry_after_then_succeeds(tmp_path):
    def respond(req, n):
        if n == 1:
            return httpx.Response(429, headers={"Retry-After": "7"})
        if n == 2:
            return httpx.Response(503)
        return httpx.Response(200, json={"ok": True})

    handler, calls = counting(respond)
    client, sleeps = make(tmp_path, handler)
    assert client.get(URL, Key("ex", "A")).data == {"ok": True}
    assert len(calls) == 3
    assert sleeps == [7.0, 2.0]  # Retry-After, then exponential backoff


def test_5xx_and_transport_errors_are_raised_and_never_cached(tmp_path):
    handler, calls = counting(lambda req, n: httpx.Response(500))
    client, sleeps = make(tmp_path, handler)
    with pytest.raises(HttpError, match="HTTP 500 after 4 attempts"):
        client.get(URL, Key("ex", "A"))
    assert len(calls) == 4 and sleeps == [1.0, 2.0, 4.0]
    assert client.cache.get(Key("ex", "A")) is None

    def broken(req):
        raise httpx.ConnectError("down")

    client, _ = make(tmp_path / "b", broken)
    with pytest.raises(HttpError, match="ConnectError"):
        client.get(URL, Key("ex", "A"))


def test_refresh_fetches_again_once_per_client(tmp_path):
    handler, calls = counting(lambda req, n: httpx.Response(200, json={"n": n}))
    client, _ = make(tmp_path, handler)
    client.get(URL, Key("ex", "A"))
    fresh, _ = make(tmp_path, handler, refresh=True)
    assert fresh.get(URL, Key("ex", "A")).data == {"n": 2}
    assert fresh.get(URL, Key("ex", "A")).data == {"n": 2}
    assert len(calls) == 2
    with pytest.raises(ValueError):
        Client(tmp_path, offline=True, refresh=True)


def test_ttl_expires_online_but_not_offline(tmp_path, monkeypatch):
    handler, calls = counting(lambda req, n: httpx.Response(200, json={"n": n}))
    client, _ = make(tmp_path, handler)
    key = Key("version", "alliance")
    client.get(URL, key, ttl=86400)
    client.get(URL, key, ttl=86400)
    assert len(calls) == 1
    real = http.time.time
    monkeypatch.setattr(http.time, "time", lambda: real() + 90000)
    assert client.get(URL, key, ttl=86400).data == {"n": 2}
    monkeypatch.setattr(http.time, "time", lambda: real() + 500000)
    assert Client(tmp_path, offline=True).get(URL, key, ttl=86400).data == {"n": 2}


def test_post_ids_caches_per_id_and_chunks(tmp_path):
    def respond(req, n):
        ids = json.loads(req.content)["ids"]
        return httpx.Response(200, json={i: ({"id": i} if i != "BAD" else None) for i in ids})

    handler, calls = counting(respond)
    client, _ = make(tmp_path, handler)

    def key_for(i):
        return Key("ex.lookup", i, "expand=1", "r1")

    out = client.post_ids(URL, ["A", "B", "BAD", "C", "A"], key_for, dict, chunk=2,
                          params={"expand": 1})
    assert list(out) == ["A", "B", "BAD", "C"]
    assert out["A"].data == {"id": "A"}
    assert (out["BAD"].ok, out["BAD"].reason) == (False, "not_returned")
    assert [json.loads(c.content)["ids"] for c in calls] == [["A", "B"], ["BAD", "C"]]
    assert calls[0].headers["content-type"] == "application/json"

    # Only the uncached ID is requested next time, and the negative result is reused.
    out = client.post_ids(URL, ["B", "D", "BAD"], key_for, dict, chunk=2)
    assert json.loads(calls[-1].content)["ids"] == ["D"] and len(calls) == 3
    assert out["B"].from_cache and out["BAD"].from_cache and not out["D"].from_cache
    # A single-ID GET-style read of the same key sees the batch entry.
    assert client.cache.get(key_for("C")).body == b'{"id":"C"}'


def test_post_ids_split_and_batch_error(tmp_path):
    handler, _ = counting(lambda req, n: httpx.Response(
        200, json=[{"query": "T1", "seq": "ATG"}]) if n == 1 else httpx.Response(400, json={}))
    client, _ = make(tmp_path, handler)
    split = lambda rows: {r["query"]: r for r in rows}
    out = client.post_ids(URL, ["T1", "T2"], lambda i: Key("seq", i), split)
    assert out["T1"].data["seq"] == "ATG" and out["T2"].reason == "not_returned"
    with pytest.raises(HttpError, match="HTTP 400"):
        client.post_ids(URL, ["T3"], lambda i: Key("seq", i), split)
    assert client.cache.get(Key("seq", "T3")) is None


def test_rate_limiter_spaces_calls():
    now = [100.0]
    slept = []

    def sleep(seconds):
        slept.append(round(seconds, 3))
        now[0] += seconds

    limiter = RateLimiter(4, clock=lambda: now[0], sleep=sleep)
    for _ in range(3):
        limiter.wait()
    assert slept == [0.25, 0.25]
    now[0] += 10
    limiter.wait()
    assert slept == [0.25, 0.25]


def test_host_rates_and_ncbi_credentials_are_opt_in(monkeypatch):
    monkeypatch.delenv("NCBI_API_KEY", raising=False)
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    assert http.ncbi_params() == {}
    assert http.host_rate(http.NCBI_HOST) == 3
    assert http.host_rate("api.flybase.org") == 3
    assert http.host_rate("rest.ensembl.org") == 10
    assert http.host_rate("unknown.example") == 3
    assert http.limiter_for("api.flybase.org") is http.limiter_for("api.flybase.org")
    monkeypatch.setenv("NCBI_API_KEY", "k")
    monkeypatch.setenv("NCBI_EMAIL", "someone@example.org")
    assert http.ncbi_params() == {"api_key": "k", "email": "someone@example.org",
                                  "tool": "wingman"}
    assert http.host_rate(http.NCBI_HOST) == 10


def test_cache_dir_resolution(tmp_path, monkeypatch):
    monkeypatch.setenv("WINGMAN_CACHE_DIR", str(tmp_path / "env"))
    assert http.resolve_cache_dir(tmp_path / "arg") == tmp_path / "arg"
    assert http.resolve_cache_dir() == tmp_path / "env"
    monkeypatch.delenv("WINGMAN_CACHE_DIR")
    assert http.resolve_cache_dir().name == "wingman"


def test_credentials_never_reach_the_cache_or_the_log(tmp_path):
    client, _ = make(tmp_path, lambda req: httpx.Response(200, json={}))
    params = {"id": "1", "api_key": "SECRET", "email": "someone@example.org"}
    r = client.get(URL, Key("ncbi", "1"), params=params)
    assert r.url == f"{URL}?id=1"
    assert "SECRET" not in "".join(client.log) and "example.org" not in "".join(client.log)
    assert b"SECRET" not in (tmp_path / http.CACHE_FILENAME).read_bytes()


def test_unusable_cache_is_a_cache_error_naming_the_file(tmp_path):
    # The cache directory is a file: nothing can be created in it.
    blocked = tmp_path / "file"
    blocked.write_text("x")
    with pytest.raises(CacheError, match="cannot open the HTTP cache .*--cache-dir"):
        make(blocked, lambda req: httpx.Response(200, json=[1]))
    # The cache file is not a database: offline (read) and online (open).
    damaged = tmp_path / "damaged"
    damaged.mkdir()
    (damaged / http.CACHE_FILENAME).write_text("not a database")
    with pytest.raises(CacheError, match="cannot read the HTTP cache"):
        Client(damaged, offline=True).get(URL, Key("ex", "A"))
    with pytest.raises(CacheError, match="cannot open the HTTP cache"):
        make(damaged, lambda req: httpx.Response(200, json=[1]))
    assert not issubclass(CacheError, HttpError)  # it must end a batch, not fail one query
