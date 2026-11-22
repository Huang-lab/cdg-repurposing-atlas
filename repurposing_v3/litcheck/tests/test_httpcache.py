"""The HTTP client: cache by request hash, one retry, no caching of failures, politeness."""
import pytest
import requests

import httpcache

URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


@pytest.fixture()
def client(tmp_path, monkeypatch):
    old = dict(httpcache._cfg)
    httpcache.configure(cache_dir=tmp_path / "cache", log_path=tmp_path / "log.csv")
    monkeypatch.setattr(httpcache.time, "sleep", lambda s: None)
    yield httpcache
    httpcache._cfg.update(old)


def test_request_key_is_stable_and_depends_on_the_request():
    a = httpcache.request_key("GET", URL, {"query": "x", "pageSize": 15})
    assert a == httpcache.request_key("GET", URL, {"pageSize": 15, "query": "x"})
    assert a != httpcache.request_key("GET", URL, {"query": "y", "pageSize": 15})
    assert len(a) == 64


def test_second_call_is_served_from_the_cache(client, monkeypatch):
    calls = []

    def fake(url, params, headers):
        calls.append(headers["User-Agent"])
        return 200, '{"ok": true}', {}, 0.1

    monkeypatch.setattr(client, "_download", fake)
    r1 = client.get(URL, {"query": "x"})
    r2 = client.get(URL, {"query": "x"})
    assert calls == ["generic-client"]
    assert (r1.from_cache, r2.from_cache) == (False, True)
    assert r1.json() == r2.json() == {"ok": True}
    rows = (client._cfg["log_path"]).read_text().splitlines()
    assert len(rows) == 3  # header, one live request, one cache read


def test_two_failures_raise_and_nothing_is_cached(client, monkeypatch):
    def timeout(url, params, headers):
        raise requests.Timeout("slow")

    monkeypatch.setattr(client, "_download", timeout)
    with pytest.raises(client.SourceUnavailable) as err:
        client.get(URL, {"query": "x"})
    assert err.value.attempts == 2
    assert list(client.cache_dir().glob("*.json")) == []


def test_http_5xx_and_429_are_retried_once_then_given_up(client, monkeypatch):
    seen = []

    def busy(url, params, headers):
        seen.append(1)
        return 503, "busy", {}, 0.1

    monkeypatch.setattr(client, "_download", busy)
    with pytest.raises(client.SourceUnavailable):
        client.get(URL, {"query": "x"})
    assert len(seen) == 2
    seq = iter([(429, "slow down", {"retry-after": "1"}, 0.1), (200, "{}", {}, 0.1)])
    monkeypatch.setattr(client, "_download", lambda u, p, h: next(seq))
    assert client.get(URL, {"query": "y"}).status == 200  # the retry succeeded


def test_http_400_is_cached_because_it_is_deterministic(client, monkeypatch):
    n = []

    def bad(url, params, headers):
        n.append(1)
        return 400, "bad query", {}, 0.1

    monkeypatch.setattr(client, "_download", bad)
    assert client.get(URL, {"query": "x"}).status == 400
    assert client.get(URL, {"query": "x"}).status == 400
    assert len(n) == 1


def test_an_unusable_200_body_counts_as_a_failed_attempt(client, monkeypatch):
    monkeypatch.setattr(client, "_download", lambda u, p, h: (200, "oops", {}, 0.1))
    with pytest.raises(client.SourceUnavailable):
        client.get(URL, {"query": "x"}, validate=lambda body: body.startswith("{"))
    assert list(client.cache_dir().glob("*.json")) == []


def test_requests_to_one_host_are_spaced_by_the_minimum_interval(client, monkeypatch):
    slept = []
    monkeypatch.setattr(client.time, "sleep", lambda s: slept.append(s))
    client._next_slot.clear()
    for _ in range(4):
        client._throttle("host.example")
    assert len(slept) == 3 and all(0 < s <= client.MIN_INTERVAL_S * 4 for s in slept)
    assert client.MIN_INTERVAL_S >= 0.34  # below 3 requests per second per host
    assert client.USER_AGENT == "generic-client"
