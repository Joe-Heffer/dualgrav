"""Checks on the download cache and retries. No test uses the network."""

import email.message
import http.client
import io
import sys
import urllib.error
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import fetch_development_slice as fetch


def never() -> np.ndarray:
    raise AssertionError("fetched again")


def test_same_request_reuses_the_file(tmp_path):
    path = tmp_path / "slice_test.npy"
    request = {"query": "a", "range": (60.0, 120.0)}
    rows, record = fetch.cached(path, request, lambda: np.arange(3))
    again, record_again = fetch.cached(path, request, never)
    assert np.array_equal(rows, again)
    assert record == record_again


def test_changed_request_stops(tmp_path):
    path = tmp_path / "slice_test.npy"
    fetch.cached(path, {"query": "a"}, lambda: np.arange(3))
    with pytest.raises(SystemExit, match="different request"):
        fetch.cached(path, {"query": "b"}, never)


def test_file_without_a_record_is_reused_as_unchecked(tmp_path, capsys):
    path = tmp_path / "slice_test.npy"
    np.save(path, np.arange(3))
    _, record = fetch.cached(path, {"query": "a"}, never)
    assert record is None
    assert "unchecked" in capsys.readouterr().out


def test_wanted_stars_change_the_aspgap_request():
    first = fetch.aspgap_request(np.array([1, 2]))
    assert first == fetch.aspgap_request(np.array([2, 1]))
    assert first != fetch.aspgap_request(np.array([1, 3]))


def test_retry_after_a_cut_off_response(monkeypatch):
    monkeypatch.setattr(fetch.time, "sleep", lambda _seconds: None)
    calls = []

    def action() -> str:
        calls.append(1)
        if len(calls) == 1:
            raise http.client.IncompleteRead(b"")
        return "done"

    assert fetch.retry(action) == "done"
    assert len(calls) == 2


def test_a_failed_download_resumes(tmp_path, monkeypatch):
    rows = np.zeros(5, fetch.RED_CLUMP_DTYPE)
    rows["source_id"] = np.arange(5)
    rows["l"] = [70.0, 10.0, 80.0, 90.0, 200.0]
    content = rows.tobytes()
    size = fetch.RED_CLUMP_DTYPE.itemsize
    header = fetch.RED_CLUMP_HEADER_BYTES
    asked: list[int] = []
    broken = [True]

    def read_range(_url: str, start: int, length: int, _total: int) -> bytes:
        first = (start - header) // size
        asked.append(first)
        if first == 2 and broken:
            raise OSError("cut off")
        return content[start - header : start - header + length]

    monkeypatch.setattr(fetch, "read_range", read_range)
    monkeypatch.setattr(fetch, "RED_CLUMP_CHUNK_ROWS", 2)
    monkeypatch.setattr(fetch, "CONNECTIONS", 1)
    monkeypatch.setitem(fetch.RED_CLUMP_FILES, "test", (0, header + 5 * size, 5))
    with pytest.raises(OSError, match="cut off"):
        fetch.fetch_red_clump("test", tmp_path)
    broken.clear()
    asked.clear()
    found = fetch.fetch_red_clump("test", tmp_path)
    assert asked == [2]
    assert found["source_id"].tolist() == [0, 2, 3]


def test_a_new_request_gets_a_new_chunk_folder(tmp_path):
    path = tmp_path / "slice_test.npy"
    first = fetch.chunk_folder(path, {"query": "a"})
    assert first == fetch.chunk_folder(path, {"query": "a"})
    assert first != fetch.chunk_folder(path, {"query": "b"})


def test_retry_waits_as_long_as_the_server_asks(monkeypatch):
    waits: list[float] = []
    monkeypatch.setattr(fetch.time, "sleep", waits.append)
    headers = email.message.Message()
    headers["Retry-After"] = "90"
    refusal = urllib.error.HTTPError("url", 429, "too many", headers, io.BytesIO())
    calls = []

    def action() -> str:
        calls.append(1)
        if len(calls) == 1:
            raise refusal
        return "done"

    assert fetch.retry(action) == "done"
    assert waits == [90]
    refusal.close()


def test_gaia_resumes_with_the_missing_strip(tmp_path, monkeypatch):
    asked: list[int] = []
    broken = [True]

    def run_gaia_query(query: str) -> str:
        columns, low = query.replace(" AS n", "").split()
        if columns == "COUNT(*)":
            return "n\n1\n"
        asked.append(int(low))
        if int(low) == 110 and broken:
            raise RuntimeError("stopped")
        return f"source_id,ruwe\n{low},\n"

    monkeypatch.setattr(fetch, "run_gaia_query", run_gaia_query)
    query = "{columns} {low}"
    with pytest.raises(RuntimeError, match="stopped"):
        fetch.fetch_gaia("source_id", query, tmp_path)
    broken.clear()
    asked.clear()
    rows = fetch.fetch_gaia("source_id", query, tmp_path)
    assert asked == [110]
    assert rows["source_id"].tolist() == list(range(60, 120, 10))
    assert np.isnan(rows["ruwe"]).all()


def test_wrong_total_discards_the_saved_pixels(tmp_path, monkeypatch):
    monkeypatch.setattr(fetch, "slice_pixels", lambda: [1])
    monkeypatch.setattr(fetch, "run_gaia_query", lambda _query: "source_id\n5\n")
    folder = tmp_path / "parts"
    with pytest.raises(RuntimeError, match="1 rows of 2"):
        fetch.fetch_dr4_stars(2, folder)
    assert not folder.exists()
