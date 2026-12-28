"""Checks on the download cache and retries. No test uses the network."""

import http.client
import sys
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
