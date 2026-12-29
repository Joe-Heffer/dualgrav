"""The reference check tries again before it says that a paper does not exist."""

import importlib
import urllib.error
from email.message import Message
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


@pytest.fixture
def verify(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    module = importlib.import_module("verify_references")
    monkeypatch.setattr(module.time, "sleep", lambda *_: None)
    return module


def not_found() -> urllib.error.HTTPError:
    return urllib.error.HTTPError("url", 404, "Not Found", Message(), None)


def answer(monkeypatch, verify, replies) -> None:
    """Make each call for a record give the next reply."""
    replies = iter(replies)

    def csl(*_):
        reply = next(replies)
        if isinstance(reply, Exception):
            raise reply
        return reply

    monkeypatch.setattr(verify, "csl", csl)


def test_a_passing_404_is_tried_again(monkeypatch, verify):
    answer(monkeypatch, verify, [not_found(), {"title": "A"}])
    assert verify.fetch_source("10.1/x") == {"title": "A"}


def test_a_lasting_404_means_no_such_paper(monkeypatch, verify):
    answer(monkeypatch, verify, [not_found()] * verify.ATTEMPTS)
    assert verify.fetch_source("10.1/x") is None


def test_read_timeout_is_retried(monkeypatch, verify):
    """A reply that stalls raises TimeoutError, which is not a URLError."""
    answer(monkeypatch, verify, [TimeoutError("timed out"), {"title": "A"}])
    assert verify.fetch_source("10.1/x") == {"title": "A"}
