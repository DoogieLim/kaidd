"""Steps 2 & 3 tests: mock transport is fully offline; live mode is guarded."""

from __future__ import annotations

import socket

import pandas as pd
import pytest

from kaidd.client import KaiddClient, LiveTransport, MockTransport
from kaidd.schema import get_model


@pytest.fixture
def molecules():
    # the demo drugs the mock has pre-baked synthetic results for
    return pd.DataFrame(
        {
            "compound_id": ["imatinib", "gefitinib", "sorafenib"],
            "canonical_smiles": ["C", "C", "C"],  # not used by the mock
        }
    )


def test_mock_submit_and_fetch_never_touch_the_network(tmp_path, molecules, monkeypatch):
    """SPEC #6: in --mock mode nothing hits the network.

    We make any socket creation raise, then run a full submit -> fetch -> parse
    cycle through the mock transport.
    """
    def _no_network(*args, **kwargs):
        raise AssertionError("mock mode attempted real network access")

    monkeypatch.setattr(socket, "socket", _no_network)

    client = KaiddClient(
        transport=MockTransport(fixtures_dir="fixtures"),
        jobs_path=tmp_path / "jobs.jsonl",
    )
    model = get_model("aikpro")
    sub = client.submit(molecules, model)
    assert sub.reception_number.startswith("KAIDD-MOCK-AIKPRO-")

    fetched = client.fetch(sub.reception_number, model)
    assert fetched.is_completed
    assert fetched.data is not None
    # schema was applied: canonical long columns present
    assert list(fetched.data.columns) == ["compound_id", "target", "pKd_pred"]
    assert set(fetched.data["compound_id"]) == {"imatinib", "gefitinib", "sorafenib"}


def test_jobs_jsonl_is_written_immediately_on_submit(tmp_path, molecules):
    jobs = tmp_path / "jobs.jsonl"
    client = KaiddClient(transport=MockTransport("fixtures"), jobs_path=jobs)
    sub = client.submit(molecules, get_model("aicad"))

    assert jobs.exists()
    lines = jobs.read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 1
    import json

    rec = json.loads(lines[0])
    assert rec["reception_number"] == sub.reception_number
    assert rec["model"] == "aicad"
    assert rec["compound_ids"] == ["imatinib", "gefitinib", "sorafenib"]
    assert rec["mode"] == "mock"


def test_live_transport_is_refused_without_confirmation():
    with pytest.raises(PermissionError, match="confirm_live"):
        KaiddClient(transport=LiveTransport())


def test_fetch_returns_in_progress_without_data(tmp_path, molecules, monkeypatch):
    # A transport whose result() says "ing" must yield no data and not crash.
    mock = MockTransport("fixtures")
    monkeypatch.setattr(mock, "result", lambda rn: {"status": "ing", "archive": None})
    client = KaiddClient(transport=mock, jobs_path=tmp_path / "jobs.jsonl")
    model = get_model("aikpro")
    sub = client.submit(molecules, model)
    fetched = client.fetch(sub.reception_number, model)
    assert not fetched.is_completed
    assert fetched.data is None
    assert fetched.status == "ing"
