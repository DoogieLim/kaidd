"""Step 4b tests: the digest warns on synthetic data and is much smaller."""

from __future__ import annotations

from kaidd.analyze import summarize_aicad, summarize_aikpro
from kaidd.digest import SYNTHETIC_WARNING, build_digest, summaries_to_json
from kaidd.synthetic import generate_aicad, generate_aikpro


def _summaries():
    kp, ac = generate_aikpro(), generate_aicad()
    return summarize_aikpro(kp), summarize_aicad(ac), kp, ac


def test_synthetic_digest_warns_on_the_first_line():
    ks, cs, _, _ = _summaries()
    d = build_digest(ks, cs, synthetic=True)
    assert d.splitlines()[0] == SYNTHETIC_WARNING
    assert "SYNTHETIC DATA" in d


def test_non_synthetic_digest_has_no_synthetic_warning():
    ks, cs, _, _ = _summaries()
    d = build_digest(ks, cs, synthetic=False)
    assert "SYNTHETIC DATA" not in d
    # but the interpretation note (predictions, not measurements) is always there
    assert "model predictions" in d


def test_digest_is_far_smaller_than_json_and_raw():
    ks, cs, kp, ac = _summaries()
    d = build_digest(ks, cs, synthetic=True)
    js = summaries_to_json(ks, cs)
    raw = len(kp.to_csv(index=False)) + len(ac.to_csv(index=False))
    # markdown digest should be a fraction of the JSON summary ...
    assert len(d) < 0.6 * len(js)
    # ... and a tiny fraction of the raw rows
    assert len(d) < 0.05 * raw


def test_digest_mentions_key_findings():
    ks, cs, _, _ = _summaries()
    d = build_digest(ks, cs, synthetic=True)
    # each compound appears as a section header
    for drug in ("imatinib", "gefitinib", "dasatinib", "sorafenib"):
        assert f"## {drug}" in d
    # imatinib's top kinase surfaces
    assert "ABL1" in d
