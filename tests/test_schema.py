"""Result-schema tests: raw-column mapping, warnings, and long-format stability."""

from __future__ import annotations

import logging

import pandas as pd
import pytest

from kaidd.analyze import summarize_aikpro
from kaidd.schema import get_model, normalize_result


def test_normalize_maps_raw_column_names():
    raw = pd.DataFrame(
        {"compound": ["x"], "kinase": ["ABL1"], "pKd": [8.0]}
    )
    df, report = normalize_result(raw, get_model("aikpro"))
    assert list(df.columns) == ["compound_id", "target", "pKd_pred"]
    assert report.renamed["kinase"] == "target"


def test_normalize_warns_on_unmapped_column(caplog):
    raw = pd.DataFrame(
        {"compound": ["x"], "kinase": ["ABL1"], "pKd": [8.0],
         "mystery_column": ["?"]}
    )
    with caplog.at_level(logging.WARNING):
        df, report = normalize_result(raw, get_model("aikpro"))
    # unmapped column is reported, not silently dropped
    assert "mystery_column" in report.unmapped_columns
    assert "mystery_column" not in df.columns
    assert any("mystery_column" in r.message for r in caplog.records)


def test_normalize_raises_on_missing_required_column():
    raw = pd.DataFrame({"compound": ["x"], "kinase": ["ABL1"]})  # no pKd
    with pytest.raises(ValueError, match="missing required column"):
        normalize_result(raw, get_model("aikpro"))


def test_long_format_survives_a_new_target():
    """SPEC #5: adding a target adds ROWS, not columns, so nothing breaks.

    A wide table would need a new column (and break every consumer). In long
    format a brand-new, unmapped-family target is just another row; the
    summary still computes and reports the unknown family instead of guessing.
    """
    base = pd.DataFrame(
        {
            "compound_id": ["c1", "c1", "c1"],
            "target": ["ABL1", "EGFR", "SRC"],
            "pKd_pred": [9.0, 5.0, 5.0],
        }
    )
    s_before = summarize_aikpro(base)["c1"]
    assert s_before.n_targets == 3

    # a new target the panel never had before — just one more row
    extended = pd.concat(
        [base, pd.DataFrame({"compound_id": ["c1"], "target": ["NOVELKIN1"],
                             "pKd_pred": [8.5]})],
        ignore_index=True,
    )
    s_after = summarize_aikpro(extended)["c1"]
    assert s_after.n_targets == 4
    # NOVELKIN1 is a hit with no family mapping -> reported, not guessed
    assert "NOVELKIN1" in s_after.unknown_family_targets
    assert "Unknown" in s_after.hit_families
