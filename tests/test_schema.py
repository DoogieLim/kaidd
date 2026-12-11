"""Result-schema tests: raw-column mapping, warnings, and long-format stability."""

from __future__ import annotations

import logging

import pandas as pd
import pytest

from kaidd.analyze import summarize_aigpro, summarize_aikpro, summarize_aip450
from kaidd.schema import MODELS, PARAMKEY1_CODES, get_model, normalize_result


def test_all_four_models_registered_with_confirmed_codes():
    """SPEC: the four MiLearn model codes confirmed from the live form."""
    assert set(MODELS) == {"aicad", "aigpro", "aikpro", "aip450"}
    assert PARAMKEY1_CODES == {
        "aicad": "A", "aigpro": "B", "aikpro": "C", "aip450": "D",
    }
    for key, code in PARAMKEY1_CODES.items():
        assert get_model(key).param_key1 == code
    # no model is left with an unknown code
    assert all(m.param_key1 is not None for m in MODELS.values())


def test_aikpro_code_is_C_not_a_guess():
    """Regression: AiKPro's paramKey1 was unknown; it is confirmed 'C'."""
    assert get_model("aikpro").param_key1 == "C"


def test_aip450_is_linear_probability_not_log():
    """AiP450 inhibition is a linear probability in [0,1], not a log potency."""
    m = get_model("aip450")
    assert m.value_is_log is False
    assert m.value_column == "inhibition_prob"
    assert m.entity_columns == ("isoform",)


def test_aip450_normalizes_raw_columns():
    raw = pd.DataFrame(
        {"compound": ["x", "x"], "cyp": ["CYP3A4", "CYP2D6"],
         "inhibition": [0.72, 0.1]}
    )
    df, report = normalize_result(raw, get_model("aip450"))
    assert list(df.columns) == ["compound_id", "isoform", "inhibition_prob"]
    assert report.renamed["cyp"] == "isoform"


def test_aigpro_is_target_panel_like_aikpro():
    raw = pd.DataFrame(
        {"compound": ["x", "x"], "receptor": ["DRD2", "ADRB2"],
         "pKi": [8.0, 4.5]}
    )
    df, _ = normalize_result(raw, get_model("aigpro"))
    assert list(df.columns) == ["compound_id", "target", "pKi_pred"]
    s = summarize_aigpro(df)["x"]
    assert s.top_target == "DRD2"
    assert s.n_targets == 2


def test_aip450_summary_flags_inhibited_isoforms():
    df = pd.DataFrame(
        {
            "compound_id": ["c", "c", "c"],
            "isoform": ["CYP3A4", "CYP2D6", "CYP1A2"],
            "inhibition_prob": [0.72, 0.55, 0.08],
        }
    )
    s = summarize_aip450(df)["c"]
    assert s.n_isoforms == 3
    assert s.n_inhibited == 2
    assert {iso for iso, _ in s.inhibited} == {"CYP3A4", "CYP2D6"}
    assert s.max_isoform == "CYP3A4"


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
