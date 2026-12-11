"""Result-schema tests: raw-column mapping, warnings, and long-format stability."""

from __future__ import annotations

import logging

import pandas as pd
import pytest

from kaidd.analyze import (
    summarize_aigpro,
    summarize_aikpro,
    summarize_aip450,
    summarize_wplite,
)
from kaidd.schema import MODELS, PARAMKEY1_CODES, get_model, normalize_result


def test_four_milearn_models_registered_with_confirmed_codes():
    """SPEC: the four MiLearn model codes confirmed from the live form.

    WPLite is also registered but is a different platform with no paramKey1,
    so it is excluded from the MiLearn-code assertions here.
    """
    milearn = {k for k, m in MODELS.items() if m.platform == "milearn"}
    assert milearn == {"aicad", "aigpro", "aikpro", "aip450"}
    assert PARAMKEY1_CODES == {
        "aicad": "A", "aigpro": "B", "aikpro": "C", "aip450": "D",
    }
    for key, code in PARAMKEY1_CODES.items():
        assert get_model(key).param_key1 == code
    # every MiLearn model has a confirmed code
    assert all(get_model(k).param_key1 is not None for k in milearn)


def test_wplite_registered_as_separate_platform():
    """WPLite is a property-panel ADMET model on its own platform, no paramKey1."""
    m = get_model("wplite")
    assert m.platform == "wplite"
    assert m.param_key1 is None
    assert m.value_is_log is False
    assert m.entity_columns == ("property",)
    assert m.value_column == "value"
    # it is NOT a MiLearn code
    assert "wplite" not in PARAMKEY1_CODES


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


def test_wplite_normalizes_raw_property_panel():
    """WPLite raw (endpoint/prediction) maps to the long property/value schema."""
    raw = pd.DataFrame(
        {
            "compound": ["x", "x"],
            "endpoint": ["molecular_weight", "logp"],
            "prediction": [612.0, 5.4],
        }
    )
    df, report = normalize_result(raw, get_model("wplite"))
    assert list(df.columns) == ["compound_id", "property", "value"]
    assert report.renamed["endpoint"] == "property"
    assert report.renamed["prediction"] == "value"


def test_wplite_summary_flags_lipinski_and_liabilities():
    """Per-endpoint flags: Ro5 violations, tox liabilities, absorption risk.

    Nothing is aggregated across the heterogeneous endpoints.
    """
    df = pd.DataFrame(
        {
            "compound_id": ["c"] * 6,
            "property": [
                "molecular_weight", "logp", "hbd", "hba",
                "herg_prob", "hia_prob",
            ],
            # MW>500 and logP>5 -> 2 Ro5 violations -> fails Ro5.
            # hERG 0.8 -> tox liability. HIA 0.3 -> absorption risk.
            "value": [612.0, 5.4, 2, 6, 0.8, 0.3],
        }
    )
    s = summarize_wplite(df)["c"]
    assert s.n_lipinski_violations == 2
    assert s.passes_ro5 is False
    assert ("herg_prob", 0.8) in s.tox_flags
    assert ("hia_prob", 0.3) in s.absorption_flags
    assert s.endpoints["molecular_weight"] == 612.0


def test_wplite_summary_passes_clean_molecule():
    """A drug-like molecule inside every heuristic passes Ro5 with no flags."""
    df = pd.DataFrame(
        {
            "compound_id": ["aspirin"] * 5,
            "property": [
                "molecular_weight", "logp", "hbd", "hba", "herg_prob",
            ],
            "value": [180.159, 1.3, 1, 4, 0.1],
        }
    )
    s = summarize_wplite(df)["aspirin"]
    assert s.passes_ro5 is True
    assert s.n_lipinski_violations == 0
    assert s.tox_flags == []


def test_wplite_summary_keeps_unknown_endpoint(caplog):
    """An endpoint not in the catalog is kept and reported, not dropped."""
    df = pd.DataFrame(
        {
            "compound_id": ["c", "c"],
            "property": ["molecular_weight", "mystery_endpoint"],
            "value": [300.0, 1.23],
        }
    )
    with caplog.at_level(logging.WARNING):
        s = summarize_wplite(df)["c"]
    assert "mystery_endpoint" in s.unknown_endpoints
    assert "mystery_endpoint" in s.endpoints  # kept, not dropped
    assert any("mystery_endpoint" in r.message for r in caplog.records)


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
