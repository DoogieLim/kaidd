"""Result schemas for the KAIDD MiLearn models.

We always store results in **long / tidy format**, one measurement per row.

    AiKPro : compound_id, target,    pKd_pred
    AiCAD  : compound_id, cell_line, tissue, pGI50_pred

Why long and not wide: AiKPro predicts ~200 targets and AiCAD ~960 cell lines.
A wide table would be ~200 / ~960 columns, and adding a single target or cell
line to the panel would break the schema. Long format is stable under panel
changes and is what every downstream aggregation in ``analyze.py`` expects.

The four MiLearn model codes (``paramKey1``) were **confirmed from the live web
form on 2026-12-11** (the sidebar calls ``fn_view_page('A'|'B'|'C'|'D', ...)``):

    aicad='A', aigpro='B', aikpro='C', aip450='D'

The real *result column names* produced by KAIDD are still not confirmed (no
result file has been downloaded — that needs a real submission + a 6-12h wait).
The parser therefore maps raw columns through an explicit table. A raw column
that is not in the mapping is **not silently dropped** — ``normalize_result``
emits a warning for it. The value columns for aigpro/aip450 are provisional (see
each ModelSpec) until a real result file confirms them.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import pandas as pd

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class ModelSpec:
    """Everything the pipeline needs to know about one MiLearn model."""

    key: str
    """Short internal identifier, e.g. ``"aicad"``."""

    display_name: str
    """Human name, e.g. ``"AiCAD"``."""

    param_key1: str | None
    """The ``paramKey1`` model code sent on submission.

    All four codes were confirmed from the live web form (2026-12-11):
    aicad='A', aigpro='B', aikpro='C', aip450='D'. See ``PARAMKEY1_CODES``.
    """

    entity_columns: tuple[str, ...]
    """Canonical long-format columns that identify what was measured."""

    value_column: str
    """Canonical long-format column holding the predicted value."""

    column_map: dict[str, str]
    """raw KAIDD column name (lower-cased) -> canonical column name."""

    value_is_log: bool = True
    """Whether ``value_column`` is already a log-scale quantity (pKd, pGI50).

    This matters: several inequality / spread metrics are only meaningful on a
    linear scale. See ``analyze.py``.
    """

    platform: str = "milearn"
    """Which KAIDD platform serves this model.

    ``"milearn"`` for the four MiLearn tabs (aicad/aigpro/aikpro/aip450), which
    share one submit form (``data.ajax`` + ``paramKey1``). ``"wplite"`` for the
    WPLite ADMET tool, a *different* platform page whose raw submit form was not
    confirmed — ``LiveTransport`` refuses a live submit for it (mock only).
    """

    @property
    def long_columns(self) -> list[str]:
        return ["compound_id", *self.entity_columns, self.value_column]


# The MiLearn model codes, confirmed from the live web form on 2026-12-11.
# The sidebar menu items call ``fn_view_page('<CODE>', '<name>', this)`` which
# sets the hidden ``#paramKey1`` input to this code before submission.
PARAMKEY1_CODES: dict[str, str] = {
    "aicad": "A",
    "aigpro": "B",
    "aikpro": "C",
    "aip450": "D",
}


AICAD = ModelSpec(
    key="aicad",
    display_name="AiCAD",
    param_key1="A",
    entity_columns=("cell_line", "tissue"),
    value_column="pGI50_pred",
    column_map={
        # raw (lower-cased) -> canonical. Extend as real column names surface.
        "compound": "compound_id",
        "compound_id": "compound_id",
        "id": "compound_id",
        "mol_id": "compound_id",
        "cell_line": "cell_line",
        "cellline": "cell_line",
        "cell": "cell_line",
        "tissue": "tissue",
        "tissue_type": "tissue",
        "organ": "tissue",
        "pgi50": "pGI50_pred",
        "pgi50_pred": "pGI50_pred",
        "predicted_pgi50": "pGI50_pred",
        "value": "pGI50_pred",
    },
    value_is_log=True,
)

AIKPRO = ModelSpec(
    key="aikpro",
    display_name="AiKPro",
    param_key1="C",  # confirmed from the live web form (2026-12-11)
    entity_columns=("target",),
    value_column="pKd_pred",
    column_map={
        "compound": "compound_id",
        "compound_id": "compound_id",
        "id": "compound_id",
        "mol_id": "compound_id",
        "target": "target",
        "kinase": "target",
        "gene": "target",
        "gene_symbol": "target",
        "pkd": "pKd_pred",
        "pkd_pred": "pKd_pred",
        "predicted_pkd": "pKd_pred",
        "value": "pKd_pred",
    },
    value_is_log=True,
)

# AiGPro — GPCR–ligand antagonist-activity prediction (MiLearn tab "aigpro").
# Confirmed: it is a target-panel affinity model, same shape as AiKPro. The
# value column name is PROVISIONAL (no real result file seen yet); it is a
# log-scale potency (treated like pKi). Update column_map once confirmed.
AIGPRO = ModelSpec(
    key="aigpro",
    display_name="AiGPro",
    param_key1="B",  # confirmed from the live web form (2026-12-11)
    entity_columns=("target",),
    value_column="pKi_pred",
    column_map={
        "compound": "compound_id",
        "compound_id": "compound_id",
        "id": "compound_id",
        "mol_id": "compound_id",
        "target": "target",
        "gpcr": "target",
        "receptor": "target",
        "gene": "target",
        "gene_symbol": "target",
        "pki": "pKi_pred",
        "pki_pred": "pKi_pred",
        "pic50": "pKi_pred",
        "predicted_pki": "pKi_pred",
        "value": "pKi_pred",
    },
    value_is_log=True,
)

# AiP450 — CYP450 inhibition (ADME). A SMALL fixed panel of CYP isoforms, with a
# per-isoform inhibition score. The score is a LINEAR probability in [0, 1]
# (value_is_log=False), NOT a log potency — so inequality/Gini-style metrics do
# not apply; it is summarised by which isoforms clear a probability threshold.
# The value column name is PROVISIONAL until a real result file confirms it.
AIP450 = ModelSpec(
    key="aip450",
    display_name="AiP450",
    param_key1="D",  # confirmed from the live web form (2026-12-11)
    entity_columns=("isoform",),
    value_column="inhibition_prob",
    column_map={
        "compound": "compound_id",
        "compound_id": "compound_id",
        "id": "compound_id",
        "mol_id": "compound_id",
        "isoform": "isoform",
        "cyp": "isoform",
        "enzyme": "isoform",
        "target": "isoform",
        "inhibition": "inhibition_prob",
        "inhibition_prob": "inhibition_prob",
        "inhibition_probability": "inhibition_prob",
        "prob": "inhibition_prob",
        "probability": "inhibition_prob",
        "score": "inhibition_prob",
        "value": "inhibition_prob",
    },
    value_is_log=False,
)

# WPLite — ADMET / physicochemical endpoint panel (platform "wpLite", NOT a
# MiLearn tab). Confirmed genuinely LIVE on 2026-12-11 (aspirin submission
# completed with real ADMET values). Unlike the MiLearn models this is a
# heterogeneous PROPERTY panel: each row is (compound_id, property, value) where
# different properties live on different scales, so value_is_log is meaningless
# and set False, and the result is summarised per-endpoint (see admet.py /
# analyze.summarize_wplite), never aggregated. param_key1 is None because WPLite
# is a dedicated platform page, not a paramKey1-selected MiLearn sub-model; its
# raw submit form was not captured, so live submit is refused (mock only).
WPLITE = ModelSpec(
    key="wplite",
    display_name="WPLite",
    param_key1=None,
    entity_columns=("property",),
    value_column="value",
    column_map={
        "compound": "compound_id",
        "compound_id": "compound_id",
        "id": "compound_id",
        "mol_id": "compound_id",
        "property": "property",
        "endpoint": "property",
        "admet": "property",
        "value": "value",
        "prediction": "value",
        "pred": "value",
        "score": "value",
    },
    value_is_log=False,
    platform="wplite",
)

MODELS: dict[str, ModelSpec] = {
    m.key: m for m in (AICAD, AIGPRO, AIKPRO, AIP450, WPLITE)
}


def get_model(key: str) -> ModelSpec:
    """Look up a model spec by key (case-insensitive)."""
    k = key.strip().lower()
    if k not in MODELS:
        raise KeyError(f"unknown model {key!r}; known models: {sorted(MODELS)}")
    return MODELS[k]


@dataclass
class NormalizeReport:
    """What ``normalize_result`` did, for transparency / testing."""

    model: str
    renamed: dict[str, str] = field(default_factory=dict)
    unmapped_columns: list[str] = field(default_factory=list)
    dropped_rows_missing_value: int = 0
    n_rows: int = 0


def normalize_result(
    raw: pd.DataFrame, model: ModelSpec
) -> tuple[pd.DataFrame, NormalizeReport]:
    """Map a raw KAIDD result table into the canonical long schema.

    - Columns are matched case-insensitively through ``model.column_map``.
    - A raw column that is not in the map is kept out of the result **and**
      reported in ``NormalizeReport.unmapped_columns`` with a warning, rather
      than being silently ignored.
    - Rows with a missing value are dropped and counted.

    Returns the normalized frame (columns == ``model.long_columns``) and a
    report. Required canonical columns that never appeared raise ``ValueError``.
    """
    report = NormalizeReport(model=model.display_name)
    rename: dict[str, str] = {}
    for col in raw.columns:
        canonical = model.column_map.get(str(col).strip().lower())
        if canonical is None:
            report.unmapped_columns.append(str(col))
        else:
            rename[col] = canonical

    if report.unmapped_columns:
        logger.warning(
            "%s: %d raw column(s) not in mapping, ignored: %s",
            model.display_name,
            len(report.unmapped_columns),
            ", ".join(report.unmapped_columns),
        )

    report.renamed = {str(k): v for k, v in rename.items()}
    df = raw.rename(columns=rename)

    # Collapse any duplicate canonical columns (two raw cols mapped to one).
    df = df.loc[:, ~df.columns.duplicated()]

    missing = [c for c in model.long_columns if c not in df.columns]
    if missing:
        raise ValueError(
            f"{model.display_name}: result is missing required column(s) "
            f"{missing}. Raw columns were: {list(raw.columns)}. "
            f"Add the mapping(s) in schema.py."
        )

    df = df[model.long_columns].copy()

    before = len(df)
    df = df[df[model.value_column].notna()]
    report.dropped_rows_missing_value = before - len(df)
    if report.dropped_rows_missing_value:
        logger.warning(
            "%s: dropped %d row(s) with missing %s",
            model.display_name,
            report.dropped_rows_missing_value,
            model.value_column,
        )

    df[model.value_column] = pd.to_numeric(df[model.value_column], errors="coerce")
    df = df[df[model.value_column].notna()].reset_index(drop=True)
    report.n_rows = len(df)
    return df, report
