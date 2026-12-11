"""Result schemas for the KAIDD MiLearn models.

We always store results in **long / tidy format**, one measurement per row.

    AiKPro : compound_id, target,    pKd_pred
    AiCAD  : compound_id, cell_line, tissue, pGI50_pred

Why long and not wide: AiKPro predicts ~200 targets and AiCAD ~960 cell lines.
A wide table would be ~200 / ~960 columns, and adding a single target or cell
line to the panel would break the schema. Long format is stable under panel
changes and is what every downstream aggregation in ``analyze.py`` expects.

The real column names produced by KAIDD are **not yet known** (the backend was
down when this was written, see README). The parser therefore maps raw columns
through an explicit table. A raw column that is not in the mapping is **not
silently dropped** — ``normalize_result`` emits a warning for it.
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

    ``"A"`` for AiCAD, confirmed by reverse-engineering the web form. The AiKPro
    code is **unconfirmed** (``None`` here until a human-approved probe finds
    it); candidates are listed in ``AIKPRO_PARAMKEY1_CANDIDATES``.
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

    @property
    def long_columns(self) -> list[str]:
        return ["compound_id", *self.entity_columns, self.value_column]


# Candidate paramKey1 values for AiKPro, to try (minimally, with human approval)
# against the live server. "A" is AiCAD; the AiKPro code was never observed.
AIKPRO_PARAMKEY1_CANDIDATES: tuple[str, ...] = ("B", "K", "P", "aikpro")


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
    param_key1=None,  # unknown — must be discovered via human-approved probe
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

MODELS: dict[str, ModelSpec] = {m.key: m for m in (AICAD, AIKPRO)}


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
