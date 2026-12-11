"""Step 4: deterministic aggregation and metrics.

All numbers are computed here, in code. Nothing in this module calls an LLM.

Two statistical traps are coded as explicit, named functions with the scale/
assumption baked into the name and docstring, because getting them wrong fails
*silently* (a plausible-looking number that means nothing):

TRAP 1 — inequality metrics on a log scale.
    pKd / pGI50 are already log-scale. A Gini coefficient computed directly on
    pKd barely separates a promiscuous compound from a selective one (observed:
    dasatinib 0.086 vs erlotinib 0.067). Converted to a *linear* binding
    constant (Ka = 10^pKd) it separates cleanly (0.959 vs 0.988). So
    ``selectivity_gini`` takes an explicit ``scale`` and converts to linear by
    default; the log path exists only to demonstrate the failure in tests.
    In practice the simple ``top1 - topN`` pKd margin works best (observed
    0.61 vs 3.28, a 5x gap), so that is the headline selectivity metric.

TRAP 2 — "count points beyond mean +/- 2 SD".
    With ~960 cell lines, ~22 fall beyond 2 SD by chance alone under a normal.
    Such a count is not evidence of anything. Instead compare a **pre-specified
    cohort** (defined before looking at results, in ``cell_lines.py``) against
    the rest with a Mann-Whitney U test. ``prespecified_cohort_test`` is the
    supported API; ``naive_outlier_count`` exists only to show the anti-pattern.

CROSS-VALIDATION — do the two panels agree?
    ``cross_panel_check`` flags the case where the top kinase cannot mechanis-
    tically drive the top cell-line sensitivity (e.g. sorafenib's top target
    KDR/VEGFR2 is an angiogenesis receptor that cannot act in a monoculture
    dish). It is a narrow, curated check, not a general concordance test:
    numbers alone cannot tell a model error from a mechanism in vitro misses.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import stats

from .admet import ENDPOINTS_BY_NAME, LIPINSKI_ENDPOINTS, SHORT_LABEL
from .families import family_of

logger = logging.getLogger(__name__)

HIT_PKD_THRESHOLD = 7.0

#: Kinase targets whose mechanism is NOT cell-autonomous: they act on the tumor
#: microenvironment (angiogenesis / endothelium), so binding them cannot drive
#: sensitivity in a single-cell-line monoculture assay. Used by the cross-panel
#: check. (VEGFR1/2/3 and TIE2.)
NON_CELL_AUTONOMOUS_TARGETS: frozenset[str] = frozenset(
    {"KDR", "FLT1", "FLT4", "TEK", "VEGFR1", "VEGFR2", "VEGFR3", "TIE2"}
)


# ---------------------------------------------------------------------------
# selectivity metrics (TRAP 1)
# ---------------------------------------------------------------------------

def gini(values: np.ndarray | list[float]) -> float:
    """Standard Gini coefficient of non-negative values.

    This is a pure inequality measure; it says nothing about scale. The caller
    is responsible for passing a quantity on a scale where inequality is
    meaningful (see ``selectivity_gini``).
    """
    x = np.sort(np.asarray(values, dtype=float))
    n = x.size
    if n == 0:
        return float("nan")
    if np.any(x < 0):
        raise ValueError("gini requires non-negative values")
    total = x.sum()
    if total == 0:
        return 0.0
    index = np.arange(1, n + 1)
    return float((2.0 * (index * x).sum()) / (n * total) - (n + 1.0) / n)


def selectivity_gini(pkd_values: np.ndarray | list[float], scale: str = "linear") -> float:
    """Gini-based selectivity of a kinase profile.

    ``scale="linear"`` (default, correct): converts pKd to the linear
    association constant Ka = 10**pKd before computing Gini. A selective
    compound (one dominant binder) yields a HIGH value; a promiscuous one a
    lower value.

    ``scale="log"`` (WRONG, for demonstration only): computes Gini directly on
    pKd. Because pKd is already logarithmic, this compresses the differences and
    fails to separate selective from promiscuous compounds. Kept so a test can
    show the failure explicitly.
    """
    pkd = np.asarray(pkd_values, dtype=float)
    if scale == "linear":
        return gini(np.power(10.0, pkd))
    if scale == "log":
        # pKd can be shifted to be non-negative without changing inequality of
        # a log quantity; this path is intentionally the misleading one.
        return gini(pkd - pkd.min() + 1e-9 if pkd.min() < 0 else pkd)
    raise ValueError(f"scale must be 'linear' or 'log', got {scale!r}")


def top_minus_nth_margin(sorted_desc: np.ndarray | list[float], n: int) -> float:
    """``values[0] - values[n-1]`` for a descending-sorted array.

    The practical selectivity metric: the drop from the best target to the
    n-th. Returns NaN if fewer than ``n`` values.
    """
    v = np.asarray(sorted_desc, dtype=float)
    if v.size < n:
        return float("nan")
    return float(v[0] - v[n - 1])


# ---------------------------------------------------------------------------
# AiKPro summary
# ---------------------------------------------------------------------------

@dataclass
class AiKProSummary:
    compound_id: str
    n_targets: int
    top_target: str
    top_pkd: float
    median_pkd: float
    n_hits: int
    hit_fraction: float
    top_targets: list[tuple[str, float]]
    margin_top_median: float
    margin_top6: float
    hit_families: dict[str, int]
    selectivity_gini_linear: float
    unknown_family_targets: list[str] = field(default_factory=list)


def summarize_aikpro(
    df: pd.DataFrame, top_n: int = 5, hit_threshold: float = HIT_PKD_THRESHOLD
) -> dict[str, AiKProSummary]:
    """One ``AiKProSummary`` per compound from a long AiKPro frame.

    Expects columns: compound_id, target, pKd_pred.
    """
    out: dict[str, AiKProSummary] = {}
    for cid, g in df.groupby("compound_id", sort=True):
        g = g.sort_values("pKd_pred", ascending=False).reset_index(drop=True)
        pkd = g["pKd_pred"].to_numpy(dtype=float)
        hits = g[g["pKd_pred"] >= hit_threshold]

        fam_counts: dict[str, int] = {}
        unknown: list[str] = []
        for t in hits["target"]:
            fam = family_of(str(t))
            if fam == "Unknown":
                unknown.append(str(t))
            fam_counts[fam] = fam_counts.get(fam, 0) + 1
        if unknown:
            logger.warning(
                "%s: %d hit target(s) have no family mapping: %s",
                cid, len(unknown), ", ".join(sorted(set(unknown))),
            )

        out[str(cid)] = AiKProSummary(
            compound_id=str(cid),
            n_targets=len(g),
            top_target=str(g.loc[0, "target"]),
            top_pkd=round(float(pkd[0]), 3),
            median_pkd=round(float(np.median(pkd)), 3),
            n_hits=int(len(hits)),
            hit_fraction=round(len(hits) / len(g), 4) if len(g) else 0.0,
            top_targets=[
                (str(r.target), round(float(r.pKd_pred), 3))
                for r in g.head(top_n).itertuples()
            ],
            margin_top_median=round(float(pkd[0] - np.median(pkd)), 3),
            margin_top6=round(top_minus_nth_margin(pkd, 6), 3),
            hit_families=dict(sorted(fam_counts.items())),
            selectivity_gini_linear=round(selectivity_gini(pkd, "linear"), 4),
            unknown_family_targets=sorted(set(unknown)),
        )
    return out


# ---------------------------------------------------------------------------
# AiGPro summary (GPCR antagonist panel; same shape as AiKPro, no kinase family)
# ---------------------------------------------------------------------------

@dataclass
class AiGProSummary:
    compound_id: str
    n_targets: int
    top_target: str
    top_pki: float
    median_pki: float
    n_hits: int
    hit_fraction: float
    top_targets: list[tuple[str, float]]
    margin_top_median: float
    margin_top6: float
    selectivity_gini_linear: float


def summarize_aigpro(
    df: pd.DataFrame, top_n: int = 5, hit_threshold: float = HIT_PKD_THRESHOLD
) -> dict[str, AiGProSummary]:
    """One ``AiGProSummary`` per compound from a long AiGPro frame.

    Expects columns: compound_id, target, pKi_pred. GPCR targets are not mapped
    to families here (the kinase family table does not apply), so this reports
    selectivity only — no family breakdown.
    """
    out: dict[str, AiGProSummary] = {}
    for cid, g in df.groupby("compound_id", sort=True):
        g = g.sort_values("pKi_pred", ascending=False).reset_index(drop=True)
        pki = g["pKi_pred"].to_numpy(dtype=float)
        hits = g[g["pKi_pred"] >= hit_threshold]
        out[str(cid)] = AiGProSummary(
            compound_id=str(cid),
            n_targets=len(g),
            top_target=str(g.loc[0, "target"]),
            top_pki=round(float(pki[0]), 3),
            median_pki=round(float(np.median(pki)), 3),
            n_hits=int(len(hits)),
            hit_fraction=round(len(hits) / len(g), 4) if len(g) else 0.0,
            top_targets=[
                (str(r.target), round(float(r.pKi_pred), 3))
                for r in g.head(top_n).itertuples()
            ],
            margin_top_median=round(float(pki[0] - np.median(pki)), 3),
            margin_top6=round(top_minus_nth_margin(pki, 6), 3),
            selectivity_gini_linear=round(selectivity_gini(pki, "linear"), 4),
        )
    return out


# ---------------------------------------------------------------------------
# AiP450 summary (CYP450 inhibition; LINEAR probability panel)
# ---------------------------------------------------------------------------

#: Probability at or above which an isoform is called "inhibited". This is a
#: linear probability in [0, 1] — NOT a log potency, so Gini/selectivity metrics
#: do not apply (see schema AIP450.value_is_log=False).
CYP_INHIBITION_THRESHOLD = 0.5


@dataclass
class AiP450Summary:
    compound_id: str
    n_isoforms: int
    inhibited: list[tuple[str, float]]  # (isoform, prob) with prob >= threshold
    n_inhibited: int
    max_isoform: str
    max_prob: float
    threshold: float = CYP_INHIBITION_THRESHOLD


def summarize_aip450(
    df: pd.DataFrame, threshold: float = CYP_INHIBITION_THRESHOLD
) -> dict[str, AiP450Summary]:
    """One ``AiP450Summary`` per compound from a long AiP450 frame.

    Expects columns: compound_id, isoform, inhibition_prob. Reports which CYP
    isoforms are predicted inhibited (prob >= threshold) — the drug-drug-
    interaction / ADME flag — rather than any inequality metric, because the
    value is a linear probability, not a potency.
    """
    out: dict[str, AiP450Summary] = {}
    for cid, g in df.groupby("compound_id", sort=True):
        g = g.sort_values("inhibition_prob", ascending=False).reset_index(drop=True)
        prob = g["inhibition_prob"].to_numpy(dtype=float)
        inhibited = [
            (str(r.isoform), round(float(r.inhibition_prob), 3))
            for r in g.itertuples()
            if float(r.inhibition_prob) >= threshold
        ]
        out[str(cid)] = AiP450Summary(
            compound_id=str(cid),
            n_isoforms=len(g),
            inhibited=inhibited,
            n_inhibited=len(inhibited),
            max_isoform=str(g.loc[0, "isoform"]),
            max_prob=round(float(prob[0]), 3),
            threshold=threshold,
        )
    return out


# ---------------------------------------------------------------------------
# WPLite summary (ADMET property panel; heterogeneous scales, no aggregation)
# ---------------------------------------------------------------------------

@dataclass
class WPLiteSummary:
    compound_id: str
    n_endpoints: int
    endpoints: dict[str, float]  # property -> value (all, in catalog order)
    lipinski_violations: list[str]  # human-readable, e.g. "MW 612.0>500"
    n_lipinski_violations: int
    passes_ro5: bool  # Lipinski rule of five: at most one violation
    tox_flags: list[tuple[str, float]]  # (property, prob) with prob >= flag_high
    absorption_flags: list[tuple[str, float]]  # (property, value) below flag_low
    unknown_endpoints: list[str] = field(default_factory=list)


def summarize_wplite(df: pd.DataFrame) -> dict[str, WPLiteSummary]:
    """One ``WPLiteSummary`` per compound from a long WPLite frame.

    Expects columns: compound_id, property, value. Each property lives on its
    own scale, so NOTHING is aggregated across properties (no mean, no Gini).
    Code applies only objective, generic (NOT KAIDD) heuristics from
    ``admet.py``: Lipinski rule-of-five violation count, toxicity-classifier
    flags (prob >= flag_high), and absorption flags (value < flag_low). The
    developability judgement is left to the LLM.

    An endpoint not in the catalog is not dropped silently: it is still kept in
    ``endpoints`` and listed in ``unknown_endpoints`` with a warning.
    """
    out: dict[str, WPLiteSummary] = {}
    catalog_order = list(ENDPOINTS_BY_NAME)
    for cid, g in df.groupby("compound_id", sort=True):
        values: dict[str, float] = {
            str(r.property): float(r.value) for r in g.itertuples()
        }
        # Order: catalog order first, then any extras, so the digest is stable.
        ordered = {k: values[k] for k in catalog_order if k in values}
        extras = [k for k in values if k not in ENDPOINTS_BY_NAME]
        for k in extras:
            ordered[k] = values[k]
        if extras:
            logger.warning(
                "%s: %d WPLite endpoint(s) not in catalog, kept but unflagged: %s",
                cid, len(extras), ", ".join(sorted(extras)),
            )

        lip: list[str] = []
        for name in LIPINSKI_ENDPOINTS:
            ep = ENDPOINTS_BY_NAME[name]
            if name in ordered and ep.flag_high is not None and ordered[name] > ep.flag_high:
                lbl = SHORT_LABEL.get(name, name)
                lip.append(f"{lbl} {ordered[name]:g}>{ep.flag_high:g}")

        tox: list[tuple[str, float]] = []
        absorp: list[tuple[str, float]] = []
        for name, val in ordered.items():
            ep = ENDPOINTS_BY_NAME.get(name)
            if ep is None:
                continue
            if ep.category == "toxicity" and ep.flag_high is not None and val >= ep.flag_high:
                tox.append((name, round(val, 3)))
            if ep.category == "absorption" and ep.flag_low is not None and val < ep.flag_low:
                absorp.append((name, round(val, 3)))

        out[str(cid)] = WPLiteSummary(
            compound_id=str(cid),
            n_endpoints=len(ordered),
            endpoints={k: round(v, 3) for k, v in ordered.items()},
            lipinski_violations=lip,
            n_lipinski_violations=len(lip),
            passes_ro5=len(lip) <= 1,
            tox_flags=tox,
            absorption_flags=absorp,
            unknown_endpoints=sorted(extras),
        )
    return out


# ---------------------------------------------------------------------------
# AiCAD summary
# ---------------------------------------------------------------------------

@dataclass
class AiCADSummary:
    compound_id: str
    n_cell_lines: int
    median_pgi50: float
    iqr_pgi50: float
    max_pgi50: float
    margin_max_median: float
    top_cell_lines: list[tuple[str, str, float]]  # (cell_line, tissue, pGI50)
    tissue_median_top: list[tuple[str, float]]
    tissue_median_bottom: list[tuple[str, float]]


def summarize_aicad(df: pd.DataFrame, top_n: int = 5) -> dict[str, AiCADSummary]:
    """One ``AiCADSummary`` per compound from a long AiCAD frame.

    Expects columns: compound_id, cell_line, tissue, pGI50_pred.
    """
    out: dict[str, AiCADSummary] = {}
    for cid, g in df.groupby("compound_id", sort=True):
        g = g.sort_values("pGI50_pred", ascending=False).reset_index(drop=True)
        v = g["pGI50_pred"].to_numpy(dtype=float)
        q1, q3 = np.percentile(v, [25, 75])
        tissue_med = g.groupby("tissue")["pGI50_pred"].median().sort_values(ascending=False)

        out[str(cid)] = AiCADSummary(
            compound_id=str(cid),
            n_cell_lines=len(g),
            median_pgi50=round(float(np.median(v)), 3),
            iqr_pgi50=round(float(q3 - q1), 3),
            max_pgi50=round(float(v[0]), 3),
            margin_max_median=round(float(v[0] - np.median(v)), 3),
            top_cell_lines=[
                (str(r.cell_line), str(r.tissue), round(float(r.pGI50_pred), 3))
                for r in g.head(top_n).itertuples()
            ],
            tissue_median_top=[
                (str(t), round(float(m), 3)) for t, m in tissue_med.head(3).items()
            ],
            tissue_median_bottom=[
                (str(t), round(float(m), 3)) for t, m in tissue_med.tail(3).items()
            ],
        )
    return out


# ---------------------------------------------------------------------------
# hypothesis testing (TRAP 2)
# ---------------------------------------------------------------------------

@dataclass
class CohortTestResult:
    compound_id: str
    cohort_name: str
    n_in: int
    n_out: int
    median_in: float
    median_out: float
    delta_median: float
    u_statistic: float
    p_value: float
    prespecified: bool = True

    @property
    def significant(self) -> bool:
        return self.p_value < 0.05


def prespecified_cohort_test(
    df: pd.DataFrame,
    cohort_members: list[str],
    cohort_name: str,
    compound_id: str,
    value_col: str = "pGI50_pred",
    entity_col: str = "cell_line",
    alternative: str = "greater",
) -> CohortTestResult:
    """Mann-Whitney U: is the pre-specified cohort more sensitive than the rest?

    ``cohort_members`` must be defined *before* looking at the data (they come
    from ``cell_lines.py`` markers). ``alternative="greater"`` tests whether the
    cohort's values are stochastically larger (more sensitive) than the rest.
    """
    g = df[df["compound_id"] == compound_id]
    in_mask = g[entity_col].isin(set(cohort_members))
    inside = g.loc[in_mask, value_col].to_numpy(dtype=float)
    outside = g.loc[~in_mask, value_col].to_numpy(dtype=float)
    if inside.size == 0 or outside.size == 0:
        raise ValueError(
            f"cohort {cohort_name!r} for {compound_id!r}: "
            f"n_in={inside.size}, n_out={outside.size}; need both > 0"
        )
    u, p = stats.mannwhitneyu(inside, outside, alternative=alternative)
    return CohortTestResult(
        compound_id=compound_id,
        cohort_name=cohort_name,
        n_in=int(inside.size),
        n_out=int(outside.size),
        median_in=round(float(np.median(inside)), 3),
        median_out=round(float(np.median(outside)), 3),
        delta_median=round(float(np.median(inside) - np.median(outside)), 3),
        u_statistic=float(u),
        p_value=float(p),
    )


def naive_outlier_count(values: np.ndarray | list[float], k: float = 2.0) -> int:
    """ANTI-PATTERN: count points beyond mean +/- k*SD.

    Do NOT use this as evidence. Under a normal with n=960 and k=2, ~22 points
    fall outside by chance. This exists only so a test can contrast it with a
    pre-specified cohort test. See module docstring, TRAP 2.
    """
    x = np.asarray(values, dtype=float)
    mu, sd = x.mean(), x.std()
    return int(np.sum(np.abs(x - mu) > k * sd))


# ---------------------------------------------------------------------------
# cross-panel validation
# ---------------------------------------------------------------------------

@dataclass
class CrossPanelFlag:
    compound_id: str
    kind: str
    message: str


def cross_panel_check(
    aikpro: AiKProSummary | None, aicad: AiCADSummary | None
) -> list[CrossPanelFlag]:
    """Flag disagreements between the AiKPro and AiCAD panels for one compound.

    Currently detects one curated, mechanistically grounded case: the top
    kinase is a non-cell-autonomous (angiogenesis/endothelial) target, which
    cannot drive sensitivity in a monoculture cell-line assay. When AiCAD still
    shows strong sensitivity, the two panels are telling different stories and
    the AiCAD signal must come from another (possibly off-target) mechanism.

    This is deliberately narrow. A clean concordance test is not possible from
    numbers alone — a mismatch can mean model error OR a mechanism in vitro
    cannot capture, and this function cannot distinguish them (it says so).
    """
    flags: list[CrossPanelFlag] = []
    if aikpro is None or aicad is None:
        return flags

    top_t = aikpro.top_target.upper()
    if top_t in NON_CELL_AUTONOMOUS_TARGETS:
        flags.append(
            CrossPanelFlag(
                compound_id=aikpro.compound_id,
                kind="non_cell_autonomous_top_target",
                message=(
                    f"Top kinase {aikpro.top_target} (pKd {aikpro.top_pkd}) is an "
                    f"angiogenesis/endothelial target that cannot act in a "
                    f"monoculture cell-line assay. Yet AiCAD's most sensitive "
                    f"tissue is '{aicad.tissue_median_top[0][0]}'. The panels "
                    f"disagree mechanistically: the AiCAD signal must come from "
                    f"another (possibly off-target) mechanism. Numbers alone "
                    f"cannot distinguish model error from an in-vitro-invisible "
                    f"mechanism."
                ),
            )
        )
    return flags
