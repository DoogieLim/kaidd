"""Step 4b: compress the analysis into a compact markdown block for the LLM.

The whole design hinges on this step. Raw results are ~200 rows/compound
(AiKPro) and ~960 rows/compound (AiCAD) — thousands of rows. Feeding those to
an LLM is both expensive and *dangerous*: if the LLM does the arithmetic, a
wrong sum goes unnoticed. So all numbers are computed in ``analyze.py`` and this
step emits only a short, human-readable summary — markdown, which carries the
same information in far fewer tokens than JSON (observed ~16% of the size).

A digest built from synthetic data carries a prominent warning on the first
line, so a reader (human or model) is never misled about what it is.
"""

from __future__ import annotations

import json

from .analyze import (
    AiCADSummary,
    AiGProSummary,
    AiKProSummary,
    AiP450Summary,
    CohortTestResult,
    CrossPanelFlag,
)

SYNTHETIC_WARNING = (
    "> ⚠️ SYNTHETIC DATA — generated for testing, NOT real KAIDD predictions. "
    "Do not draw any scientific conclusion from the numbers below."
)

INTERPRETATION_NOTE = (
    "> Values are *model predictions*, not measurements. pKd is predicted "
    "kinase binding; pGI50 is predicted cell-line sensitivity (not human "
    "efficacy). Results depend on which targets/cell lines are in the panel "
    "(applicability domain)."
)


def _fmt_p(p: float) -> str:
    return f"{p:.1e}" if p < 1e-3 else f"{p:.3f}"


def _aikpro_line(s: AiKProSummary) -> str:
    fams = ", ".join(f"{k}({v})" for k, v in s.hit_families.items()) or "none"
    tops = ", ".join(f"{t}:{v}" for t, v in s.top_targets[:3])
    return (
        f"- **AiKPro** · top **{s.top_target}** (pKd {s.top_pkd}) · "
        f"{s.n_hits} hits ({s.hit_fraction:.1%}) · "
        f"margin top1−6th {s.margin_top6} · linear-Gini {s.selectivity_gini_linear} · "
        f"hit families: {fams} · top3: {tops}"
    )


def _aigpro_line(s: AiGProSummary) -> str:
    tops = ", ".join(f"{t}:{v}" for t, v in s.top_targets[:3])
    return (
        f"- **AiGPro** (GPCR) · top **{s.top_target}** (pKi {s.top_pki}) · "
        f"{s.n_hits} hits ({s.hit_fraction:.1%}) · "
        f"margin top1−6th {s.margin_top6} · linear-Gini {s.selectivity_gini_linear} · "
        f"top3: {tops}"
    )


def _aip450_line(s: AiP450Summary) -> str:
    if s.inhibited:
        inh = ", ".join(f"{iso}:{p}" for iso, p in s.inhibited)
    else:
        inh = "none above threshold"
    return (
        f"- **AiP450** (CYP/ADME) · {s.n_inhibited}/{s.n_isoforms} isoform(s) "
        f"predicted inhibited (p≥{s.threshold}) · max {s.max_isoform} ({s.max_prob}) · "
        f"inhibited: {inh}"
    )


def _aicad_line(s: AiCADSummary) -> str:
    top_lines = ", ".join(
        f"{n}({t}):{v}" for n, t, v in s.top_cell_lines[:3]
    )
    top_tis = ", ".join(f"{t}:{m}" for t, m in s.tissue_median_top[:2])
    bot_tis = ", ".join(f"{t}:{m}" for t, m in s.tissue_median_bottom[:2])
    return (
        f"- **AiCAD** · median pGI50 {s.median_pgi50} (IQR {s.iqr_pgi50}) · "
        f"max {s.max_pgi50} (Δ+{s.margin_max_median}) · "
        f"top tissues {top_tis} · bottom {bot_tis} · top lines: {top_lines}"
    )


def build_digest(
    aikpro: dict[str, AiKProSummary] | None = None,
    aicad: dict[str, AiCADSummary] | None = None,
    cohort_tests: dict[str, list[CohortTestResult]] | None = None,
    cross_flags: dict[str, list[CrossPanelFlag]] | None = None,
    synthetic: bool = True,
    aigpro: dict[str, AiGProSummary] | None = None,
    aip450: dict[str, AiP450Summary] | None = None,
) -> str:
    """Assemble the markdown digest block for the LLM prompt."""
    aikpro = aikpro or {}
    aicad = aicad or {}
    cohort_tests = cohort_tests or {}
    cross_flags = cross_flags or {}
    aigpro = aigpro or {}
    aip450 = aip450 or {}

    compounds = sorted(set(aikpro) | set(aicad) | set(aigpro) | set(aip450))
    lines: list[str] = []
    if synthetic:
        lines.append(SYNTHETIC_WARNING)
    lines.append(INTERPRETATION_NOTE)
    lines.append("")
    lines.append(f"# KAIDD MiLearn digest — {len(compounds)} compound(s)")
    lines.append("")

    for cid in compounds:
        lines.append(f"## {cid}")
        if cid in aikpro:
            lines.append(_aikpro_line(aikpro[cid]))
            if aikpro[cid].unknown_family_targets:
                lines.append(
                    f"  - ⚠️ unmapped-family hit targets: "
                    f"{', '.join(aikpro[cid].unknown_family_targets)}"
                )
        if cid in aigpro:
            lines.append(_aigpro_line(aigpro[cid]))
        if cid in aicad:
            lines.append(_aicad_line(aicad[cid]))
        if cid in aip450:
            lines.append(_aip450_line(aip450[cid]))

        for ct in cohort_tests.get(cid, []):
            star = " **(significant)**" if ct.significant else ""
            lines.append(
                f"- **Cohort** {ct.cohort_name}: Δmedian {ct.delta_median:+} "
                f"(in={ct.median_in} vs out={ct.median_out}, n={ct.n_in}/{ct.n_out}) "
                f"p={_fmt_p(ct.p_value)}{star}"
            )
        flags = cross_flags.get(cid, [])
        if flags:
            for f in flags:
                lines.append(f"- 🚩 **Cross-panel** [{f.kind}]: {f.message}")
        elif cid in aikpro and cid in aicad:
            lines.append("- Cross-panel: no mechanistic conflict detected")
        lines.append("")

    return "\n".join(lines).rstrip() + "\n"


def summaries_to_json(
    aikpro: dict[str, AiKProSummary], aicad: dict[str, AiCADSummary]
) -> str:
    """Serialize the summaries to JSON (used to show the token savings)."""
    from dataclasses import asdict

    return json.dumps(
        {
            "aikpro": {k: asdict(v) for k, v in aikpro.items()},
            "aicad": {k: asdict(v) for k, v in aicad.items()},
        },
        ensure_ascii=False,
        indent=2,
    )
