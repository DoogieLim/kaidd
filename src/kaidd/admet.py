"""ADMET endpoint catalog for WPLite (KAIDD platform ``wpLite``).

WPLite predicts a panel of ADMET / physicochemical endpoints for a *single*
molecule. This is a different shape from the MiLearn models: those predict a
homogeneous entity panel (targets, cell lines, isoforms) with ONE value column,
whereas each WPLite endpoint has its own scale and meaning (MW is daltons,
logP is unitless, hERG is a probability). So WPLite results are stored long —
``compound_id, property, value`` — and summarised **per endpoint**, never
aggregated across endpoints (no selectivity / Gini, those are meaningless here).

STATUS (confirmed 2026-12-11): WPLite/admet is the one MiLearn-adjacent KAIDD
tool confirmed genuinely LIVE — a browser submission (aspirin,
``CC(=O)Oc1ccccc1C(=O)O``) completed and returned real ADMET values, among them
MW 180.159, BBB 0.811, oral bioavailability 0.873, PPBR 73.18.

What is NOT confirmed, and why this catalog is marked SYNTHETIC:
  * the full endpoint list and KAIDD's exact canonical names, and
  * KAIDD's own flag thresholds.
The submission used the site's own form JS (``fn_data`` -> ``data.ajax``); the
raw multipart field names for a headless POST were not captured. So the live
submit contract is unconfirmed (see ``client.LiveTransport``), and the panel
below is a representative set of standard medicinal-chemistry ADMET endpoints.
The reference thresholds are GENERIC rules of thumb (Lipinski Ro5, the common
0.5 classifier cut, etc.), explicitly NOT KAIDD's. "Numbers by code,
interpretation by the LLM": code surfaces each value and applies only these
objective, clearly-labelled generic flags; the developability call is the LLM's.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class AdmetEndpoint:
    """One ADMET endpoint: its scale, how to read it, and a generic flag.

    ``kind`` is ``"value"`` (a physical quantity) or ``"prob"`` (a classifier
    probability in [0, 1]). ``direction`` records how a medicinal chemist reads
    it (for the LLM / digest), it does not drive any arithmetic. The generation
    fields (``gen_*``) are used only by the synthetic fixture generator.
    """

    name: str
    category: str  # physchem | absorption | distribution | toxicity
    kind: str  # "value" | "prob"
    direction: str  # lower_better | higher_better | in_range | neutral
    gen_center: float
    gen_sd: float
    gen_lo: float
    gen_hi: float
    flag_low: float | None = None  # generic heuristic: below this is a concern
    flag_high: float | None = None  # generic heuristic: above this is a concern
    integer: bool = False
    note: str = ""


#: Representative ADMET panel (SYNTHETIC — see module docstring). Order is the
#: display order in the digest. Thresholds are generic rules of thumb, NOT KAIDD.
DEFAULT_ADMET_PANEL: tuple[AdmetEndpoint, ...] = (
    # --- physicochemical (Lipinski rule-of-five inputs) ---
    AdmetEndpoint("molecular_weight", "physchem", "value", "in_range",
                  420.0, 90.0, 120.0, 900.0, flag_high=500.0,
                  note="Lipinski Ro5: MW <= 500."),
    AdmetEndpoint("logp", "physchem", "value", "in_range",
                  3.2, 1.3, -1.0, 8.0, flag_high=5.0,
                  note="Lipinski Ro5: cLogP <= 5."),
    AdmetEndpoint("hbd", "physchem", "value", "lower_better",
                  2.0, 1.3, 0.0, 10.0, flag_high=5.0, integer=True,
                  note="Lipinski Ro5: H-bond donors <= 5."),
    AdmetEndpoint("hba", "physchem", "value", "lower_better",
                  6.0, 2.2, 0.0, 18.0, flag_high=10.0, integer=True,
                  note="Lipinski Ro5: H-bond acceptors <= 10."),
    AdmetEndpoint("tpsa", "physchem", "value", "in_range",
                  90.0, 35.0, 0.0, 250.0, flag_high=140.0,
                  note="TPSA <= 140 A^2 favours oral absorption."),
    # --- absorption ---
    AdmetEndpoint("solubility_logs", "absorption", "value", "higher_better",
                  -4.0, 1.3, -9.0, 1.0, flag_low=-6.0,
                  note="log S (mol/L); < -6 is poorly soluble."),
    AdmetEndpoint("caco2_logpapp", "absorption", "value", "higher_better",
                  -4.8, 0.6, -7.0, -3.5, flag_low=-5.15,
                  note="log Papp (cm/s); > -5.15 is good permeability."),
    AdmetEndpoint("hia_prob", "absorption", "prob", "higher_better",
                  0.85, 0.15, 0.0, 1.0, flag_low=0.5,
                  note="P(human intestinal absorption); < 0.5 = likely poor."),
    AdmetEndpoint("oral_bioavailability_prob", "absorption", "prob", "higher_better",
                  0.55, 0.2, 0.0, 1.0, flag_low=0.5,
                  note="P(oral bioavailability >= 20%); < 0.5 = likely low."),
    # --- distribution (context-dependent, no one-sided flag) ---
    AdmetEndpoint("bbb_prob", "distribution", "prob", "neutral",
                  0.5, 0.25, 0.0, 1.0,
                  note="P(BBB penetrant). CNS wants high, peripheral wants low."),
    AdmetEndpoint("ppbr_percent", "distribution", "value", "neutral",
                  85.0, 12.0, 0.0, 100.0,
                  note="Plasma-protein-bound %. Very high = low free fraction."),
    # --- toxicity ---
    AdmetEndpoint("herg_prob", "toxicity", "prob", "lower_better",
                  0.35, 0.22, 0.0, 1.0, flag_high=0.5,
                  note="P(hERG block) — cardiotoxicity; >= 0.5 is a liability."),
    AdmetEndpoint("ames_prob", "toxicity", "prob", "lower_better",
                  0.3, 0.22, 0.0, 1.0, flag_high=0.5,
                  note="P(Ames mutagenic); >= 0.5 is a liability."),
    AdmetEndpoint("dili_prob", "toxicity", "prob", "lower_better",
                  0.4, 0.22, 0.0, 1.0, flag_high=0.5,
                  note="P(drug-induced liver injury); >= 0.5 is a liability."),
)

#: name -> endpoint, for lookups in analyze/digest.
ENDPOINTS_BY_NAME: dict[str, AdmetEndpoint] = {e.name: e for e in DEFAULT_ADMET_PANEL}

#: The four Lipinski rule-of-five endpoints (each has a ``flag_high``).
LIPINSKI_ENDPOINTS: tuple[str, ...] = ("molecular_weight", "logp", "hbd", "hba")

#: Short labels for the compact digest line.
SHORT_LABEL: dict[str, str] = {
    "molecular_weight": "MW",
    "logp": "logP",
    "hbd": "HBD",
    "hba": "HBA",
    "tpsa": "TPSA",
    "solubility_logs": "logS",
    "caco2_logpapp": "Caco2",
    "hia_prob": "HIA",
    "oral_bioavailability_prob": "oral-F",
    "bbb_prob": "BBB",
    "ppbr_percent": "PPB%",
    "herg_prob": "hERG",
    "ames_prob": "Ames",
    "dili_prob": "DILI",
}
