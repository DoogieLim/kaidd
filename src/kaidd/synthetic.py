"""Synthetic result generator (fixtures).

Produces long-format AiKPro and AiCAD results with **planted, known
pharmacology**, so the analysis code can be tested against ground truth:

    imatinib   -> ABL1 is the top kinase; selective (few hits)
    gefitinib  -> EGFR only hit; single family (TK/ERBB)
    erlotinib  -> EGFR only hit; single family
    dasatinib  -> promiscuous; >= 15 hits (SRC family + ABL + more)
    nilotinib  -> ABL1 top; BCR-ABL selective
    sorafenib  -> KDR (VEGFR2) top kinase, but top cell lines are kidney/liver
                  -> an intentional cross-panel mismatch (angiogenesis target
                     cannot act in a monoculture dish)

For AiCAD, BCR-ABL inhibitors are made more potent in the pre-specified
BCR-ABL+ cohort, and EGFR inhibitors in the EGFR-mutant cohort, by a fixed
delta — so ``analyze.py``'s pre-specified-cohort test recovers a clean signal.

CRITICAL: every synthetic row carries ``data_source == SYNTHETIC_MARKER`` as a
column, and every written file gets a comment header. This data must never be
mistaken for real KAIDD output weeks from now.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .admet import DEFAULT_ADMET_PANEL, AdmetEndpoint
from .cell_lines import CellLine, build_panel
from .families import DEFAULT_KINASE_PANEL

#: Marker stamped into every synthetic row (a column value) and file header.
SYNTHETIC_MARKER = "SYNTHETIC_NOT_KAIDD"


#: A small, representative GPCR drug-target panel for AiGPro (synthetic).
DEFAULT_GPCR_PANEL: tuple[str, ...] = (
    "ADRB1", "ADRB2", "ADRA1A", "ADRA2A", "DRD2", "DRD3", "HTR1A", "HTR2A",
    "HRH1", "CHRM1", "CHRM3", "OPRM1", "OPRK1", "CNR1", "CNR2", "ADORA2A",
    "AGTR1", "CCR5", "CXCR4", "HTR2C",
)

#: The standard CYP450 DDI isoform panel for AiP450 (synthetic).
DEFAULT_CYP_PANEL: tuple[str, ...] = (
    "CYP1A2", "CYP2B6", "CYP2C8", "CYP2C9", "CYP2C19", "CYP2D6", "CYP3A4",
)


@dataclass(frozen=True)
class DrugProfile:
    name: str
    smiles: str
    # explicit strong kinase pKd values (target -> pKd); unlisted -> baseline
    kinase_hits: dict[str, float] = field(default_factory=dict)
    kinase_baseline: float = 4.3  # true non-binders sit near pKd 4
    # AiCAD: additive pGI50 boost for cell lines carrying a marker
    cohort_boost: dict[str, float] = field(default_factory=dict)
    # AiCAD: additive pGI50 boost for a tissue
    tissue_boost: dict[str, float] = field(default_factory=dict)
    cell_baseline: float = 4.8
    # AiGPro: explicit GPCR antagonist potency (target -> pKi); unlisted -> baseline
    gpcr_hits: dict[str, float] = field(default_factory=dict)
    gpcr_baseline: float = 4.5
    # AiP450: explicit CYP inhibition probability (isoform -> prob in [0,1])
    cyp_hits: dict[str, float] = field(default_factory=dict)
    cyp_baseline: float = 0.08


# SMILES are canonical-ish inputs; prepare.py canonicalizes them downstream.
DRUGS: dict[str, DrugProfile] = {
    "imatinib": DrugProfile(
        name="imatinib",
        smiles="Cc1ccc(cc1Nc1nccc(n1)-c1cccnc1)NC(=O)c1ccc(cc1)CN1CCN(C)CC1",
        kinase_hits={
            "ABL1": 9.0, "ABL2": 8.2, "KIT": 8.1, "PDGFRA": 8.3,
            "PDGFRB": 8.2, "DDR1": 7.8, "DDR2": 7.2, "CSF1R": 7.0,
        },
        cohort_boost={"BCR_ABL": 2.0},
        tissue_boost={"blood": 0.4},
        cyp_hits={"CYP3A4": 0.72, "CYP2D6": 0.58, "CYP2C9": 0.41},
    ),
    "nilotinib": DrugProfile(
        name="nilotinib",
        smiles="Cc1cn(cn1)-c1cc(NC(=O)c2ccc(C)c(Nc3nccc(n3)-c3cccnc3)c2)cc(c1)C(F)(F)F",
        kinase_hits={
            "ABL1": 9.3, "ABL2": 8.5, "KIT": 7.8, "PDGFRA": 7.9,
            "PDGFRB": 7.8, "DDR1": 8.2, "DDR2": 7.5,
        },
        cohort_boost={"BCR_ABL": 2.2},
        tissue_boost={"blood": 0.4},
        cyp_hits={"CYP3A4": 0.68, "CYP2C8": 0.44},
    ),
    "dasatinib": DrugProfile(
        name="dasatinib",
        smiles="Cc1nc(Nc2ncc(s2)C(=O)Nc2c(C)cccc2Cl)cc(n1)N1CCN(CCO)CC1",
        kinase_hits={
            "ABL1": 8.8, "ABL2": 8.5, "SRC": 8.9, "LYN": 8.6, "LCK": 8.7,
            "FYN": 8.5, "HCK": 8.4, "FGR": 8.3, "YES1": 8.4, "BLK": 8.2,
            "FRK": 7.6, "KIT": 8.0, "PDGFRA": 7.9, "PDGFRB": 8.0,
            "EPHA2": 7.8, "EPHB2": 7.5, "EPHB4": 7.4, "BTK": 7.6,
            "TEC": 7.3, "DDR1": 7.7, "DDR2": 7.5, "CSK": 7.4,
        },
        cohort_boost={"BCR_ABL": 2.1},
        tissue_boost={"blood": 0.5},
    ),
    "gefitinib": DrugProfile(
        name="gefitinib",
        smiles="COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
        kinase_hits={"EGFR": 9.0, "ERBB2": 5.8, "ERBB4": 5.5},
        cohort_boost={"EGFR_mut": 2.2},
        tissue_boost={"lung": 0.5},
    ),
    "erlotinib": DrugProfile(
        name="erlotinib",
        smiles="COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",
        kinase_hits={"EGFR": 8.8, "ERBB2": 5.8},
        cohort_boost={"EGFR_mut": 2.0},
        tissue_boost={"lung": 0.5},
    ),
    "sorafenib": DrugProfile(
        name="sorafenib",
        smiles="CNC(=O)c1cc(Oc2ccc(NC(=O)Nc3ccc(Cl)c(c3)C(F)(F)F)cc2)ccn1",
        kinase_hits={
            "KDR": 9.2, "FLT4": 8.2, "FLT1": 8.0, "PDGFRB": 7.9,
            "KIT": 7.6, "BRAF": 7.8, "RAF1": 8.0, "RET": 7.5, "FLT3": 7.7,
        },
        # No cohort boost. Potency concentrated in kidney/liver -> the top
        # AiCAD cell lines will NOT be explained by the top kinase (KDR is an
        # endothelial/angiogenesis target that cannot act in a monoculture).
        tissue_boost={"kidney": 2.3, "liver": 2.0},
        cyp_hits={"CYP3A4": 0.55, "CYP2C9": 0.63, "CYP2C8": 0.5},
    ),
}

#: The six drugs used as the default demo/test set.
DEFAULT_DRUGS: tuple[str, ...] = tuple(DRUGS)

HIT_PKD_THRESHOLD = 7.0


def _rng(seed: int, salt: str) -> np.random.Generator:
    # Per-(drug, panel) stream so adding a drug doesn't shift others' noise.
    # Use a stable hash (sha256), NOT the built-in hash(), which is salted per
    # process by PYTHONHASHSEED and would make this generator non-deterministic
    # across runs.
    digest = hashlib.sha256(salt.encode("utf-8")).digest()
    salt_int = int.from_bytes(digest[:8], "little")
    mix = (seed * 1_000_003 + salt_int) % (2**32)
    return np.random.default_rng(mix)


def generate_aikpro(
    drug_names: list[str] | None = None,
    panel: list[str] | None = None,
    seed: int = 20261211,
    noise_sd: float = 0.25,
) -> pd.DataFrame:
    """Generate synthetic AiKPro results (long format).

    Columns: compound_id, target, pKd_pred, data_source.
    """
    drug_names = list(drug_names or DEFAULT_DRUGS)
    panel = list(panel or DEFAULT_KINASE_PANEL)
    rows: list[dict] = []
    for name in drug_names:
        prof = DRUGS[name]
        rng = _rng(seed, f"aikpro:{name}")
        for target in panel:
            base = prof.kinase_hits.get(target, prof.kinase_baseline)
            val = float(np.clip(base + rng.normal(0, noise_sd), 4.0, 11.0))
            rows.append(
                {
                    "compound_id": name,
                    "target": target,
                    "pKd_pred": round(val, 3),
                    "data_source": SYNTHETIC_MARKER,
                }
            )
    return pd.DataFrame(rows)


def generate_aicad(
    drug_names: list[str] | None = None,
    panel: list[CellLine] | None = None,
    seed: int = 20261211,
    noise_sd: float = 0.30,
) -> pd.DataFrame:
    """Generate synthetic AiCAD results (long format).

    Columns: compound_id, cell_line, tissue, pGI50_pred, data_source.
    """
    drug_names = list(drug_names or DEFAULT_DRUGS)
    panel = panel or build_panel()
    rows: list[dict] = []
    for name in drug_names:
        prof = DRUGS[name]
        rng = _rng(seed, f"aicad:{name}")
        for cl in panel:
            val = prof.cell_baseline
            for marker, boost in prof.cohort_boost.items():
                if marker in cl.markers:
                    val += boost
            val += prof.tissue_boost.get(cl.tissue, 0.0)
            val = float(np.clip(val + rng.normal(0, noise_sd), 3.5, 9.5))
            rows.append(
                {
                    "compound_id": name,
                    "cell_line": cl.name,
                    "tissue": cl.tissue,
                    "pGI50_pred": round(val, 3),
                    "data_source": SYNTHETIC_MARKER,
                }
            )
    return pd.DataFrame(rows)


def generate_aigpro(
    drug_names: list[str] | None = None,
    panel: list[str] | None = None,
    seed: int = 20261211,
    noise_sd: float = 0.25,
) -> pd.DataFrame:
    """Generate synthetic AiGPro results (long format).

    Columns: compound_id, target, pKi_pred, data_source. Same panel shape as
    AiKPro (a target panel with a log-scale potency), so the selectivity
    machinery in ``analyze.py`` applies unchanged. The demo kinase inhibitors
    carry no real GPCR pharmacology, so by design they sit near baseline here
    (an honest "nothing selective" profile) unless ``gpcr_hits`` is set.
    """
    drug_names = list(drug_names or DEFAULT_DRUGS)
    panel = list(panel or DEFAULT_GPCR_PANEL)
    rows: list[dict] = []
    for name in drug_names:
        prof = DRUGS[name]
        rng = _rng(seed, f"aigpro:{name}")
        for target in panel:
            base = prof.gpcr_hits.get(target, prof.gpcr_baseline)
            val = float(np.clip(base + rng.normal(0, noise_sd), 4.0, 11.0))
            rows.append(
                {
                    "compound_id": name,
                    "target": target,
                    "pKi_pred": round(val, 3),
                    "data_source": SYNTHETIC_MARKER,
                }
            )
    return pd.DataFrame(rows)


def _gen_admet_value(ep: AdmetEndpoint, rng: np.random.Generator) -> float:
    """One plausible synthetic value for an ADMET endpoint, within its range."""
    val = float(np.clip(rng.normal(ep.gen_center, ep.gen_sd), ep.gen_lo, ep.gen_hi))
    if ep.integer:
        return float(int(round(val)))
    return round(val, 3)


def generate_wplite(
    drug_names: list[str] | None = None,
    panel: tuple[AdmetEndpoint, ...] | None = None,
    seed: int = 20261211,
) -> pd.DataFrame:
    """Generate synthetic WPLite ADMET results (long format).

    Columns: compound_id, property, value, data_source. One row per ADMET
    endpoint per compound. Each endpoint is drawn from its own plausible
    distribution (see ``admet.py``) seeded per compound, so values are
    deterministic and vary across compounds — enough to exercise the Lipinski /
    liability flags — but they carry NO real pharmacology and are stamped
    SYNTHETIC. Unlike the MiLearn generators there is no planted ground truth:
    WPLite endpoints are heterogeneous physicochemical/ADMET properties, not a
    target panel, so there is nothing meaningful to plant per demo drug.
    """
    drug_names = list(drug_names or DEFAULT_DRUGS)
    panel = panel or DEFAULT_ADMET_PANEL
    rows: list[dict] = []
    for name in drug_names:
        rng = _rng(seed, f"wplite:{name}")
        for ep in panel:
            rows.append(
                {
                    "compound_id": name,
                    "property": ep.name,
                    "value": _gen_admet_value(ep, rng),
                    "data_source": SYNTHETIC_MARKER,
                }
            )
    return pd.DataFrame(rows)


def generate_aip450(
    drug_names: list[str] | None = None,
    panel: list[str] | None = None,
    seed: int = 20261211,
    noise_sd: float = 0.04,
) -> pd.DataFrame:
    """Generate synthetic AiP450 results (long format).

    Columns: compound_id, isoform, inhibition_prob, data_source. The value is a
    LINEAR inhibition probability in [0, 1] (not a log potency), one row per CYP
    isoform. Planted ``cyp_hits`` give a few drugs realistic CYP3A4/2C9
    inhibition so the ADME/DDI digest has signal.
    """
    drug_names = list(drug_names or DEFAULT_DRUGS)
    panel = list(panel or DEFAULT_CYP_PANEL)
    rows: list[dict] = []
    for name in drug_names:
        prof = DRUGS[name]
        rng = _rng(seed, f"aip450:{name}")
        for iso in panel:
            base = prof.cyp_hits.get(iso, prof.cyp_baseline)
            val = float(np.clip(base + rng.normal(0, noise_sd), 0.0, 1.0))
            rows.append(
                {
                    "compound_id": name,
                    "isoform": iso,
                    "inhibition_prob": round(val, 3),
                    "data_source": SYNTHETIC_MARKER,
                }
            )
    return pd.DataFrame(rows)
