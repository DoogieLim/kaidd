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

from .cell_lines import CellLine, build_panel
from .families import DEFAULT_KINASE_PANEL

#: Marker stamped into every synthetic row (a column value) and file header.
SYNTHETIC_MARKER = "SYNTHETIC_NOT_KAIDD"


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
