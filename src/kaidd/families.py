"""Kinase family (group) mapping for AiKPro targets.

Scope & source: a curated set of ~200 commonly profiled human protein kinases,
labelled with their group from the Manning et al. (2002) kinome classification
("The Protein Kinase Complement of the Human Genome", Science 298:1912).
Groups: TK (tyrosine kinase), TKL (tyrosine-kinase-like), STE, CK1, AGC, CAMK,
CMGC, and OTHER (atypical / unclassified in this table).

This is a teaching-scale table, not an authoritative kinome. It exists so that
``analyze.py`` can answer "which kinase families did the hits fall in?" and so
the synthetic generator can plant biologically sensible signals. A target that
is not in this table maps to ``"Unknown"`` and ``analyze.py`` warns about it
rather than guessing a group.

Gene symbols are HGNC-style; common aliases are given in comments.
"""

from __future__ import annotations

# group -> gene symbols
_GROUPS: dict[str, list[str]] = {
    "TK": [
        "ABL1", "ABL2", "EGFR", "ERBB2", "ERBB3", "ERBB4",
        "KIT", "PDGFRA", "PDGFRB", "KDR", "FLT1", "FLT3", "FLT4",
        "FGFR1", "FGFR2", "FGFR3", "FGFR4", "MET", "ALK", "ROS1", "RET",
        "SRC", "LYN", "LCK", "FYN", "HCK", "FGR", "YES1", "BLK", "FRK",
        "JAK1", "JAK2", "JAK3", "TYK2",
        "BTK", "ITK", "TEC", "TXK", "BMX",
        "SYK", "ZAP70", "INSR", "IGF1R",
        "NTRK1", "NTRK2", "NTRK3", "AXL", "MERTK", "TYRO3",
        "EPHA2", "EPHA3", "EPHB2", "EPHB4", "DDR1", "DDR2",
        "CSF1R", "TEK", "TIE1", "PTK2", "PTK2B",
    ],
    "TKL": [
        "BRAF", "RAF1", "ARAF", "MAP3K7", "IRAK1", "IRAK4",
        "RIPK1", "RIPK2", "RIPK3", "LRRK2", "ACVR1", "TGFBR1", "TGFBR2",
        "BMPR1A", "BMPR2", "MAP3K9", "MAP3K11", "LIMK1", "LIMK2", "ILK",
    ],
    "STE": [
        "MAP2K1", "MAP2K2", "MAP2K3", "MAP2K4", "MAP2K6", "MAP2K7",
        "MAP3K1", "MAP3K5", "STK4", "STK3", "PAK1", "PAK2", "PAK4",
        "SLK", "OXSR1", "STK39", "TAOK1", "MAP4K4", "MINK1", "TNIK",
    ],
    "CK1": [
        "CSNK1A1", "CSNK1D", "CSNK1E", "CSNK1G1", "CSNK1G2", "CSNK1G3",
        "VRK1", "VRK2", "TTBK1", "TTBK2",
    ],
    "AGC": [
        "AKT1", "AKT2", "AKT3", "PRKACA", "PRKCA", "PRKCB", "PRKCD",
        "PRKCE", "PRKCZ", "ROCK1", "ROCK2", "RPS6KB1", "RPS6KA1",
        "RPS6KA3", "SGK1", "PDPK1", "PKN1", "PKN2", "GRK2", "LATS1",
        "LATS2", "STK38", "DMPK",
    ],
    "CAMK": [
        "CAMK1", "CAMK2A", "CAMK2B", "CAMK2D", "CAMK2G", "CAMK4",
        "CAMKK1", "CAMKK2", "MAPKAPK2", "MAPKAPK3", "MKNK1", "MKNK2",
        "CHEK1", "CHEK2", "PRKAA1", "PRKAA2", "MARK1", "MARK2", "MARK3",
        "MELK", "DAPK1", "DAPK3", "PIM1", "PIM2", "PIM3", "STK11",
        "BRSK1", "SIK1", "SIK2", "NUAK1", "PHKG1", "PHKG2", "DCLK1",
    ],
    "CMGC": [
        "CDK1", "CDK2", "CDK4", "CDK5", "CDK6", "CDK7", "CDK8", "CDK9",
        "CDK12", "CDK13", "GSK3A", "GSK3B", "MAPK1", "MAPK3", "MAPK8",
        "MAPK9", "MAPK10", "MAPK11", "MAPK14", "MAPK12", "MAPK13",
        "DYRK1A", "DYRK1B", "DYRK2", "CLK1", "CLK2", "CLK3", "CLK4",
        "CSNK2A1", "CSNK2A2", "HIPK1", "HIPK2", "SRPK1", "SRPK2",
    ],
    "OTHER": [
        "AURKA", "AURKB", "AURKC", "PLK1", "PLK2", "PLK3", "PLK4",
        "NEK1", "NEK2", "NEK6", "NEK7", "NEK9", "BUB1", "BUB1B", "TTK",
        "WEE1", "CDC7", "GSG2", "IKBKB", "IKBKE", "CHUK", "TBK1",
        "PINK1", "ULK1", "ULK2", "ATM", "ATR", "PRKDC", "MTOR", "SMG1",
        "PIK3CA", "PIK3CB", "PIK3CD", "PIK3CG", "SPHK1", "SPHK2",
    ],
}

# Common alias -> canonical gene symbol used in the table (for lookups).
ALIASES: dict[str, str] = {
    "VEGFR2": "KDR",
    "VEGFR1": "FLT1",
    "VEGFR3": "FLT4",
    "TIE2": "TEK",
    "FAK": "PTK2",
    "PYK2": "PTK2B",
    "MEK1": "MAP2K1",
    "MEK2": "MAP2K2",
    "ASK1": "MAP3K5",
    "MST1": "STK4",
    "MST2": "STK3",
    "TAK1": "MAP3K7",
    "ERK1": "MAPK3",
    "ERK2": "MAPK1",
    "JNK1": "MAPK8",
    "JNK2": "MAPK9",
    "JNK3": "MAPK10",
    "P38A": "MAPK14",
    "P38B": "MAPK11",
    "CK2A": "CSNK2A1",
    "CHK1": "CHEK1",
    "CHK2": "CHEK2",
    "PKA": "PRKACA",
    "PDK1": "PDPK1",
    "MPS1": "TTK",
    "HASPIN": "GSG2",
    "IKKB": "IKBKB",
    "IKKA": "CHUK",
    "LKB1": "STK11",
    "P70S6K": "RPS6KB1",
    "RSK1": "RPS6KA1",
    "MK2": "MAPKAPK2",
    "DNAPK": "PRKDC",
    "AMPKA1": "PRKAA1",
    "AMPKA2": "PRKAA2",
}

# gene symbol -> group
KINASE_FAMILIES: dict[str, str] = {
    gene: group for group, genes in _GROUPS.items() for gene in genes
}

#: The default AiKPro target panel used by the synthetic generator: every
#: kinase in this table, in a stable order.
DEFAULT_KINASE_PANEL: list[str] = [
    gene for genes in _GROUPS.values() for gene in genes
]


def family_of(target: str) -> str:
    """Return the Manning group for a kinase symbol or alias.

    Unknown targets return ``"Unknown"`` (the caller should warn, not guess).
    """
    t = target.strip().upper()
    if t in KINASE_FAMILIES:
        return KINASE_FAMILIES[t]
    if t in ALIASES:
        return KINASE_FAMILIES[ALIASES[t]]
    return "Unknown"


if __name__ == "__main__":  # pragma: no cover - quick manual check
    from collections import Counter

    counts = Counter(KINASE_FAMILIES.values())
    print(f"{len(KINASE_FAMILIES)} kinases across {len(counts)} groups")
    for g, n in counts.most_common():
        print(f"  {g:6s} {n}")
