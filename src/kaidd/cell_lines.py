"""AiCAD cell-line panel: tissue annotations and molecular markers.

AiCAD predicts sensitivity (pGI50) across ~960 cancer cell lines. This module
provides:

 - a curated set of ~90 real, well-known cell lines with correct tissue and
   driver-mutation markers (BCR-ABL+, EGFR-mut, BRAF-V600E, KRAS-mut, HER2-amp,
   MET-amp), and
 - a deterministic synthetic fill to bring the panel up to ~960, so the pipeline
   can be exercised at realistic scale.

The molecular markers define **pre-specified cohorts** for hypothesis testing in
``analyze.py`` (e.g. "is the BCR-ABL+ cohort more sensitive than the rest?").
Defining the cohort here, *before* looking at any result, is what separates a
real hypothesis test from fishing through 960 cell lines for something that
looks interesting. See the docstring in ``analyze.py``.

Synthetic fill lines are named ``SYN-<TISSUE>-<n>`` so they are never mistaken
for real cell lines.
"""

from __future__ import annotations

from dataclasses import dataclass

TISSUES: tuple[str, ...] = (
    "blood", "lung", "breast", "colon", "skin", "cns", "ovary", "kidney",
    "prostate", "pancreas", "liver", "stomach", "bone", "bladder", "cervix",
    "head_neck", "esophagus", "thyroid", "endometrium", "soft_tissue",
)


@dataclass(frozen=True)
class CellLine:
    name: str
    tissue: str
    markers: frozenset[str] = frozenset()
    synthetic: bool = False


# --- curated real cell lines -------------------------------------------------
# (name, tissue, markers)
_CURATED: list[tuple[str, str, tuple[str, ...]]] = [
    # blood — BCR-ABL+ (CML / Ph+ lines)
    ("K562", "blood", ("BCR_ABL",)),
    ("KU812", "blood", ("BCR_ABL",)),
    ("MEG-01", "blood", ("BCR_ABL",)),
    ("KCL-22", "blood", ("BCR_ABL",)),
    ("LAMA-84", "blood", ("BCR_ABL",)),
    ("BV-173", "blood", ("BCR_ABL",)),
    ("KBM-7", "blood", ("BCR_ABL",)),
    # blood — other
    ("HL-60", "blood", ()),
    ("THP-1", "blood", ()),
    ("Jurkat", "blood", ()),
    ("MOLT-4", "blood", ()),
    ("CCRF-CEM", "blood", ()),
    ("Raji", "blood", ()),
    ("U937", "blood", ()),
    ("KG-1", "blood", ()),
    ("MV4-11", "blood", ("FLT3_ITD",)),
    ("MOLM-13", "blood", ("FLT3_ITD",)),
    # lung
    ("A549", "lung", ("KRAS_mut",)),
    ("NCI-H460", "lung", ("KRAS_mut",)),
    ("NCI-H1299", "lung", ()),
    ("NCI-H23", "lung", ("KRAS_mut",)),
    ("PC-9", "lung", ("EGFR_mut",)),
    ("HCC827", "lung", ("EGFR_mut",)),
    ("NCI-H1975", "lung", ("EGFR_mut",)),
    ("Calu-1", "lung", ("KRAS_mut",)),
    ("NCI-H358", "lung", ("KRAS_mut",)),
    # breast
    ("MCF7", "breast", ()),
    ("MDA-MB-231", "breast", ("KRAS_mut",)),
    ("T-47D", "breast", ()),
    ("BT-474", "breast", ("HER2_amp",)),
    ("SK-BR-3", "breast", ("HER2_amp",)),
    ("MDA-MB-468", "breast", ("EGFR_mut",)),
    # colon
    ("HCT116", "colon", ("KRAS_mut",)),
    ("HT-29", "colon", ("BRAF_V600E",)),
    ("SW480", "colon", ("KRAS_mut",)),
    ("COLO205", "colon", ("BRAF_V600E",)),
    ("Caco-2", "colon", ()),
    # skin / melanoma
    ("A375", "skin", ("BRAF_V600E",)),
    ("SK-MEL-28", "skin", ("BRAF_V600E",)),
    ("MALME-3M", "skin", ("BRAF_V600E",)),
    ("G-361", "skin", ("BRAF_V600E",)),
    # cns
    ("U-87MG", "cns", ()),
    ("U-251", "cns", ()),
    ("SF-268", "cns", ()),
    ("SNB-19", "cns", ()),
    # ovary
    ("OVCAR-3", "ovary", ()),
    ("SK-OV-3", "ovary", ()),
    ("IGROV1", "ovary", ()),
    ("A2780", "ovary", ()),
    # kidney
    ("786-O", "kidney", ()),
    ("A498", "kidney", ()),
    ("CAKI-1", "kidney", ()),
    ("ACHN", "kidney", ()),
    # prostate
    ("PC-3", "prostate", ()),
    ("DU-145", "prostate", ()),
    ("LNCaP", "prostate", ()),
    ("22Rv1", "prostate", ()),
    # pancreas
    ("PANC-1", "pancreas", ("KRAS_mut",)),
    ("MIA-PaCa-2", "pancreas", ("KRAS_mut",)),
    ("BxPC-3", "pancreas", ()),
    ("AsPC-1", "pancreas", ("KRAS_mut",)),
    # liver
    ("HepG2", "liver", ()),
    ("Huh-7", "liver", ()),
    ("Hep3B", "liver", ()),
    ("SNU-449", "liver", ()),
    # stomach
    ("AGS", "stomach", ("KRAS_mut",)),
    ("NCI-N87", "stomach", ("HER2_amp",)),
    ("MKN-45", "stomach", ("MET_amp",)),
    ("SNU-1", "stomach", ()),
    # bone / sarcoma
    ("SAOS-2", "bone", ()),
    ("U-2-OS", "bone", ()),
    ("HOS", "bone", ()),
    ("SJSA-1", "bone", ()),
    # bladder
    ("T24", "bladder", ("KRAS_mut",)),
    ("5637", "bladder", ()),
    ("RT4", "bladder", ()),
    # cervix
    ("HeLa", "cervix", ()),
    ("SiHa", "cervix", ()),
    ("C-33A", "cervix", ()),
    # head & neck
    ("FaDu", "head_neck", ()),
    ("Cal-27", "head_neck", ()),
    ("Detroit-562", "head_neck", ()),
    # esophagus
    ("OE19", "esophagus", ("HER2_amp",)),
    ("KYSE-30", "esophagus", ()),
    # thyroid
    ("TPC-1", "thyroid", ()),
    ("8505C", "thyroid", ("BRAF_V600E",)),
    # endometrium
    ("Ishikawa", "endometrium", ()),
    ("HEC-1-A", "endometrium", ()),
    # soft tissue
    ("GIST-T1", "soft_tissue", ("KIT_mut",)),
    ("SW872", "soft_tissue", ()),
]

# How many synthetic lines to add per tissue to reach ~960 total.
# (curated is ~88; these sum to ~872 for a ~960 panel.)
_FILL_PER_TISSUE: dict[str, int] = {
    "blood": 120, "lung": 100, "breast": 65, "colon": 58, "skin": 47,
    "cns": 40, "ovary": 40, "kidney": 40, "prostate": 30, "pancreas": 40,
    "liver": 40, "stomach": 45, "bone": 30, "bladder": 30, "cervix": 20,
    "head_neck": 35, "esophagus": 25, "thyroid": 20, "endometrium": 25,
    "soft_tissue": 20,
}


def build_panel(synthetic_fill: bool = True) -> list[CellLine]:
    """Return the full cell-line panel.

    Curated real lines first, then (if ``synthetic_fill``) ``SYN-<TISSUE>-<n>``
    fill lines. Deterministic: no randomness in the panel itself.
    """
    panel = [
        CellLine(name=name, tissue=tissue, markers=frozenset(markers))
        for name, tissue, markers in _CURATED
    ]
    if synthetic_fill:
        for tissue in TISSUES:
            for i in range(1, _FILL_PER_TISSUE.get(tissue, 0) + 1):
                panel.append(
                    CellLine(
                        name=f"SYN-{tissue.upper()}-{i:03d}",
                        tissue=tissue,
                        synthetic=True,
                    )
                )
    return panel


def cohort(marker: str, panel: list[CellLine] | None = None) -> list[str]:
    """Names of cell lines carrying ``marker`` — a *pre-specified* cohort."""
    panel = panel or build_panel()
    return [cl.name for cl in panel if marker in cl.markers]


#: Markers that define pre-specified cohorts for hypothesis testing.
MARKERS: tuple[str, ...] = (
    "BCR_ABL", "EGFR_mut", "BRAF_V600E", "KRAS_mut", "HER2_amp",
    "MET_amp", "FLT3_ITD", "KIT_mut",
)


if __name__ == "__main__":  # pragma: no cover
    from collections import Counter

    p = build_panel()
    print(f"panel size: {len(p)}")
    print("by tissue:", dict(Counter(cl.tissue for cl in p)))
    for m in MARKERS:
        print(f"  cohort {m}: {cohort(m, p)}")
