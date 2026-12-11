"""Step 4 tests: recover planted pharmacology, and pin the two statistical traps.

The analysis code is the product's main claim, so these tests check that it
recovers signals we deliberately planted in the synthetic data (``synthetic.py``)
and that the two trap functions behave as documented.
"""

from __future__ import annotations

import numpy as np
import pytest

from kaidd.analyze import (
    cross_panel_check,
    naive_outlier_count,
    prespecified_cohort_test,
    selectivity_gini,
    summarize_aicad,
    summarize_aikpro,
)
from kaidd.cell_lines import cohort
from kaidd.synthetic import generate_aicad, generate_aikpro


@pytest.fixture(scope="module")
def aikpro():
    return generate_aikpro()


@pytest.fixture(scope="module")
def aicad():
    return generate_aicad()


@pytest.fixture(scope="module")
def ks(aikpro):
    return summarize_aikpro(aikpro)


@pytest.fixture(scope="module")
def cs(aicad):
    return summarize_aicad(aicad)


# --- planted pharmacology (spec test #3) ------------------------------------

def test_imatinib_top_target_is_abl1(ks):
    assert ks["imatinib"].top_target == "ABL1"


def test_gefitinib_and_erlotinib_hit_a_single_family_egfr(ks):
    for drug in ("gefitinib", "erlotinib"):
        s = ks[drug]
        assert s.top_target == "EGFR"
        # The point is single-FAMILY selectivity: every hit (pKd>=7) falls in a
        # single Manning group (TK, the ERBB family's group), dominated by EGFR.
        assert list(s.hit_families) == ["TK"], f"{drug}: {s.hit_families}"
        assert s.n_hits >= 1


def test_dasatinib_is_promiscuous_with_many_hits(ks):
    assert ks["dasatinib"].n_hits >= 15


# --- TRAP 1: Gini on a log scale fails to separate selectivity --------------

def test_gini_on_log_scale_fails_but_linear_scale_separates(aikpro):
    """EDUCATIONAL (not just regression).

    pKd is already a log quantity. Computing a Gini coefficient directly on pKd
    (scale="log") compresses the differences so that a selective compound
    (erlotinib: one EGFR hit) is NOT ranked above a promiscuous one (dasatinib:
    20+ hits) — the ordering even inverts. Converting to a linear binding
    constant (scale="linear") restores a clean, correctly-ordered gap. This is
    why selectivity must never be judged by a log-scale inequality metric.
    """
    da = aikpro[aikpro.compound_id == "dasatinib"].pKd_pred.to_numpy()
    er = aikpro[aikpro.compound_id == "erlotinib"].pKd_pred.to_numpy()

    # LINEAR scale (correct): selective erlotinib > promiscuous dasatinib,
    # with a clear gap.
    lin_er = selectivity_gini(er, "linear")
    lin_da = selectivity_gini(da, "linear")
    assert lin_er > lin_da
    assert (lin_er - lin_da) >= 0.02

    # LOG scale (wrong): the ordering INVERTS. On pKd directly, the promiscuous
    # dasatinib scores as *more* unequal than the selective erlotinib, i.e. the
    # metric would call the promiscuous compound the more selective one. A
    # wrong sign is worse than a small gap: the conclusion is backwards.
    log_er = selectivity_gini(er, "log")
    log_da = selectivity_gini(da, "log")
    assert log_er < log_da, "log-scale Gini inverts the selectivity ordering"


def test_top_minus_6th_margin_is_the_practical_selectivity_metric(ks):
    # The simple top1 - top6 pKd margin separates selective from promiscuous
    # far more robustly than Gini (the spec's recommended practical metric).
    selective = ks["erlotinib"].margin_top6
    promiscuous = ks["dasatinib"].margin_top6
    assert selective > promiscuous
    assert selective >= 3.0 and promiscuous <= 1.5


# --- TRAP 2: pre-specified cohort vs data-dredged outliers ------------------

def test_prespecified_cohort_recovers_bcr_abl_signal(aicad):
    bcr = cohort("BCR_ABL")
    res = prespecified_cohort_test(aicad, bcr, "BCR_ABL", "imatinib")
    assert res.n_in == len(bcr) == 7
    assert res.delta_median > 0, "BCR-ABL cohort should be more sensitive"
    assert res.significant and res.p_value < 0.01


def test_cohort_test_negative_control(aicad):
    # gefitinib (an EGFR inhibitor) should NOT enrich the BCR-ABL cohort.
    bcr = cohort("BCR_ABL")
    res = prespecified_cohort_test(aicad, bcr, "BCR_ABL", "gefitinib")
    assert not res.significant, "no planted signal -> must not be significant"


def test_naive_outlier_count_is_uninformative():
    """EDUCATIONAL. Under pure noise (no signal), counting points beyond
    mean +/- 2 SD still returns ~tens of 'outliers' for n~960. The count is an
    artifact of sample size, not evidence — which is why analyze.py uses a
    pre-specified cohort test instead."""
    rng = np.random.default_rng(0)
    counts = [naive_outlier_count(rng.normal(0, 1, 960)) for _ in range(20)]
    # non-zero on average despite there being nothing to find
    assert np.mean(counts) > 10


# --- cross-panel validation -------------------------------------------------

def test_cross_panel_flags_sorafenib_not_imatinib(ks, cs):
    sora = cross_panel_check(ks["sorafenib"], cs["sorafenib"])
    assert any(f.kind == "non_cell_autonomous_top_target" for f in sora)
    # sorafenib's top kinase is KDR (VEGFR2); AiCAD's top tissue is kidney/liver
    assert cs["sorafenib"].tissue_median_top[0][0] in ("kidney", "liver")

    ima = cross_panel_check(ks["imatinib"], cs["imatinib"])
    assert ima == [], "imatinib's top target (ABL1) is cell-autonomous; no flag"
