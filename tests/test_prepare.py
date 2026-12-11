"""Step 1 tests: canonicalization, dedup, and failure reporting.

These encode the two silent-failure traps the spec calls out:
 - dedup on canonical SMILES (CCO == OCC), not the raw string;
 - unparseable molecules must surface, not vanish.
"""

from __future__ import annotations

from kaidd.prepare import canonicalize, prepare_molecules


def test_cco_and_occ_merge_into_one_molecule():
    # CCO and OCC are ethanol written two ways. String comparison would keep
    # both; canonical comparison must collapse them to a single molecule.
    result = prepare_molecules([("ethanol_a", "CCO"), ("ethanol_b", "OCC")])

    assert result.n_unique == 1, "CCO and OCC must collapse to one molecule"
    row = result.molecules.iloc[0]
    assert row["compound_id"] == "ethanol_a", "first id wins as the kept id"
    assert row["n_merged"] == 2
    assert set(row["merged_ids"].split(";")) == {"ethanol_a", "ethanol_b"}
    assert canonicalize("CCO") == canonicalize("OCC") == "CCO"
    assert "CCO" in result.duplicate_groups


def test_three_representations_of_benzene_collapse():
    # c1ccccc1 and C1=CC=CC=C1 are both benzene.
    result = prepare_molecules(
        [("b1", "c1ccccc1"), ("b2", "C1=CC=CC=C1"), ("other", "CCO")]
    )
    assert result.n_unique == 2
    benzene_rows = result.molecules[result.molecules["n_merged"] == 2]
    assert len(benzene_rows) == 1


def test_parse_failure_is_reported_not_silently_dropped():
    result = prepare_molecules(
        [("good", "CCO"), ("garbage", "this_is_not_smiles"), ("empty", "")]
    )
    assert result.n_unique == 1
    failed_ids = {f.input_id for f in result.failures}
    assert failed_ids == {"garbage", "empty"}
    # every input is accounted for: unique (with merges) + failures == input
    assert result.n_input == 3


def test_properties_and_flags_are_computed():
    # Aspirin: known MW ~180.16, should pass Lipinski and Veber.
    result = prepare_molecules([("aspirin", "CC(=O)OC1=CC=CC=C1C(=O)O")])
    row = result.molecules.iloc[0]
    assert 179.0 < row["mw"] < 181.0
    assert row["lipinski_violations"] == 0
    assert row["lipinski_pass"]
    assert row["veber_pass"]
    for col in ("logp", "tpsa", "hbd", "hba", "rotb"):
        assert col in result.molecules.columns


def test_lipinski_violation_flagged_for_large_lipophilic_molecule():
    # A long alkane chain: high LogP, should trip at least one Lipinski rule.
    big = "C" * 40
    result = prepare_molecules([("c40", big)])
    row = result.molecules.iloc[0]
    assert row["lipinski_violations"] >= 1
    assert not row["lipinski_pass"]
