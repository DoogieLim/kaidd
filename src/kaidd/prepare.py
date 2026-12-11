"""Step 1: molecule preparation.

Input SMILES -> RDKit parse -> **canonicalize, then dedupe on the canonical
string** -> compute physicochemical properties and drug-likeness flags.

The single most important rule here: deduplicate on the *canonical* SMILES, not
the input string. ``CCO`` and ``OCC`` are the same molecule; comparing raw
strings would keep both and be **silently wrong** (no error, just bad data).
Everything is funneled through ``Chem.MolToSmiles(Chem.MolFromSmiles(s))``.

Molecules RDKit cannot parse are **not discarded quietly** — they are collected
and reported in ``PrepareResult.failures``.

Outputs:
    molecules.csv    all unique molecules + properties + flags + merged ids
    kaidd_input.csv  just id + canonical_smiles (what the client submits)
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

logger = logging.getLogger(__name__)

# RDKit prints parse errors to stderr by default; we capture failures ourselves
# and report them, so silence RDKit's own noise.
RDLogger.DisableLog("rdApp.*")


@dataclass(frozen=True)
class MoleculeProperties:
    mw: float
    logp: float
    tpsa: float
    hbd: int
    hba: int
    rotb: int
    lipinski_violations: int
    veber_pass: bool

    @property
    def lipinski_pass(self) -> bool:
        return self.lipinski_violations == 0


@dataclass
class ParseFailure:
    input_id: str
    smiles: str
    reason: str


@dataclass
class PrepareResult:
    molecules: pd.DataFrame
    """One row per unique molecule. Columns: compound_id, canonical_smiles,
    input_smiles, merged_ids, n_merged, + properties + flags."""

    failures: list[ParseFailure] = field(default_factory=list)
    """Molecules RDKit could not parse. Never silently dropped."""

    duplicate_groups: dict[str, list[str]] = field(default_factory=dict)
    """canonical_smiles -> list of input ids that collapsed to it (len >= 2)."""

    @property
    def n_input(self) -> int:
        return (
            self.molecules["n_merged"].sum()
            + len(self.failures)
            if not self.molecules.empty
            else len(self.failures)
        )

    @property
    def n_unique(self) -> int:
        return len(self.molecules)


def compute_properties(mol: Chem.Mol) -> MoleculeProperties:
    """Compute the physicochemical descriptors and drug-likeness flags.

    Properties: MW, LogP, TPSA, HBD, HBA, RotB.
    Lipinski rule-of-five violations (MW<=500, LogP<=5, HBD<=5, HBA<=10) and
    Veber pass (RotB<=10 and TPSA<=140) are flagged so that later steps can
    screen out molecules that score well but do not look drug-like.
    """
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    rotb = Lipinski.NumRotatableBonds(mol)

    violations = sum(
        [mw > 500.0, logp > 5.0, hbd > 5, hba > 10]
    )
    veber_pass = rotb <= 10 and tpsa <= 140.0
    return MoleculeProperties(
        mw=round(mw, 3),
        logp=round(logp, 3),
        tpsa=round(tpsa, 3),
        hbd=int(hbd),
        hba=int(hba),
        rotb=int(rotb),
        lipinski_violations=int(violations),
        veber_pass=bool(veber_pass),
    )


def canonicalize(smiles: str) -> str | None:
    """Return the RDKit canonical SMILES, or ``None`` if unparseable."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return Chem.MolToSmiles(mol)


def prepare_molecules(inputs: list[tuple[str, str]]) -> PrepareResult:
    """Canonicalize, dedupe and annotate a list of ``(id, smiles)`` pairs.

    Deduplication is on the canonical SMILES. When several input ids map to the
    same molecule, the first id (by input order) is kept as ``compound_id`` and
    the others are recorded in ``merged_ids`` and ``duplicate_groups``.
    """
    rows: list[dict] = []
    failures: list[ParseFailure] = []
    # canonical -> row index in `rows`
    seen: dict[str, int] = {}

    for input_id, smiles in inputs:
        raw = (smiles or "").strip()
        if not raw:
            failures.append(ParseFailure(input_id, smiles, "empty SMILES"))
            continue
        mol = Chem.MolFromSmiles(raw)
        if mol is None:
            failures.append(ParseFailure(input_id, smiles, "RDKit could not parse"))
            continue
        canonical = Chem.MolToSmiles(mol)

        if canonical in seen:
            idx = seen[canonical]
            rows[idx]["merged_ids"].append(input_id)
            continue

        props = compute_properties(mol)
        seen[canonical] = len(rows)
        rows.append(
            {
                "compound_id": input_id,
                "canonical_smiles": canonical,
                "input_smiles": raw,
                "merged_ids": [input_id],
                "mw": props.mw,
                "logp": props.logp,
                "tpsa": props.tpsa,
                "hbd": props.hbd,
                "hba": props.hba,
                "rotb": props.rotb,
                "lipinski_violations": props.lipinski_violations,
                "lipinski_pass": props.lipinski_pass,
                "veber_pass": props.veber_pass,
            }
        )

    duplicate_groups: dict[str, list[str]] = {}
    for row in rows:
        ids = row["merged_ids"]
        row["n_merged"] = len(ids)
        if len(ids) > 1:
            duplicate_groups[row["canonical_smiles"]] = list(ids)
        # store as a ;-joined string so it survives a CSV round-trip
        row["merged_ids"] = ";".join(ids)

    columns = [
        "compound_id",
        "canonical_smiles",
        "input_smiles",
        "merged_ids",
        "n_merged",
        "mw",
        "logp",
        "tpsa",
        "hbd",
        "hba",
        "rotb",
        "lipinski_violations",
        "lipinski_pass",
        "veber_pass",
    ]
    molecules = pd.DataFrame(rows, columns=columns)

    if failures:
        logger.warning(
            "prepare: %d molecule(s) failed to parse and were set aside: %s",
            len(failures),
            ", ".join(f"{f.input_id}" for f in failures),
        )
    if duplicate_groups:
        logger.info(
            "prepare: %d duplicate group(s) collapsed on canonical SMILES",
            len(duplicate_groups),
        )

    return PrepareResult(
        molecules=molecules,
        failures=failures,
        duplicate_groups=duplicate_groups,
    )


def read_input_csv(path: str | Path) -> list[tuple[str, str]]:
    """Read an ``id,smiles`` CSV into a list of pairs.

    Column names are matched case-insensitively; ``id``/``compound_id`` and
    ``smiles``/``smile`` are accepted.
    """
    df = pd.read_csv(path, dtype=str).fillna("")
    lower = {str(c).strip().lower(): c for c in df.columns}
    id_col = next((lower[c] for c in ("id", "compound_id", "mol_id", "name") if c in lower), None)
    smi_col = next((lower[c] for c in ("smiles", "smile", "canonical_smiles") if c in lower), None)
    if id_col is None or smi_col is None:
        raise ValueError(
            f"input CSV must have id and smiles columns; got {list(df.columns)}"
        )
    return [(str(r[id_col]).strip(), str(r[smi_col]).strip()) for _, r in df.iterrows()]


def write_outputs(result: PrepareResult, out_dir: str | Path) -> dict[str, Path]:
    """Write ``molecules.csv`` and ``kaidd_input.csv`` into ``out_dir``.

    If there were parse failures, also write ``failures.csv`` so they are
    visible as a file, not just a log line.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    written: dict[str, Path] = {}

    mol_path = out / "molecules.csv"
    result.molecules.to_csv(mol_path, index=False)
    written["molecules"] = mol_path

    input_path = out / "kaidd_input.csv"
    result.molecules[["compound_id", "canonical_smiles"]].to_csv(input_path, index=False)
    written["kaidd_input"] = input_path

    if result.failures:
        fail_path = out / "failures.csv"
        pd.DataFrame(
            [
                {"input_id": f.input_id, "smiles": f.smiles, "reason": f.reason}
                for f in result.failures
            ]
        ).to_csv(fail_path, index=False)
        written["failures"] = fail_path

    return written
