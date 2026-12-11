#!/usr/bin/env python3
"""Generate the fixture files used for offline development and as output samples.

Writes into ``fixtures/``:
  results/aikpro_raw.csv   synthetic AiKPro long result, RAW column names
  results/aicad_raw.csv    synthetic AiCAD  long result, RAW column names
  responses/*.json         sample KAIDD server responses (submit / result)
  molecules_demo.csv       example id,smiles input for the demo compounds

Every result row carries a ``data_source`` column equal to
``SYNTHETIC_NOT_KAIDD`` and each file is prefixed with a ``# SYNTHETIC`` comment
line, so this data can never be mistaken for real KAIDD output.

The runtime mock transport (``client.MockTransport``) generates the same data
deterministically from ``kaidd.synthetic`` — these files are the human-readable
samples and the example input, produced by the same code path.

Run:  python fixtures/make_synthetic.py
"""

from __future__ import annotations

import json
from pathlib import Path

from kaidd.synthetic import (
    DRUGS,
    SYNTHETIC_MARKER,
    generate_aicad,
    generate_aikpro,
)

HERE = Path(__file__).resolve().parent
COMMENT = f"# {SYNTHETIC_MARKER}: synthetic demo data, NOT real KAIDD output\n"


def _write_csv_with_marker(df, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        fh.write(COMMENT)
        df.to_csv(fh, index=False)
    print(f"wrote {path.relative_to(HERE.parent)}  ({len(df)} rows)")


def main() -> None:
    # Results with RAW-ish column names, to exercise the schema mapper when read.
    aikpro = generate_aikpro().rename(
        columns={"pKd_pred": "pKd", "target": "kinase", "compound_id": "compound"}
    )
    aicad = generate_aicad().rename(
        columns={"pGI50_pred": "pGI50", "cell_line": "cellLine",
                 "compound_id": "compound"}
    )
    _write_csv_with_marker(aikpro, HERE / "results" / "aikpro_raw.csv")
    _write_csv_with_marker(aicad, HERE / "results" / "aicad_raw.csv")

    # Example input file for the demo compounds.
    demo = HERE / "molecules_demo.csv"
    with demo.open("w", encoding="utf-8") as fh:
        fh.write("id,smiles\n")
        for name, prof in DRUGS.items():
            fh.write(f"{name},{prof.smiles}\n")
    print(f"wrote {demo.relative_to(HERE.parent)}  ({len(DRUGS)} molecules)")

    # Sample server responses (shape confirmed by reverse-engineering).
    resp_dir = HERE / "responses"
    resp_dir.mkdir(parents=True, exist_ok=True)
    (resp_dir / "submit_response.json").write_text(
        json.dumps({"receptionNumber": "KAIDD-SAMPLE-0001"}, indent=2) + "\n"
    )
    (resp_dir / "result_response_completed.json").write_text(
        json.dumps(
            {"status": "Completed",
             "archive": "https://www.kaidd.re.kr/.../download/KAIDD-SAMPLE-0001.csv"},
            indent=2,
        ) + "\n"
    )
    (resp_dir / "result_response_pending.json").write_text(
        json.dumps({"status": "ing", "archive": None}, indent=2) + "\n"
    )
    (resp_dir / "result_response_failed.json").write_text(
        json.dumps({"status": "Failed", "archive": None}, indent=2) + "\n"
    )
    print(f"wrote {resp_dir.relative_to(HERE.parent)}/*.json  (4 samples)")


if __name__ == "__main__":
    main()
