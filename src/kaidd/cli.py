"""Command-line interface for the KAIDD pipeline.

Subcommands mirror the pipeline stages:

    kaidd prepare   --input mols.csv --out data/
    kaidd submit    --input data/kaidd_input.csv --model aicad [--live]
    kaidd fetch     --reception <n> --model aicad --out data/ [--live]
    kaidd analyze   --aikpro a.csv --aicad c.csv --out data/
    kaidd interpret --digest data/digest.md [--provider offline|anthropic|gemini]
    kaidd demo      --out data/demo          # whole pipeline, offline, 6 drugs

Everything is mock/offline by default. ``--live`` hits the real KAIDD server and
is refused unless ``--i-have-approval`` is also given (and the human was asked).
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd

from . import analyze as A
from . import cell_lines as CL
from .client import KaiddClient, LiveTransport, MockTransport
from .digest import build_digest
from .interpret import HANDOFF_SENTINEL, assemble_report, get_adapter, interpret
from .prepare import prepare_molecules, read_input_csv, write_outputs
from .schema import get_model
from .synthetic import DEFAULT_DRUGS, DRUGS

log = logging.getLogger("kaidd")

DEFAULT_COHORTS = ["BCR_ABL", "EGFR_mut"]


def _setup_logging(verbose: bool) -> None:
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(levelname)s %(name)s: %(message)s",
    )


def _make_client(args, jobs_path: Path) -> KaiddClient:
    if getattr(args, "live", False):
        if not getattr(args, "i_have_approval", False):
            raise SystemExit(
                "Refusing --live without --i-have-approval. Hitting the real "
                "KAIDD server needs explicit human approval each time (it is a "
                "free public service and was returning HTTP 500 recently)."
            )
        log.warning("LIVE mode: contacting the real KAIDD server")
        return KaiddClient(transport=LiveTransport(), jobs_path=jobs_path,
                           confirm_live=True)
    return KaiddClient(transport=MockTransport("fixtures"), jobs_path=jobs_path)


# --- handlers ---------------------------------------------------------------

def cmd_prepare(args) -> int:
    inputs = read_input_csv(args.input)
    result = prepare_molecules(inputs)
    written = write_outputs(result, args.out)
    print(f"prepared {result.n_unique} unique molecule(s) from {result.n_input} input(s)")
    if result.duplicate_groups:
        print(f"  collapsed {len(result.duplicate_groups)} duplicate group(s) "
              f"(canonical SMILES)")
    if result.failures:
        print(f"  {len(result.failures)} parse failure(s) -> {written.get('failures')}")
        for f in result.failures:
            print(f"    - {f.input_id}: {f.reason}")
    for name, path in written.items():
        print(f"  {name}: {path}")
    return 0


def cmd_submit(args) -> int:
    mols = pd.read_csv(args.input, dtype=str)
    client = _make_client(args, Path(args.jobs))
    sub = client.submit(mols, get_model(args.model))
    print(f"reception_number: {sub.reception_number}")
    print(f"logged to {args.jobs} (mode={sub.mode}); results take 6-12h, "
          f"reception valid 7 days")
    return 0


def cmd_fetch(args) -> int:
    client = _make_client(args, Path(args.jobs))
    model = get_model(args.model)
    res = client.fetch(args.reception, model)
    print(f"status: {res.status}")
    if not res.is_completed:
        print("not ready yet; try again later (reception valid 7 days)")
        return 0
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"{model.key}_result.csv"
    res.data.to_csv(path, index=False)
    if res.report and res.report.unmapped_columns:
        print(f"  warning: unmapped raw columns ignored: {res.report.unmapped_columns}")
    print(f"wrote {len(res.data)} rows -> {path}")
    return 0


def _run_analysis(aikpro_df, aicad_df, cohorts, aigpro_df=None, aip450_df=None,
                  wplite_df=None):
    ks = A.summarize_aikpro(aikpro_df) if aikpro_df is not None else {}
    cs = A.summarize_aicad(aicad_df) if aicad_df is not None else {}
    gs = A.summarize_aigpro(aigpro_df) if aigpro_df is not None else {}
    ps = A.summarize_aip450(aip450_df) if aip450_df is not None else {}
    ws = A.summarize_wplite(wplite_df) if wplite_df is not None else {}
    cohort_tests: dict[str, list] = {}
    cross: dict[str, list] = {}
    compounds = sorted(set(ks) | set(cs) | set(gs) | set(ps) | set(ws))
    for cid in compounds:
        cts = []
        if aicad_df is not None:
            for marker in cohorts:
                members = CL.cohort(marker)
                if len(members) >= 3:
                    try:
                        cts.append(A.prespecified_cohort_test(
                            aicad_df, members, marker, cid))
                    except ValueError:
                        pass
        cohort_tests[cid] = cts
        cross[cid] = A.cross_panel_check(ks.get(cid), cs.get(cid))
    return ks, cs, cohort_tests, cross, gs, ps, ws


def cmd_analyze(args) -> int:
    aikpro_df = pd.read_csv(args.aikpro) if args.aikpro else None
    aicad_df = pd.read_csv(args.aicad) if args.aicad else None
    aigpro_df = pd.read_csv(args.aigpro) if args.aigpro else None
    aip450_df = pd.read_csv(args.aip450) if args.aip450 else None
    wplite_df = pd.read_csv(args.wplite) if args.wplite else None
    if all(d is None for d in (aikpro_df, aicad_df, aigpro_df, aip450_df, wplite_df)):
        raise SystemExit(
            "provide at least one of --aikpro/--aicad/--aigpro/--aip450/--wplite")
    ks, cs, cohort_tests, cross, gs, ps, ws = _run_analysis(
        aikpro_df, aicad_df, args.cohorts, aigpro_df, aip450_df, wplite_df)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    digest = build_digest(ks, cs, cohort_tests, cross, synthetic=args.synthetic,
                          aigpro=gs, aip450=ps, wplite=ws)
    (out / "digest.md").write_text(digest, encoding="utf-8")
    print(f"wrote digest -> {out / 'digest.md'}")
    print(digest)
    return 0


def cmd_interpret(args) -> int:
    digest = Path(args.digest).read_text(encoding="utf-8")
    adapter = get_adapter(args.provider, args.model)
    out_text = interpret(digest, adapter)

    if out_text.startswith(HANDOFF_SENTINEL):
        # session provider: the operating LLM is the interpreter. Write the
        # request; it supplies the interpretation, then `kaidd report` merges.
        request = out_text[len(HANDOFF_SENTINEL):].lstrip("\n")
        path = Path(args.out or "data/interpretation_request.md")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(request, encoding="utf-8")
        print(f"[session] interpretation request written -> {path}")
        print("Next: the operating LLM writes the interpretation to a file, then:")
        print(f"  kaidd report --digest {args.digest} --interpretation <file>")
        return 0

    if args.out:
        Path(args.out).write_text(out_text, encoding="utf-8")
        print(f"wrote interpretation -> {args.out}")
    print(out_text)
    return 0


def cmd_report(args) -> int:
    digest = Path(args.digest).read_text(encoding="utf-8")
    interpretation = Path(args.interpretation).read_text(encoding="utf-8")
    report = assemble_report(
        digest, interpretation,
        synthetic=args.synthetic, interpreter=args.interpreter, model=args.model or "",
    )
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(report, encoding="utf-8")
    print(f"wrote report -> {args.out}")
    return 0


def cmd_demo(args) -> int:
    """Run the whole pipeline offline on the 6 demo drugs."""
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    # 1. prepare
    inputs = [(name, DRUGS[name].smiles) for name in DEFAULT_DRUGS]
    prep = prepare_molecules(inputs)
    write_outputs(prep, out)
    print(f"[1] prepared {prep.n_unique} molecules")

    # 2/3. submit + fetch (mock) for both models
    client = KaiddClient(transport=MockTransport("fixtures"),
                         jobs_path=out / "jobs.jsonl")
    results = {}
    for model_key in ("aikpro", "aigpro", "aicad", "aip450", "wplite"):
        model = get_model(model_key)
        sub = client.submit(prep.molecules, model)
        res = client.fetch(sub.reception_number, model)
        res.data.to_csv(out / f"{model_key}_result.csv", index=False)
        results[model_key] = res.data
        print(f"[2/3] {model.display_name}: {sub.reception_number} -> "
              f"{len(res.data)} rows")

    # 4. analyze + 4b. digest
    ks, cs, cohort_tests, cross, gs, ps, ws = _run_analysis(
        results["aikpro"], results["aicad"], args.cohorts,
        results["aigpro"], results["aip450"], results["wplite"])
    digest = build_digest(ks, cs, cohort_tests, cross, synthetic=True,
                          aigpro=gs, aip450=ps, wplite=ws)
    (out / "digest.md").write_text(digest, encoding="utf-8")
    print(f"[4/4b] analyzed; digest -> {out / 'digest.md'}")

    # 5. interpret
    adapter = get_adapter(args.provider, args.model)
    interp = interpret(digest, adapter)
    (out / "interpretation.md").write_text(interp, encoding="utf-8")
    print(f"[5] interpreted (provider={adapter.provider}) -> "
          f"{out / 'interpretation.md'}")
    print("\n" + "=" * 70 + "\nDIGEST\n" + "=" * 70)
    print(digest)
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="kaidd", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-v", "--verbose", action="store_true")
    sub = p.add_subparsers(dest="command", required=True)

    sp = sub.add_parser("prepare", help="SMILES -> canonical, dedup, properties")
    sp.add_argument("--input", required=True)
    sp.add_argument("--out", default="data")
    sp.set_defaults(func=cmd_prepare)

    sp = sub.add_parser("submit", help="submit molecules to a model")
    sp.add_argument("--input", required=True)
    sp.add_argument("--model", required=True,
                    choices=["aicad", "aigpro", "aikpro", "aip450", "wplite"])
    sp.add_argument("--jobs", default="data/jobs.jsonl")
    sp.add_argument("--live", action="store_true")
    sp.add_argument("--i-have-approval", action="store_true", dest="i_have_approval")
    sp.set_defaults(func=cmd_submit)

    sp = sub.add_parser("fetch", help="fetch results for a reception number")
    sp.add_argument("--reception", required=True)
    sp.add_argument("--model", required=True,
                    choices=["aicad", "aigpro", "aikpro", "aip450", "wplite"])
    sp.add_argument("--out", default="data")
    sp.add_argument("--jobs", default="data/jobs.jsonl")
    sp.add_argument("--live", action="store_true")
    sp.add_argument("--i-have-approval", action="store_true", dest="i_have_approval")
    sp.set_defaults(func=cmd_fetch)

    sp = sub.add_parser("analyze", help="aggregate results into a digest")
    sp.add_argument("--aikpro")
    sp.add_argument("--aicad")
    sp.add_argument("--aigpro")
    sp.add_argument("--aip450")
    sp.add_argument("--wplite")
    sp.add_argument("--out", default="data")
    sp.add_argument("--cohorts", nargs="*", default=DEFAULT_COHORTS)
    sp.add_argument("--synthetic", action="store_true",
                    help="mark the digest as synthetic data")
    sp.set_defaults(func=cmd_analyze)

    sp = sub.add_parser("interpret", help="LLM interpretation of a digest")
    sp.add_argument("--digest", required=True)
    sp.add_argument("--provider", default="session",
                    choices=["session", "offline", "anthropic", "gemini"])
    sp.add_argument("--model", default=None)
    sp.add_argument("--out")
    sp.set_defaults(func=cmd_interpret)

    sp = sub.add_parser("report", help="assemble digest + interpretation into a report")
    sp.add_argument("--digest", required=True)
    sp.add_argument("--interpretation", required=True)
    sp.add_argument("--out", default="data/report.md")
    sp.add_argument("--synthetic", action="store_true")
    sp.add_argument("--interpreter", default="Claude Code session (no external API)")
    sp.add_argument("--model", default=None)
    sp.set_defaults(func=cmd_report)

    sp = sub.add_parser("demo", help="run the whole pipeline offline (6 drugs)")
    sp.add_argument("--out", default="data/demo")
    sp.add_argument("--provider", default="offline",
                    choices=["session", "offline", "anthropic", "gemini"])
    sp.add_argument("--model", default=None)
    sp.add_argument("--cohorts", nargs="*", default=DEFAULT_COHORTS)
    sp.set_defaults(func=cmd_demo)

    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    _setup_logging(args.verbose)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
