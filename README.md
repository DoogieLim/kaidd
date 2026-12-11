# KAIDD MiLearn pipeline

A pipeline to submit molecules to the [KAIDD](https://www.kaidd.re.kr) MiLearn
models, collect their predictions, analyze them deterministically, and interpret
the result with an LLM.

The MiLearn platform hosts four models (tabs confirmed live on 2026-12-11):

| tab | code | what it predicts |
|-----|------|------------------|
| **aicad** | `A` | sensitivity (pGI50) across ~960 cancer cell lines |
| **aigpro** | `B` | GPCR–ligand antagonist activity (target panel) |
| **aikpro** | `C` | kinase–ligand inhibition / binding (pKd) across ~200 kinases |
| **aip450** | `D` | CYP450 inhibition probability (ADME / drug–drug interactions) |

A fifth model from a **separate** KAIDD platform is also wired in:

| model | platform | what it predicts |
|-------|----------|------------------|
| **wplite** | `wpLite` (not MiLearn) | a panel of ADMET / physicochemical endpoints for one molecule (MW, logP, TPSA, solubility, permeability, BBB, hERG, Ames, DILI, …) |

All five are wired in `schema.py`. The MiLearn four share one submit form
(`data.ajax` + `paramKey1`); WPLite is a different platform and a different
*shape* of result — a heterogeneous **property panel** (`compound_id, property,
value`), so it has no `paramKey1`, `value_is_log=False`, and is summarised
per-endpoint (Lipinski Ro5, toxicity/absorption flags), never aggregated. The
headline analyses (selectivity, cohort tests, cross-panel check) target AiCAD +
AiKPro; AiGPro reuses the target-panel selectivity machinery, AiP450 is
summarised by which CYP isoforms clear an inhibition-probability threshold, and
WPLite by which generic ADMET heuristics each endpoint trips (see `admet.py`).

This is a **learning project**. Its goal is not "I used an AI drug-discovery
platform" but "I designed a pipeline and tested its limits." So the code is
written to make **what can go wrong, and why, visible** — the failure modes are
encoded as named functions and tests, not hidden.

## Design principle: numbers by code, interpretation by LLM

Every aggregation, sort, statistic, and dedup is done in deterministic Python.
The LLM receives only a compact digest (markdown), never the raw rows.

Raw results are ~200 rows/compound (AiKPro) and ~960 rows/compound (AiCAD) —
thousands of rows. If the LLM did the arithmetic, **a wrong sum would go
unnoticed.** Observed compression on the 6-drug, 5-model demo: 7,422 rows /
~241 KB → a ~7.2 KB, 64-line markdown digest (≈3.0% of the raw size).

## Live backend status

> 📄 KAIDD 11개 플랫폼 전체의 가동 현황·접수번호·입력 형식·재현 방법은
> [`docs/kaidd-platform-investigation.md`](docs/kaidd-platform-investigation.md)에
> 정리돼 있다 (다른 세션이 이어갈 수 있는 커밋된 조사 기록).

**2026-12-08 (plain HTTP):** `POST .../miLearn/data.ajax` → HTTP 500, body `{}`;
a bare-fetch of the platform path → 404. Looked down.

**2026-12-11 (JS-rendered browser, read-only):** the MiLearn platform UI is in
fact **up**. Rendering the SPA shows a working form at
`.../platform/miLearn/index.do` with the four model tabs and a submit → *JobID*
(reception number) → *result lookup* flow. The earlier 404 was an artefact of
fetching without JavaScript. From the page's own source, the submission contract
was **confirmed** (no molecule was ever submitted — this was all read-only):

- model select calls `fn_view_page('A'|'B'|'C'|'D', …)` → sets hidden `#paramKey1`
- submit: `POST data.ajax` with `FormData` → `{ "receptionNumber": … }`
  (200 ok · 400 → `res.msg` · 500 → server error)
- fields: `paramKey1`=model code, `paramKeyList1`=ID (per row), `paramKeyList2`=
  Smiles (per row), `paramKey50`=reception number
- fetch: `POST result.ajax` with `paramKey50` → `{ "status", "archive" }`,
  `status ∈ { "Completed", "ing", "Failed" }`
- reception number valid **7 days**; results take **6–12 h**

**2026-12-11 (one human-approved live submission):** a single molecule was
submitted to `aicad` (`POST data.ajax`, the exact confirmed FormData, including
the empty `uniqueKey`/`menuPath` hidden fields) → **HTTP 500, body `{}`** — the
same server-side exception as 2026-12-08. So although the UI renders, the
**inference backend is still down**: no reception number is issued and no job
can be processed. Two attempts, 6 s apart; stopped there (a 500 is a server
fault, not something to hammer).

> **UI up ≠ backend working.** The form rendering did not mean the backend
> processes a job — and the live test above confirms it does not. The pipeline
> stays mock-first until the server recovers.

**2026-12-11 (WPLite — a genuinely live backend):** a read-only survey of KAIDD's
other platforms found that `WPLite/admet` — a different platform from MiLearn —
is **fully working**. A single human-approved browser submission (aspirin,
`CC(=O)Oc1ccccc1C(=O)O`) was accepted, processed, and **completed with real
ADMET values** (e.g. MW 180.159, BBB 0.811, oral bioavailability 0.873). So
`wplite` is wired into the pipeline as the ADMET model. Two caveats keep it
mock-first for now, both recorded honestly in the code:

- the exact submit form fields were **not** captured (the browser drove the
  site's own form JS, not a headless POST), so `LiveTransport.submit` **refuses**
  a live WPLite submission with a clear `NotImplementedError` rather than
  guessing the contract; and
- the endpoint catalog in `admet.py` and its flag thresholds are a
  representative **synthetic** panel of standard medicinal-chemistry endpoints
  with generic (Lipinski etc.) heuristics — explicitly **not** KAIDD's confirmed
  endpoint list or thresholds.

(Backend liveness across all KAIDD platforms as of 2026-12-11: `WPLite/admet`
and `MotifDr/mgk-site` completed with real output; `AD3/docking`'s backend ran
a real workflow but failed on an invalid test input; `MiLearn` (all four) and
`ReBADD/DGen` returned HTTP 500 at submission.)

**This pipeline is mock-first.** Everything runs on offline fixtures by default.
The live transport exists but is **guarded**: it refuses to run without explicit
approval, enforces a ≥ 5 s rate limit and ≤ 2 retries, and aborts on consecutive
failures. Do not develop against the live server, and never hammer it — it is a
free public service.

## Install

```bash
pip install -e .            # core (rdkit, pandas, numpy, scipy, requests)
pip install -e '.[anthropic]'   # optional: step 5 via Anthropic
pip install -e '.[gemini]'      # optional: step 5 via Google Gemini
pip install -e '.[dev]'         # pytest
```

(or use `uv pip install -e .`). Python ≥ 3.11.

## Quickstart — the whole pipeline, offline

```bash
python -m kaidd.cli demo --out data/demo
```

This runs all stages on the 6 demo drugs with no network and no API key:
prepare → mock submit/fetch (both models) → analyze → digest → interpret
(offline adapter). Outputs land in `data/demo/` (`molecules.csv`,
`*_result.csv`, `jobs.jsonl`, `digest.md`, `interpretation.md`).

To get a real LLM interpretation, set a key (see `.env.example`) and:

```bash
python -m kaidd.cli demo --out data/demo --provider anthropic
```

## Stage by stage

```bash
# 1. prepare: SMILES -> canonical, dedup, properties, drug-likeness flags
python -m kaidd.cli prepare --input fixtures/molecules_demo.csv --out data

# 2. submit (mock by default) -> writes a reception number to jobs.jsonl
python -m kaidd.cli submit --input data/kaidd_input.csv --model aicad

# 3. fetch later (results take 6-12h; reception valid 7 days)
python -m kaidd.cli fetch --reception <NUMBER> --model aicad --out data

# 4+4b. analyze -> digest.md
python -m kaidd.cli analyze --aikpro data/aikpro_result.csv \
    --aicad data/aicad_result.csv --out data --synthetic

# 5. interpret
python -m kaidd.cli interpret --digest data/digest.md --provider offline
```

### Step 5 without an API key: the session LLM is the interpreter

The interpretation step does not require an external API. With
`--provider session`, the LLM operating this tool (e.g. a Claude Code session)
*is* the interpreter — no key, no network. The flow is a handoff:

```bash
# 1. emit the interpretation request (system prompt + digest)
python -m kaidd.cli interpret --provider session --digest data/demo/digest.md \
    --out data/demo/interpretation_request.md
# 2. the operating LLM reads that request and writes its interpretation to a file
# 3. assemble the final report (interpretation + evidence digest)
python -m kaidd.cli report --digest data/demo/digest.md \
    --interpretation data/demo/interpretation.md \
    --out data/demo/report.md --synthetic
```

`interpret.py` keeps four adapters — `session` (keyless, interactive),
`offline` (keyless stub), `anthropic` and `gemini` (external API, key from env)
— so the same pipeline runs interactively, unattended, or fully offline.

Submit and fetch are **separate** on purpose: results take 6–12 h and reception
numbers expire after 7 days, so every submission is logged to `jobs.jsonl`
immediately (timestamp, model, compound ids, reception number).

### Going live (needs approval)

```bash
python -m kaidd.cli submit --input data/kaidd_input.csv --model aicad \
    --live --i-have-approval
```

`--live` without `--i-have-approval` is refused. Ask a human first — every time.

## What the analysis computes, and the traps it avoids

**AiKPro (per compound):** top target & pKd, hit count (pKd ≥ 7) and fraction,
top-N targets, `top1 − median` and `top1 − 6th` margins, and the **kinase
families** (Manning groups) the hits fall in.

**AiCAD (per compound):** median pGI50, IQR, `max − median` margin, top-N cell
lines, and per-tissue median (top & bottom).

Two statistical traps are coded as explicit, named functions (`analyze.py`):

1. **Inequality metrics on a log scale.** pKd/pGI50 are already logarithmic. A
   Gini coefficient on pKd barely separates a promiscuous from a selective
   compound and can even invert the ordering (observed: dasatinib 0.09 vs
   erlotinib 0.04 — the *promiscuous* one scores higher). Converted to a linear
   binding constant (Ka = 10^pKd) it separates correctly (0.96 vs 0.99). So
   `selectivity_gini(..., scale="linear")` is the default; the log path exists
   only to demonstrate the failure. In practice the simple `top1 − 6th` pKd
   margin is the most robust selectivity metric (observed ~0.4 vs ~4.3).

2. **Counting points beyond mean ± 2 SD.** With ~960 cell lines, ~22 fall
   outside 2 SD by chance alone — the count is an artifact of sample size, not
   evidence. Instead, `prespecified_cohort_test` compares a cohort defined
   *before* looking at the data (a mutation marker in `cell_lines.py`) against
   the rest with a Mann-Whitney U test. (`naive_outlier_count` is kept, labelled
   as an anti-pattern, only to contrast.)

**Cross-panel check.** `cross_panel_check` flags when the top kinase cannot
mechanistically drive the top cell-line sensitivity — e.g. sorafenib's top
target KDR/VEGFR2 is an angiogenesis receptor that cannot act in a monoculture
dish. It is deliberately narrow: numbers alone cannot tell a model error from a
mechanism that in-vitro assays simply cannot capture, and the flag says so.

## Result schema — long format, always

```
AiKPro : compound_id, target,    pKd_pred
AiCAD  : compound_id, cell_line, tissue, pGI50_pred
```

Wide format would make AiKPro ~200 columns and break the moment a target is
added. The parser maps raw KAIDD columns through an explicit table
(`schema.py`); a raw column not in the table is **warned about, not silently
dropped**, and a missing required column raises.

## Tests

```bash
pytest
```

The tests are the project's proof. They check, among others:

- `CCO` and `OCC` collapse to one molecule (canonical dedup), and parse failures
  are reported, not dropped;
- the planted pharmacology is recovered (imatinib → ABL1; gefitinib/erlotinib →
  EGFR single family; dasatinib → ≥ 15 hits);
- a log-scale Gini **fails** to rank selectivity (educational, with reasons);
- a pre-specified cohort test recovers the BCR-ABL signal (with a negative
  control), while the naive outlier count is shown to be uninformative;
- the long-format schema survives a new target (rows, not columns);
- `--mock` touches the network **never** (sockets are blocked in the test).

## Synthetic data

`fixtures/make_synthetic.py` generates the demo data with **known, planted**
pharmacology, so the analysis can be tested against ground truth. Every row
carries `data_source = SYNTHETIC_NOT_KAIDD` and every file a `# SYNTHETIC`
header — so it can never be mistaken for real output.

```bash
python fixtures/make_synthetic.py
```

## Limits (read this)

- **Synthetic, not real.** All demo numbers are generated. They demonstrate the
  pipeline; they say nothing about any real molecule.
- **All four `paramKey1` codes are now confirmed** from the live form
  (A/B/C/D — see `schema.py`), so every MiLearn model is submittable. But the
  **result column names** for aigpro/aip450 are still provisional (no real
  result file has been downloaded), so their `column_map` and value columns may
  need adjusting once a real job completes.
- **WPLite is live, but wired mock-first on purpose.** Its backend is confirmed
  working (a real ADMET job completed on 2026-12-11), but its submit form fields
  were not captured, so a live submission is refused rather than guessed; and
  its endpoint catalog (`admet.py`) is a synthetic, generically-flagged panel,
  not KAIDD's confirmed endpoints/thresholds. Both need an approved browser
  probe (submit form) / a real result file (endpoints) to confirm.
- **The MiLearn backend is down (verified).** The platform UI is up
  (2026-12-11), but a human-approved live submission that day returned HTTP 500 —
  the inference endpoint still throws a server-side exception, so the MiLearn
  models cannot be validated end-to-end against the real service until it
  recovers. (WPLite, on a different platform, is the live one — see above.)
- **Predictions, not measurements.** pKd is predicted binding; pGI50 is
  predicted cell-line sensitivity — not human efficacy.
- **Applicability domain.** Conclusions are bounded by which kinases/cell lines
  are in the panel. A target or tissue not in the panel cannot be assessed.
- **The kinase-family table is teaching-scale** (~236 kinases, Manning 2002
  groups), not an authoritative kinome. Unmapped targets are flagged, not
  guessed.

## Layout

```
src/kaidd/
  prepare.py     1.  SMILES -> canonical, dedup, properties
  client.py      2/3 submit / fetch (mock | live), jobs.jsonl
  schema.py          long-format schemas + raw-column mapping
  families.py        kinase -> Manning group table
  cell_lines.py      ~960 cell-line panel + mutation-marker cohorts
  admet.py           WPLite ADMET endpoint catalog + generic flag thresholds
  synthetic.py       planted-signal synthetic generator
  analyze.py     4.  aggregation, selectivity, cohort tests, cross-panel
  digest.py      4b. compress to markdown for the LLM
  interpret.py   5.  LLM adapters (offline | anthropic | gemini)
  cli.py             command-line interface
tests/               the proof
fixtures/            synthetic data, server-response samples, demo input
```
