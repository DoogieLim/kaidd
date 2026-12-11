"""Steps 2 & 3: submit molecules to KAIDD and fetch results.

Two hard operational facts shape this module (see README):

1. The KAIDD backend was returning HTTP 500 when this was written. So the
   DEFAULT transport is ``mock`` (offline fixtures). The ``live`` transport
   exists but is guarded: it will not run without an explicit ``confirm_live``
   acknowledgement, and the CLI asks the human every time before using it.

2. Results take 6-12 h and reception numbers expire after 7 days. So submit and
   fetch are SEPARATE operations, not one synchronous call. Every submission is
   written to ``jobs.jsonl`` immediately, so a reception number is never lost.

The live transport enforces a >= 5 s rate limit and at most 2 retries, and
aborts on consecutive failures — this is a free public service and must not be
hammered.
"""

from __future__ import annotations

import json
import logging
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Protocol

import pandas as pd

from .schema import ModelSpec, NormalizeReport, normalize_result

logger = logging.getLogger(__name__)

BASE_URL = "https://www.kaidd.re.kr/home/kor/M040428742/platform/miLearn/"
LIVE_MIN_INTERVAL_S = 5.0
LIVE_MAX_RETRIES = 2


@dataclass
class SubmitResult:
    reception_number: str
    model: str
    compound_ids: list[str]
    submitted_at: str
    mode: str


@dataclass
class FetchResult:
    reception_number: str
    status: str  # "Completed" | "ing" | "Failed"
    data: pd.DataFrame | None
    report: NormalizeReport | None
    archive: str | None = None

    @property
    def is_completed(self) -> bool:
        return self.status.lower() == "completed"


# ---------------------------------------------------------------------------
# transport abstraction
# ---------------------------------------------------------------------------

class Transport(Protocol):
    mode: str

    def submit(self, model: ModelSpec, molecules: pd.DataFrame) -> str: ...
    def result(self, reception_number: str) -> dict: ...
    def download(self, archive: str) -> pd.DataFrame: ...


class MockTransport:
    """Offline transport backed by fixtures. Never touches the network.

    For the known demo compounds it reads pre-baked fixture CSVs (with raw-ish
    column names, to exercise the schema mapper). For any other compound ids it
    generates deterministic synthetic results on the fly — still fully offline.
    """

    mode = "mock"

    def __init__(self, fixtures_dir: str | Path):
        self.fixtures_dir = Path(fixtures_dir)
        # reception_number -> (model, compound_ids)
        self._pending: dict[str, tuple[ModelSpec, list[str]]] = {}

    def submit(self, model: ModelSpec, molecules: pd.DataFrame) -> str:
        ids = [str(x) for x in molecules["compound_id"].tolist()]
        import hashlib

        h = hashlib.sha256(
            (model.key + "|" + "|".join(sorted(ids))).encode()
        ).hexdigest()[:8]
        reception = f"KAIDD-MOCK-{model.display_name.upper()}-{h}"
        self._pending[reception] = (model, ids)
        return reception

    def result(self, reception_number: str) -> dict:
        # Mock jobs are always immediately "Completed".
        return {
            "status": "Completed",
            "archive": f"mock://{reception_number}",
        }

    def download(self, archive: str) -> pd.DataFrame:
        reception = archive.replace("mock://", "")
        if reception not in self._pending:
            raise KeyError(
                f"mock transport has no pending job {reception!r}; "
                f"submit through the same client instance first"
            )
        model, ids = self._pending[reception]
        # Generate synthetic raw results for exactly these compounds, using
        # raw-ish column names so normalize_result's mapping is exercised.
        from . import synthetic

        known = set(synthetic.DEFAULT_DRUGS)
        demo_ids = [i for i in ids if i in known]
        use_ids = demo_ids or ids  # fall back to whatever was submitted
        names = use_ids if demo_ids else None

        if model.key == "aikpro":
            df = synthetic.generate_aikpro(drug_names=names)
            entity, raw_names = "target", {"pKd_pred": "pKd", "target": "kinase",
                                           "compound_id": "compound"}
        elif model.key == "aigpro":
            df = synthetic.generate_aigpro(drug_names=names)
            entity, raw_names = "target", {"pKi_pred": "pKi", "target": "receptor",
                                           "compound_id": "compound"}
        elif model.key == "aip450":
            df = synthetic.generate_aip450(drug_names=names)
            entity, raw_names = "isoform", {"inhibition_prob": "inhibition",
                                            "isoform": "cyp",
                                            "compound_id": "compound"}
        elif model.key == "wplite":
            df = synthetic.generate_wplite(drug_names=names)
            entity, raw_names = "property", {"value": "prediction",
                                             "property": "endpoint",
                                             "compound_id": "compound"}
        else:  # aicad
            df = synthetic.generate_aicad(drug_names=names)
            entity, raw_names = "cell_line", {"pGI50_pred": "pGI50",
                                              "cell_line": "cellLine",
                                              "compound_id": "compound"}

        if not demo_ids:
            df = df.assign(compound_id=_broadcast_ids(df, ids, entity))
        return df.rename(columns=raw_names)


def _broadcast_ids(df: pd.DataFrame, ids: list[str], entity_col: str) -> list[str]:
    """Relabel a one-compound synthetic frame across requested ids, cyclically."""
    n_entities = df[entity_col].nunique()
    out: list[str] = []
    for i in range(len(df)):
        out.append(ids[(i // n_entities) % len(ids)])
    return out


class LiveTransport:
    """Real HTTP transport to the KAIDD server. GUARDED — see KaiddClient."""

    mode = "live"

    def __init__(self, base_url: str = BASE_URL, timeout: float = 30.0):
        self.base_url = base_url.rstrip("/") + "/"
        self.timeout = timeout
        self._last_call = 0.0

    def _throttle(self) -> None:
        elapsed = time.monotonic() - self._last_call
        if elapsed < LIVE_MIN_INTERVAL_S:
            time.sleep(LIVE_MIN_INTERVAL_S - elapsed)
        self._last_call = time.monotonic()

    def _post(self, endpoint: str, *, data=None, files=None) -> "requests.Response":  # noqa: F821
        import requests

        last_exc: Exception | None = None
        for attempt in range(1, LIVE_MAX_RETRIES + 1):
            self._throttle()
            try:
                resp = requests.post(
                    self.base_url + endpoint, data=data, files=files,
                    timeout=self.timeout,
                )
                if resp.status_code >= 500:
                    raise RuntimeError(
                        f"{endpoint}: HTTP {resp.status_code} (server error); "
                        f"body: {resp.text[:200]!r}"
                    )
                resp.raise_for_status()
                return resp
            except Exception as exc:  # noqa: BLE001
                last_exc = exc
                logger.warning("live %s attempt %d/%d failed: %s",
                               endpoint, attempt, LIVE_MAX_RETRIES, exc)
        raise RuntimeError(
            f"live {endpoint} failed after {LIVE_MAX_RETRIES} attempts; "
            f"aborting to avoid hammering the service. Last error: {last_exc}"
        )

    def submit(self, model: ModelSpec, molecules: pd.DataFrame) -> str:
        if model.platform != "milearn":
            raise NotImplementedError(
                f"{model.display_name}: live submit is only wired for the MiLearn "
                f"platform. {model.display_name} runs on platform "
                f"{model.platform!r}, whose raw submit form (data.ajax field "
                f"names) was NOT captured — the 2026-12-11 check drove the site's "
                f"own form JS in a browser, not a headless POST. Use mock mode, or "
                f"capture the form contract with an approved browser probe first. "
                f"(Its backend IS live: an aspirin submission completed with real "
                f"ADMET values.)"
            )
        if model.param_key1 is None:
            raise ValueError(
                f"{model.display_name}: paramKey1 code is unknown; cannot submit "
                f"live. It must be discovered with human approval (see README)."
            )
        # multipart form: repeated paramKeyList1 (ids) and paramKeyList2 (smiles)
        files = [("paramKey1", (None, model.param_key1))]
        for _, row in molecules.iterrows():
            files.append(("paramKeyList1", (None, str(row["compound_id"]))))
            files.append(("paramKeyList2", (None, str(row["canonical_smiles"]))))
        files.append(("paramKey50", (None, "")))
        resp = self._post("data.ajax", files=files)
        payload = resp.json()
        reception = payload.get("receptionNumber")
        if not reception:
            raise RuntimeError(f"submit: no receptionNumber in response: {payload!r}")
        return str(reception)

    def result(self, reception_number: str) -> dict:
        resp = self._post("result.ajax", data={"paramKey50": reception_number})
        return resp.json()

    def download(self, archive: str) -> pd.DataFrame:
        import io

        import requests

        self._throttle()
        resp = requests.get(archive, timeout=self.timeout)
        resp.raise_for_status()
        return pd.read_csv(io.BytesIO(resp.content))


# ---------------------------------------------------------------------------
# client
# ---------------------------------------------------------------------------

class KaiddClient:
    """Submit/fetch wrapper with job logging. Mock by default.

    Live mode requires ``transport=LiveTransport()`` AND ``confirm_live=True``;
    the CLI additionally asks the human before every live submission.
    """

    def __init__(
        self,
        transport: Transport | None = None,
        jobs_path: str | Path = "data/jobs.jsonl",
        confirm_live: bool = False,
        fixtures_dir: str | Path = "fixtures",
    ):
        self.transport = transport or MockTransport(fixtures_dir)
        self.jobs_path = Path(jobs_path)
        if self.transport.mode == "live" and not confirm_live:
            raise PermissionError(
                "refusing to use the live KAIDD transport without confirm_live=True. "
                "The live server is a free public service and was returning HTTP 500 "
                "when this was written. Pass confirm_live=True only after a human "
                "has approved hitting the real server."
            )

    def _log_job(self, rec: SubmitResult) -> None:
        self.jobs_path.parent.mkdir(parents=True, exist_ok=True)
        with self.jobs_path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps({
                "submitted_at": rec.submitted_at,
                "mode": rec.mode,
                "model": rec.model,
                "reception_number": rec.reception_number,
                "n": len(rec.compound_ids),
                "compound_ids": rec.compound_ids,
            }, ensure_ascii=False) + "\n")

    def submit(self, molecules: pd.DataFrame, model: ModelSpec) -> SubmitResult:
        """Submit molecules; write the reception number to jobs.jsonl at once."""
        reception = self.transport.submit(model, molecules)
        rec = SubmitResult(
            reception_number=reception,
            model=model.key,
            compound_ids=[str(x) for x in molecules["compound_id"].tolist()],
            submitted_at=datetime.now(timezone.utc).isoformat(),
            mode=self.transport.mode,
        )
        self._log_job(rec)
        logger.info("submitted %d molecule(s) to %s -> %s (%s)",
                    len(rec.compound_ids), model.display_name, reception, rec.mode)
        return rec

    def fetch(self, reception_number: str, model: ModelSpec) -> FetchResult:
        """Poll status; if Completed, download the archive and normalize it."""
        payload = self.transport.result(reception_number)
        status = str(payload.get("status", "")).strip() or "Unknown"
        archive = payload.get("archive")
        if status.lower() != "completed":
            return FetchResult(reception_number, status, None, None, archive)
        if not archive:
            raise RuntimeError(
                f"{reception_number}: status Completed but no archive URL in "
                f"response: {payload!r}"
            )
        raw = self.transport.download(archive)
        df, report = normalize_result(raw, model)
        return FetchResult(reception_number, status, df, report, archive)
