"""Step 5: LLM interpretation of the digest.

The LLM reads ONLY the compact digest from ``digest.py`` — never raw rows — and
is told, in the system prompt, not to compute new numbers. Backends are
abstracted behind a small adapter so Anthropic and Google Gemini are
interchangeable. Two more adapters need no API key: ``session`` (the LLM
operating this tool is the interpreter, via a handoff request) and ``offline``
(a stub). So the pipeline runs interactively, unattended, or fully offline.

API keys are read ONLY from the environment. Nothing is hard-coded, and keys
are never logged.
"""

from __future__ import annotations

import logging
import os
from datetime import datetime, timezone
from typing import Protocol

logger = logging.getLogger(__name__)

#: Marker that prefixes a SessionAdapter handoff payload, so the CLI (and the
#: operating LLM) can tell a handoff request from a finished interpretation.
HANDOFF_SENTINEL = "<<INTERPRETATION_HANDOFF>>"

SYSTEM_PROMPT = """\
You are a cautious computational-chemistry assistant interpreting predictions \
from the KAIDD MiLearn models (AiKPro: predicted kinase binding pKd; AiCAD: \
predicted cancer cell-line sensitivity pGI50).

Hard rules:
1. The inputs are MODEL PREDICTIONS, not experimental measurements. Never state \
them as established fact.
2. pGI50 is sensitivity in a cell line, NOT efficacy in a human patient.
3. Results are bounded by the APPLICABILITY DOMAIN: which kinases/cell lines \
are in the panel determines what can be concluded. A target or tissue not in \
the panel cannot be assessed.
4. Do NOT compute or re-derive any numbers. Interpret ONLY the summary values \
you are given. If a quantity is not in the summary, say you do not know it.
5. If the evidence for a claim is not in the summary, answer "unknown" rather \
than guessing.

Respond in markdown with exactly these four sections:
### Selectivity verdict
### Cross-panel agreement
### Caveats
### What to check next
Be concise. Cite the specific summary values you rely on.\
"""


class LLMAdapter(Protocol):
    provider: str
    model: str

    def complete(self, system: str, user: str) -> str: ...


def build_interpretation_request(digest_md: str, system: str = SYSTEM_PROMPT) -> str:
    """The full prompt handed to the LLM operating this session.

    Used when no external API is called: the session's own LLM plays the
    interpreter. This bundles the exact system instructions and the digest so
    the interpretation is produced under the same rules an API backend would
    receive.
    """
    return (
        "# Interpretation request — the operating LLM is the interpreter "
        "(no external API, no key)\n\n"
        "Follow the system instructions below exactly and reply ONLY with the "
        "four required markdown sections. Do not compute new numbers; interpret "
        "only the digest's values.\n\n"
        "## System instructions\n\n"
        f"{system}\n\n"
        "## Digest to interpret\n\n"
        f"{digest_md}"
    )


class SessionAdapter:
    """Interactive adapter: the LLM running this session IS the interpreter.

    Calls NO external API and needs NO key. It does not fabricate text on its
    own — ``complete`` returns a handoff request (system prompt + digest,
    prefixed with ``HANDOFF_SENTINEL``). The operating LLM reads that request,
    writes the interpretation, and ``assemble_report`` merges it with the
    digest. This is the keyless path for interactive use.
    """

    provider = "session"

    def __init__(self, model: str = "claude-code-session"):
        self.model = model

    def complete(self, system: str, user: str) -> str:
        return HANDOFF_SENTINEL + "\n" + build_interpretation_request(user, system)


class OfflineAdapter:
    """No-network adapter: returns a deterministic, clearly-labelled template.

    Lets the pipeline run end-to-end without an API key. It does NOT interpret;
    it states that no LLM was called and echoes the digest for the human.
    """

    provider = "offline"

    def __init__(self, model: str = "none"):
        self.model = model

    def complete(self, system: str, user: str) -> str:
        return (
            "### Selectivity verdict\n"
            "_No LLM was called (offline adapter)._ Use the digest below and the "
            "metrics in it (top1−6th margin, linear-Gini, hit families) to judge "
            "selectivity yourself, or re-run with `--provider anthropic|gemini`.\n\n"
            "### Cross-panel agreement\n"
            "See any 🚩 cross-panel flags in the digest.\n\n"
            "### Caveats\n"
            "Values are model predictions, not measurements; pGI50 is cell-line, "
            "not human, efficacy; conclusions are bounded by the panel's "
            "applicability domain.\n\n"
            "### What to check next\n"
            "Provide an API key and re-run with a real provider for an "
            "interpretation.\n\n"
            "---\n"
            "#### Digest passed to the model\n\n" + user
        )


class AnthropicAdapter:
    """Anthropic Claude backend. Requires the ``anthropic`` package and
    ``ANTHROPIC_API_KEY`` in the environment."""

    provider = "anthropic"

    def __init__(self, model: str | None = None):
        self.model = model or os.environ.get(
            "KAIDD_LLM_MODEL", "claude-3-5-sonnet-latest"
        )

    def complete(self, system: str, user: str) -> str:
        key = os.environ.get("ANTHROPIC_API_KEY")
        if not key:
            raise RuntimeError(
                "ANTHROPIC_API_KEY is not set in the environment. "
                "Add it to your shell or .env (never commit it)."
            )
        try:
            import anthropic
        except ImportError as exc:  # pragma: no cover
            raise RuntimeError(
                "the 'anthropic' package is not installed; "
                "install with: pip install 'kaidd-pipeline[anthropic]'"
            ) from exc
        client = anthropic.Anthropic(api_key=key)
        resp = client.messages.create(
            model=self.model,
            max_tokens=1500,
            system=system,
            messages=[{"role": "user", "content": user}],
        )
        return "".join(
            block.text for block in resp.content if getattr(block, "type", None) == "text"
        )


class GeminiAdapter:
    """Google Gemini backend. Requires the ``google-genai`` package and
    ``GOOGLE_API_KEY`` (or ``GEMINI_API_KEY``) in the environment."""

    provider = "gemini"

    def __init__(self, model: str | None = None):
        self.model = model or os.environ.get("KAIDD_LLM_MODEL", "gemini-1.5-pro")

    def complete(self, system: str, user: str) -> str:
        key = os.environ.get("GOOGLE_API_KEY") or os.environ.get("GEMINI_API_KEY")
        if not key:
            raise RuntimeError(
                "GOOGLE_API_KEY (or GEMINI_API_KEY) is not set in the environment. "
                "Add it to your shell or .env (never commit it)."
            )
        try:
            from google import genai
            from google.genai import types
        except ImportError as exc:  # pragma: no cover
            raise RuntimeError(
                "the 'google-genai' package is not installed; "
                "install with: pip install 'kaidd-pipeline[gemini]'"
            ) from exc
        client = genai.Client(api_key=key)
        resp = client.models.generate_content(
            model=self.model,
            contents=user,
            config=types.GenerateContentConfig(system_instruction=system),
        )
        return resp.text or ""


_ADAPTERS = {
    "session": SessionAdapter,
    "offline": OfflineAdapter,
    "anthropic": AnthropicAdapter,
    "gemini": GeminiAdapter,
}


def get_adapter(provider: str = "session", model: str | None = None) -> LLMAdapter:
    p = provider.strip().lower()
    if p not in _ADAPTERS:
        raise ValueError(f"unknown provider {provider!r}; choose from {sorted(_ADAPTERS)}")
    if p in ("offline", "session"):
        return _ADAPTERS[p](model) if model else _ADAPTERS[p]()
    return _ADAPTERS[p](model)


def assemble_report(
    digest_md: str,
    interpretation_md: str,
    *,
    synthetic: bool,
    interpreter: str,
    model: str = "",
) -> str:
    """Merge a digest and its interpretation into one final report document.

    The header records provenance: whether the data is synthetic, who/what
    produced the interpretation, and when. The interpretation comes first (the
    answer), the digest second (the evidence it rests on).
    """
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    lines = [
        "# KAIDD MiLearn — analysis report",
        "",
        f"- Generated: {ts}",
        f"- Interpreter: {interpreter}" + (f" ({model})" if model else ""),
        f"- Data: {'SYNTHETIC (not real KAIDD predictions)' if synthetic else 'KAIDD predictions'}",
        "- Numbers computed deterministically in code; interpretation is a reading of those numbers only.",
        "",
        "---",
        "",
        "## Interpretation",
        "",
        interpretation_md.strip(),
        "",
        "---",
        "",
        "## Evidence — computed digest",
        "",
        digest_md.strip(),
        "",
    ]
    return "\n".join(lines)


def interpret(digest_md: str, adapter: LLMAdapter | None = None) -> str:
    """Interpret a digest with the given adapter (offline by default)."""
    adapter = adapter or OfflineAdapter()
    logger.info("interpreting digest with provider=%s model=%s",
                adapter.provider, adapter.model)
    return adapter.complete(SYSTEM_PROMPT, digest_md)
