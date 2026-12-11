"""Step 5 tests: adapter abstraction, env-only keys, required safety prompt."""

from __future__ import annotations

import socket

import pytest

from kaidd.interpret import (
    HANDOFF_SENTINEL,
    SYSTEM_PROMPT,
    AnthropicAdapter,
    GeminiAdapter,
    SessionAdapter,
    assemble_report,
    get_adapter,
    interpret,
)


def test_system_prompt_contains_required_cautions():
    # Every caution the spec requires must be in the system prompt.
    required = [
        "PREDICTIONS, not experimental",   # predictions not measurements
        "NOT efficacy in a human",          # cell line != human efficacy
        "APPLICABILITY DOMAIN",             # panel composition drives results
        "Do NOT compute",                   # don't recompute numbers
        'answer "unknown"',                 # say unknown if unsupported
    ]
    for frag in required:
        assert frag in SYSTEM_PROMPT, frag
    # the four structured sections
    for sec in ("Selectivity verdict", "Cross-panel agreement", "Caveats",
                "What to check next"):
        assert sec in SYSTEM_PROMPT


def test_offline_adapter_needs_no_network(monkeypatch):
    def _no_net(*a, **k):
        raise AssertionError("offline adapter must not touch the network")

    monkeypatch.setattr(socket, "socket", _no_net)
    out = interpret("## demo\n- some finding", get_adapter("offline"))
    for sec in ("Selectivity verdict", "Cross-panel agreement", "Caveats",
                "What to check next"):
        assert f"### {sec}" in out


def test_unknown_provider_rejected():
    with pytest.raises(ValueError, match="unknown provider"):
        get_adapter("not-a-provider")


def test_session_adapter_hands_off_without_network(monkeypatch):
    # The keyless interactive path: no API call; returns a handoff request
    # (system prompt + digest) for the operating LLM to interpret.
    def _no_net(*a, **k):
        raise AssertionError("session adapter must not touch the network")

    monkeypatch.setattr(socket, "socket", _no_net)
    assert isinstance(get_adapter("session"), SessionAdapter)
    out = interpret("## demo\n- finding", get_adapter("session"))
    assert out.startswith(HANDOFF_SENTINEL)
    assert "System instructions" in out
    assert "## demo" in out  # the digest is embedded in the request


def test_assemble_report_records_provenance():
    report = assemble_report(
        "# digest\n- x", "### Selectivity verdict\nok",
        synthetic=True, interpreter="Claude Code session", model="",
    )
    assert "SYNTHETIC" in report
    assert "Claude Code session" in report
    # interpretation comes before the evidence/digest
    assert report.index("Interpretation") < report.index("Evidence")
    assert "# digest" in report


def test_anthropic_adapter_errors_clearly_without_key(monkeypatch):
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)
    with pytest.raises(RuntimeError, match="ANTHROPIC_API_KEY"):
        AnthropicAdapter().complete(SYSTEM_PROMPT, "digest")


def test_gemini_adapter_errors_clearly_without_key(monkeypatch):
    monkeypatch.delenv("GOOGLE_API_KEY", raising=False)
    monkeypatch.delenv("GEMINI_API_KEY", raising=False)
    with pytest.raises(RuntimeError, match="GOOGLE_API_KEY"):
        GeminiAdapter().complete(SYSTEM_PROMPT, "digest")
