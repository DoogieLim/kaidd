"""Step 5 tests: adapter abstraction, env-only keys, required safety prompt."""

from __future__ import annotations

import socket

import pytest

from kaidd.interpret import (
    SYSTEM_PROMPT,
    AnthropicAdapter,
    GeminiAdapter,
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


def test_anthropic_adapter_errors_clearly_without_key(monkeypatch):
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)
    with pytest.raises(RuntimeError, match="ANTHROPIC_API_KEY"):
        AnthropicAdapter().complete(SYSTEM_PROMPT, "digest")


def test_gemini_adapter_errors_clearly_without_key(monkeypatch):
    monkeypatch.delenv("GOOGLE_API_KEY", raising=False)
    monkeypatch.delenv("GEMINI_API_KEY", raising=False)
    with pytest.raises(RuntimeError, match="GOOGLE_API_KEY"):
        GeminiAdapter().complete(SYSTEM_PROMPT, "digest")
