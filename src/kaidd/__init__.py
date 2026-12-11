"""KAIDD MiLearn pipeline.

Design principle: **numbers by code, interpretation by LLM.**
Every aggregation, sort, statistic and dedup is deterministic Python. The LLM
receives only a compressed, human-readable digest — never the raw per-row data.
"""

__version__ = "0.1.0"
