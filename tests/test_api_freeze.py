"""The freeze check flags only breaks of stable names (scripts/api_freeze.py, plan AF5)."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


freeze = _load("api_freeze")
snapshots = _load("snapshots")


def _entry(signature, tier):
    return {"kind": "function", "signature": signature, "tier": tier}


def test_stable_removal_and_change_are_breaks():
    base = {"m.a": _entry("(x)", "stable"), "m.b": _entry("(x)", "stable")}
    head = {"m.b": _entry("(x, y)", "stable")}
    assert freeze.stable_breaks(base, head, snapshots.api_breaks) == ["m.a: removed", "m.b: (x) -> (x, y)"]


def test_additions_and_lower_tiers_pass():
    base = {"m.a": _entry("(x)", "stable"), "m.p": _entry("(x)", "provisional")}
    head = {"m.a": _entry("(x, y=1)", "stable"), "m.n": _entry("()", "stable")}
    assert freeze.stable_breaks(base, head, snapshots.api_breaks) == []


def test_demotion_is_a_break():
    base = {"m.a": _entry("(x)", "stable")}
    head = {"m.a": _entry("(x)", "provisional")}
    assert freeze.stable_breaks(base, head, snapshots.api_breaks) == ["m.a: tier stable -> provisional"]
