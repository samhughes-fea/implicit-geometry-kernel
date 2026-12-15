"""Every public name has one tier, and the API snapshot records it (docs/u/U5_stability.md, "Tiers")."""

import importlib
import importlib.util
import inspect
import json
import tomllib
import warnings
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("snapshots", ROOT / "scripts" / "snapshots.py")
snapshots = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(snapshots)


def _public() -> dict[str, object]:
    out = {}
    for sub in snapshots.API_PACKAGES:
        module = importlib.import_module(snapshots._package_module(sub))
        for name in module.__all__:
            out[f"{module.__name__}.{name}"] = getattr(module, name)
        for name in getattr(module, "__deprecated__", {}):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", DeprecationWarning)
                out[f"{module.__name__}.{name}"] = getattr(module, name)
    return out


def _deprecated() -> list[tuple[str, str]]:
    out = []
    for sub in snapshots.API_PACKAGES:
        module = importlib.import_module(snapshots._package_module(sub))
        out += [(module.__name__, name) for name in getattr(module, "__deprecated__", {})]
    return out


def test_every_public_name_has_exactly_one_tier():
    tiers = snapshots.load_tiers()  # raises on a name listed twice
    public = _public()
    untiered = sorted(set(public) - set(tiers))
    assert not untiered, f"add these to {snapshots.TIERS_FILE.name}: {untiered}"


def test_tier_file_names_only_public_names():
    stale = sorted(set(snapshots.load_tiers()) - set(_public()))
    assert not stale, f"not in any public __all__, remove from {snapshots.TIERS_FILE.name}: {stale}"


def test_tier_file_packages_are_public_packages():
    data = tomllib.loads(snapshots.TIERS_FILE.read_text())
    known = {sub or "root" for sub in snapshots.API_PACKAGES}
    assert set(data) <= set(snapshots.TIERS)
    for tier in snapshots.TIERS:
        assert set(data.get(tier, {})) <= known, tier


def test_internal_entries_say_what_to_use_instead():
    data = tomllib.loads(snapshots.TIERS_FILE.read_text())
    for package, table in data.get("internal", {}).items():
        assert isinstance(table, dict), f"[internal.{package}] maps each name to what callers use instead"
        assert all(isinstance(v, str) and v.strip() for v in table.values()), package


def test_snapshot_records_each_tier():
    recorded = {k: v.get("tier") for k, v in json.loads(snapshots.API_FILE.read_text()).items()}
    tiers = snapshots.load_tiers()
    moved = sorted(k for k in recorded if recorded[k] != tiers.get(k))
    assert not moved, f"tiers changed; run python scripts/snapshots.py --update: {moved[:20]}"


def test_stable_callables_have_a_docstring():
    tiers = snapshots.load_tiers()
    bare = sorted(
        key for key, obj in _public().items()
        if tiers.get(key) == "stable" and (inspect.isclass(obj) or inspect.isfunction(obj)) and not (obj.__doc__ or "").strip()
    )
    assert not bare, f"stable names need a docstring: {bare}"


def test_demoting_a_stable_name_is_a_break():
    old = {"m.f": {"kind": "function", "signature": "(x)", "tier": "stable"}}
    new = {"m.f": {"kind": "function", "signature": "(x)", "tier": "provisional"}}
    assert snapshots.api_breaks(old, new) == ["m.f: tier stable -> provisional"]
    assert snapshots.api_breaks(new, old) == []


@pytest.mark.parametrize(("module_name", "name"), _deprecated())
def test_deprecated_export_is_internal_and_warns(module_name, name):
    module = importlib.import_module(module_name)
    assert name not in module.__all__
    assert snapshots.load_tiers()[f"{module_name}.{name}"] == "internal"
    with pytest.deprecated_call(match=f"{name} is deprecated"):
        getattr(module, name)
