"""Golden numbers and the public-API snapshot.

    python scripts/snapshots.py            # check: exit 1 and list what moved
    python scripts/snapshots.py --update   # rewrite tests/golden/*.json

The golden numbers cover every layout in the catalogue at three twists, plus a
lofted blade cut at five stations. Refactors must leave them unchanged; a PR that
changes geometry on purpose updates them and says why in the changelog.

The API snapshot lists every public name (the ``__all__`` of the top-level package
and of each public subpackage, see ``API_PACKAGES``) with its call signature.
Adding a name, or an optional parameter after the existing ones, is fine;
removing or changing one needs a deprecation first (see CHANGELOG.md).
Each entry also records the name's tier (stable, provisional or internal) from
``docs/u/U5_stability/tiers.toml``; moving a stable name to a lower tier counts
as a change.
"""

from __future__ import annotations

import argparse
import inspect
import json
import math
import re
import sys
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "tests" / "golden"
SECTIONS_FILE = GOLDEN / "sections.json"
BLADE_FILE = GOLDEN / "blade.json"
API_FILE = GOLDEN / "api.json"
TIERS_FILE = ROOT / "docs" / "u" / "U5_stability" / "tiers.toml"
TIERS = ("stable", "provisional", "internal")

TWISTS_DEG = (0.0, 15.0, 35.0)
GAUGES = {"skin_thickness": 0.004, "spar_cap_thickness": 0.012, "shear_web_thickness": 0.005}
PROPERTY_KEYS = ("area", "cx", "cy", "Ixx", "Iyy", "Ixy")
BLADE_CUTS = (0.0, 0.5, 2.0, 4.5, 6.0)

# Floating-point noise differs a little between platforms and library versions.
RTOL = 1e-9
ATOL = 1e-12


def _polyline_summary(points) -> dict:
    """Order-sensitive fingerprint of a polyline: size, ends, sums and length."""
    p = np.asarray(points, dtype=float)
    p = p.reshape(-1, 2) if p.ndim == 1 else p
    seg = np.linalg.norm(np.diff(p, axis=0), axis=1) if len(p) > 1 else np.zeros(0)
    return {
        "n": int(len(p)),
        "first": p[0].tolist() if len(p) else [],
        "last": p[-1].tolist() if len(p) else [],
        "sum": p.sum(axis=0).tolist(),
        "sum_sq": (p**2).sum(axis=0).tolist(),
        "length": float(seg.sum()),
    }


def section_case(key: str, twist_deg: float) -> dict:
    from implicit_geometry_kernel import Airfoil
    from implicit_geometry_kernel.section import SectionGeometry, SectionOptions, SectionSpec, resolve_system_type

    airfoil = Airfoil.naca4("2412").to_sdf(chord=1.0, spacing="uniform")
    result = SectionGeometry(
        SectionSpec.from_kwargs(
            resolve_system_type(key),
            airfoil,
            twist_rad=math.radians(twist_deg),
            **GAUGES,
        ),
        SectionOptions(outputs=("properties", "midlines", "cell_wall_loops")),
    ).execute().get_results()
    props = {
        label: {k: float(v[k]) for k in PROPERTY_KEYS}
        for label, v in sorted((result.properties_map or {}).items())
    }
    strips = [
        {"label": str(s.label), "kind": str(s.kind), **_polyline_summary(s.midline_twisted_pitch_axis_blade_frame)}
        for s in sorted(result.midline_strips or (), key=lambda s: (str(s.label), str(s.kind)))
    ]
    cells = [
        {"id": str(c.id), "area": float(c.area_m2), **_polyline_summary(c.polyline_twisted_pitch_axis_blade_frame)}
        for c in sorted(result.cell_wall_loops or (), key=lambda c: str(c.id))
    ]
    return {"properties": props, "strips": strips, "cells": cells}


def compute_sections() -> dict:
    from implicit_geometry_kernel import SYSTEM_TYPE_LAYOUT_KEYS

    out = {}
    for key in SYSTEM_TYPE_LAYOUT_KEYS:
        for twist in TWISTS_DEG:
            out[f"{key}@{twist:g}"] = section_case(key, twist)
    return out


def compute_blade() -> dict:
    """A tapered, twisted two-web blade cut at five stations."""
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    stations = [
        Station(0.0, 1.0, Airfoil.naca4("0024"), twist=12.0, pitch_axis=0.3),
        Station(3.0, 0.8, Airfoil.naca4("2418"), twist=5.0, pitch_axis=0.3),
        Station(6.0, 0.5, Airfoil.naca4("2412"), twist=-2.0, pitch_axis=0.3),
    ]
    blade = BladeGeometry(stations, "2D-F-LC-0R", skin_thickness=0.004, spar_cap_thickness=0.012,
                          shear_web_thickness=0.005, pitch_axis=0.3)
    out = {}
    for z in BLADE_CUTS:
        cut = blade.section_at(z)
        out[f"z={z:g}"] = {
            "oml": _polyline_summary(blade.oml_polyline(z)),
            "walls": [
                {"label": str(w.label), "kind": str(w.kind), "thickness": float(w.thickness), **_polyline_summary(w.points)}
                for w in sorted(cut.walls, key=lambda w: (str(w.label), str(w.kind)))
            ],
            "cells": [
                {"area": float(c.area), **_polyline_summary(c.points)}
                for c in sorted(cut.cells, key=lambda c: float(c.area))
            ],
        }
    return out


def _signature(obj) -> str:
    import enum
    import types

    if inspect.isclass(obj) and issubclass(obj, enum.Enum):
        return ""  # an enum's call signature differs between Python versions
    if isinstance(obj, types.GenericAlias):
        return ""  # so does a type alias's (``tuple[float, float]``)
    try:
        text = str(inspect.signature(obj))
    except (TypeError, ValueError):
        return ""
    # A default that is a function prints its address, which changes per run.
    return re.sub(r" at 0x[0-9a-fA-F]+>", ">", text)


API_PACKAGES = (
    "", "archive", "blade", "catalogue", "contract", "extract", "frames", "integration",
    "mesh", "plotting", "provenance", "sdf", "section", "structure", "tolerance",
)
"""Subpackages whose ``__all__`` is public (docs/u/U5_stability.md); ``""`` is the root."""


def _package_module(package: str) -> str:
    """``"root"`` (or ``""``) is the top-level package; anything else is a subpackage."""
    return "implicit_geometry_kernel" + ("" if package in ("", "root") else f".{package}")


def load_tiers(path: Path = TIERS_FILE) -> dict[str, str]:
    """The tier of each public name, keyed ``module.name`` like the API snapshot.

    A name listed twice for one package is a ``ValueError``.
    """
    import tomllib

    data = tomllib.loads(path.read_text())
    out: dict[str, str] = {}
    for tier in TIERS:
        for package, names in data.get(tier, {}).items():
            for name in names:  # a list (stable, provisional) or a table name -> replacement (internal)
                key = f"{_package_module(package)}.{name}"
                if key in out:
                    raise ValueError(f"{path.name}: {key} is listed as {out[key]} and as {tier}")
                out[key] = tier
    return out


def compute_api() -> dict:
    import importlib

    tiers = load_tiers()
    out = {}
    for sub in API_PACKAGES:
        module = importlib.import_module("implicit_geometry_kernel" + (f".{sub}" if sub else ""))
        names = getattr(module, "__all__", None) or [
            n for n in dir(module) if not n.startswith("_") and inspect.isclass(getattr(module, n))
        ]
        # names that left __all__ but still warn for one release (tier internal)
        names = [*names, *getattr(module, "__deprecated__", {})]
        for name in sorted(names):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", DeprecationWarning)
                obj = getattr(module, name)
            entry = {"kind": type(obj).__name__, "signature": _signature(obj) if callable(obj) else ""}
            if inspect.isclass(obj):
                entry["kind"] = "class"
                entry["members"] = {
                    m: _signature(v) for m, v in sorted(vars(obj).items())
                    if not m.startswith("_") and (callable(v) or isinstance(v, (property, classmethod, staticmethod)))
                }
            entry["tier"] = tiers.get(f"{module.__name__}.{name}", "")
            out[f"{module.__name__}.{name}"] = entry
    return out


def _split_top(text: str) -> list[str]:
    """Split ``text`` at commas that are not inside brackets or quotes."""
    parts, depth, quote, start = [], 0, "", 0
    for i, ch in enumerate(text):
        if quote:
            if ch == quote and text[i - 1] != "\\":
                quote = ""
        elif ch in "'\"":
            quote = ch
        elif ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        elif ch == "," and depth == 0:
            parts.append(text[start:i].strip())
            start = i + 1
    tail = text[start:].strip()
    if tail:
        parts.append(tail)
    return parts


def _params(signature: str) -> list[str] | None:
    """The parameter texts of a signature string ``(a, b=1) -> T``, or None if unparseable."""
    if not signature.startswith("("):
        return None
    depth = 0
    for i, ch in enumerate(signature):
        depth += ch == "("
        depth -= ch == ")"
        if depth == 0:
            return _split_top(signature[1:i])
    return None


def _param_name(text: str) -> str:
    for stop in (":", "="):
        text = text.split(stop, 1)[0]
    return text.strip()


def _param_parts(text: str) -> tuple[str, str | None, str | None]:
    """``name: 'annotation' = default`` as (name, annotation or None, default or None)."""
    head, default = text, None
    depth, quote = 0, ""
    for i, ch in enumerate(text):
        if quote:
            quote = "" if ch == quote else quote
        elif ch in "'\"":
            quote = ch
        elif ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        elif ch == "=" and depth == 0:
            head, default = text[:i].strip(), text[i + 1:].strip()
            break
    name, _, annotation = head.partition(":")
    return name.strip(), annotation.strip().strip("'\"") or None, default


def _union_members(annotation: str) -> set[str]:
    members, depth, start = set(), 0, 0
    for i, ch in enumerate(annotation):
        depth += ch in "([{"
        depth -= ch in ")]}"
        if ch == "|" and depth == 0:
            members.add(annotation[start:i].strip())
            start = i + 1
    members.add(annotation[start:].strip())
    return members


def _param_widens(old: str, new: str) -> bool:
    """True when parameter ``new`` accepts every call ``old`` accepted.

    The name and kind are the same; a default stays the same, or a required
    parameter gains one; the annotation stays, or its union gains members
    (``a: 'X'`` to ``a: 'X | Y' = None``).
    """
    (n0, t0, d0), (n1, t1, d1) = _param_parts(old), _param_parts(new)
    if n0 != n1 or n0.startswith("*") or (d0 is not None and d0 != d1):
        return False
    if t0 == t1:
        return True
    return t0 is not None and t1 is not None and _union_members(t0) <= _union_members(t1)


def _with_kinds(params: list[str]) -> list[tuple[str, str]]:
    """Each parameter text with its kind: positional-only, positional or keyword-only."""
    out, kind = [], "positional"
    if "/" in params:
        kind = "positional-only"
    for text in params:
        if text == "/":
            kind = "positional"
            continue
        if text == "*" or (text.startswith("*") and not text.startswith("**")):
            kind = "keyword-only"
            if text == "*":
                continue
        out.append((text, kind))
    return out


def signature_extends(old: str, new: str) -> bool:
    """True when ``new`` only adds optional parameters to ``old``.

    Every old parameter is kept in the same order and of the same kind
    (positional-only, positional or keyword-only), and each added one has a
    default or is ``*args`` or ``**kwargs``. An old parameter keeps its text,
    or widens it (:func:`_param_widens`): a required one may gain a default,
    with its name unchanged and its annotation kept or a union of more members.
    The return annotation may not change.
    """
    a, b = _params(old), _params(new)
    if a is None or b is None or old[old.rindex(")"):] != new[new.rindex(")"):]:
        return False
    it = iter(_with_kinds(b))
    for param, kind in _with_kinds(a):
        for candidate, new_kind in it:
            if new_kind == kind and (candidate == param or _param_widens(param, candidate)):
                break
            if not ("=" in candidate or candidate.startswith("*")):
                return False
        else:
            return False
    return all("=" in c or c.startswith("*") for c, _ in it)


def api_breaks(expected: dict, actual: dict) -> list[str]:
    """Removed or changed public names; added names and optional parameters are not breaks."""
    out = []
    for name, old in sorted(expected.items()):
        new = actual.get(name)
        if new is None:
            out.append(f"{name}: removed")
            continue
        if old.get("kind") != new.get("kind"):
            out.append(f"{name}: kind {old.get('kind')} -> {new.get('kind')}")
        if old.get("tier") == "stable" and new.get("tier") != "stable":
            out.append(f"{name}: tier stable -> {new.get('tier') or 'none'}")
        pairs = [("", old.get("signature", ""), new.get("signature", ""))]
        new_members = new.get("members", {})
        for m, sig in old.get("members", {}).items():
            if m not in new_members:
                out.append(f"{name}.{m}: removed")
            else:
                pairs.append((f".{m}", sig, new_members[m]))
        for suffix, a, b in pairs:
            if a != b and not signature_extends(a, b):
                out.append(f"{name}{suffix}: {a} -> {b}")
    return out


def diff(expected, actual, path="") -> list[str]:
    """Human-readable differences, with numbers compared to RTOL/ATOL."""
    if isinstance(expected, dict) and isinstance(actual, dict):
        out = [f"{path}/{k}: missing" for k in expected.keys() - actual.keys()]
        out += [f"{path}/{k}: new" for k in actual.keys() - expected.keys()]
        for k in expected.keys() & actual.keys():
            out += diff(expected[k], actual[k], f"{path}/{k}")
        return out
    if isinstance(expected, list) and isinstance(actual, list):
        if len(expected) != len(actual):
            return [f"{path}: length {len(expected)} -> {len(actual)}"]
        return [d for i, (e, a) in enumerate(zip(expected, actual)) for d in diff(e, a, f"{path}[{i}]")]
    if isinstance(expected, (int, float)) and isinstance(actual, (int, float)) and not isinstance(expected, bool):
        if math.isclose(expected, actual, rel_tol=RTOL, abs_tol=ATOL):
            return []
        return [f"{path}: {expected!r} -> {actual!r}"]
    return [] if expected == actual else [f"{path}: {expected!r} -> {actual!r}"]


def _write(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=1, sort_keys=True) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--update", action="store_true", help="rewrite the golden files")
    args = parser.parse_args()
    jobs = ((SECTIONS_FILE, compute_sections), (BLADE_FILE, compute_blade), (API_FILE, compute_api))
    if args.update:
        for path, fn in jobs:
            _write(path, fn())
            print(f"wrote {path.relative_to(ROOT)}")
        return 0
    failed = False
    for path, fn in jobs:
        if path == API_FILE:  # new names and optional parameters are allowed; removals and changes are not
            moved = api_breaks(json.loads(path.read_text()), fn())
        else:
            moved = diff(json.loads(path.read_text()), fn())
        print(f"{path.relative_to(ROOT)}: {'unchanged' if not moved else f'{len(moved)} differences'}")
        for line in moved[:40]:
            print("  " + line)
        failed |= bool(moved)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
