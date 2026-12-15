"""Check that stable-tier docstrings carry Parameters and Returns sections.

    python scripts/check_docstrings.py            # exit 1 on a problem not in the baseline
    python scripts/check_docstrings.py --update   # rewrite the baseline (only to shrink it)

The scope is read at run time from ``docs/u/U5_stability/tiers.toml``, section
``[stable]``: every function there, every public method a stable class defines
itself, and the constructor of a stable class that writes its own ``__init__``
(a dataclass documents its fields in the class docstring instead, and is not
checked here). Constants are skipped.

A problem is one of

* ``Parameters missing a, b``: a parameter of the signature (not ``self``,
  ``cls`` or a leading-underscore name) is not listed in the NumPy-style
  ``Parameters`` section. ``*args`` and ``**kwargs`` count under their bare
  name or with their stars.
* ``no Returns section``: a function or method whose return annotation is not
  ``None`` has neither ``Returns`` nor ``Yields``.

``docs/docstring-baseline.txt`` lists the problems that existed when the check
started (API review G5, 15 Dec 2026). ``tests/test_docstring_sections.py`` fails
when a problem is not in the baseline (a new stable name, or a signature change,
without its sections) and when a baseline line no longer happens (so the
baseline only shrinks: delete the line, or run ``--update``).
"""

from __future__ import annotations

import argparse
import importlib
import inspect
import re
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TIERS = ROOT / "docs" / "u" / "U5_stability" / "tiers.toml"
BASELINE = ROOT / "docs" / "docstring-baseline.txt"
PACKAGE = "implicit_geometry_kernel"
_SECTION = re.compile(r"^\s*([A-Z][A-Za-z ]+)\n\s*-{3,}\s*$", re.M)


def sections(doc: str | None) -> dict[str, str]:
    """Split a NumPy-style docstring into its titled sections."""
    parts = _SECTION.split(inspect.cleandoc(doc or ""))
    return {parts[i].strip(): parts[i + 1] for i in range(1, len(parts) - 1, 2)}


def documented_names(body: str) -> set[str]:
    """Names listed in a Parameters section (lines that start at column 0)."""
    names: set[str] = set()
    for line in body.splitlines():
        if line and not line[0].isspace():
            for name in line.split(":")[0].split(","):
                names.add(name.strip().lstrip("*"))
    return names


def _parameters(fn: object) -> list[str]:
    try:
        sig = inspect.signature(fn)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return []
    return [p.name for p in sig.parameters.values() if p.name not in ("self", "cls") and not p.name.startswith("_")]


def _returns_value(fn: object) -> bool:
    try:
        annotation = inspect.signature(fn).return_annotation  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return False
    return annotation not in (inspect.Signature.empty, None, "None")


def _check(label: str, fn: object, doc: str | None, needs_returns: bool) -> list[str]:
    found = []
    titled = sections(doc)
    wanted = _parameters(fn)
    if wanted:
        listed = documented_names(titled.get("Parameters", ""))
        missing = [name for name in wanted if name not in listed]
        if missing:
            found.append(f"{label}: Parameters missing {', '.join(missing)}")
    if needs_returns and _returns_value(fn) and not ({"Returns", "Yields"} & titled.keys()):
        found.append(f"{label}: no Returns section")
    return found


def stable_scope() -> dict[str, list[str]]:
    """The ``[stable]`` table of the tiers file: package key -> names."""
    return tomllib.loads(TIERS.read_text(encoding="utf-8")).get("stable", {})


def problems() -> list[str]:
    """Every docstring problem of the stable tier, one line each, sorted."""
    seen: set[tuple[str, str]] = set()
    found: list[str] = []
    for package, names in stable_scope().items():
        module = importlib.import_module(PACKAGE if package == "root" else f"{PACKAGE}.{package}")
        for name in names:
            obj = getattr(module, name)
            key = (str(getattr(obj, "__module__", "")), str(getattr(obj, "__qualname__", name)))
            if key in seen or not (inspect.isclass(obj) or inspect.isfunction(obj)):
                continue
            seen.add(key)
            label = ".".join(key)
            if inspect.isfunction(obj):
                found += _check(label, obj, obj.__doc__, True)
                continue
            init = obj.__dict__.get("__init__")
            protocol = getattr(obj, "_is_protocol", False)
            if init is not None and "__dataclass_fields__" not in obj.__dict__ and not protocol:
                found += _check(label, init, obj.__doc__, False)
            for method_name, method in vars(obj).items():
                if not method_name.startswith("_") and inspect.isfunction(method):
                    found += _check(f"{label}.{method_name}", method, method.__doc__, True)
    return sorted(found)


def read_baseline() -> list[str]:
    """Lines of the baseline file, without blanks or comments."""
    if not BASELINE.exists():
        return []
    lines = BASELINE.read_text(encoding="utf-8").splitlines()
    return [line for line in lines if line and not line.startswith("#")]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--update", action="store_true", help="rewrite the baseline")
    args = parser.parse_args(argv)
    found = problems()
    if args.update:
        header = (
            "# Stable-tier docstring problems that predate scripts/check_docstrings.py.\n"
            "# This list only shrinks: fix a docstring, then delete its line.\n"
        )
        BASELINE.write_text(header + "\n".join(found) + "\n", encoding="utf-8")
        print(f"{len(found)} lines written to {BASELINE.relative_to(ROOT)}")
        return 0
    baseline = set(read_baseline())
    new = [line for line in found if line not in baseline]
    stale = sorted(baseline - set(found))
    for line in new:
        print(f"new: {line}")
    for line in stale:
        print(f"fixed, delete from the baseline: {line}")
    print(f"{len(found)} problems, {len(new)} new, {len(stale)} stale baseline lines", file=sys.stderr)
    return 1 if new or stale else 0


if __name__ == "__main__":
    raise SystemExit(main())
