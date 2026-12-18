"""Numbered examples and teaching scripts import the public API (issue #422).

An example teaches whatever it imports, so a numbered example
(``examples/<package>/NN_*/*.py``) or a teaching script
(``examples/section/teaching/NN_*.py``) imports from the kernel only:

* a name in the ``__all__`` of the root package or of a package with a tier in
  ``docs/u/U5_stability/tiers.toml``, imported from that package (not from a
  module inside it), and not in that package's ``internal`` tier;
* anything from ``plotting`` and ``profiling``, the figure and timing toolkits
  (U5 says ``plotting.blade`` is the examples' figure toolkit).

A check example of the R manual sometimes has to call the implementation it
verifies. Such an import says so on its ``from`` line, with ``# internal:`` and what
it checks, for example ``# internal: R9.4 check of the station grading``. Their
number may only fall (``INTERNAL_CEILING``). Demos (``examples/demos/``) are a
gallery and are not checked.
"""

from __future__ import annotations

import ast
import importlib
import re
import tomllib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
PKG = "implicit_geometry_kernel"
TOOLKITS = ("plotting", "profiling")
MARK = re.compile(r"#\s*internal:\s*\S")

# Names imported under an ``# internal:`` mark, all scripts together. Only falls; the two
# above 86 are the archive and provenance modules of decision 0047, not yet in tiers.toml.
INTERNAL_CEILING = 88


def _scripts() -> list[Path]:
    numbered = EXAMPLES.glob("*/[0-9][0-9]_*/*.py")
    teaching = (EXAMPLES / "section" / "teaching").glob("[0-9][0-9]_*.py")
    return sorted(p for p in (*numbered, *teaching) if "demos" not in p.parts)


def _public() -> dict[str, set[str]]:
    tiers = tomllib.loads((ROOT / "docs/u/U5_stability/tiers.toml").read_text(encoding="utf-8"))
    out: dict[str, set[str]] = {}
    for tier in ("stable", "provisional"):
        for pkg, names in tiers[tier].items():
            module = PKG if pkg == "root" else f"{PKG}.{pkg}"
            out.setdefault(module, set()).update(names)
    for pkg, table in tiers.get("internal", {}).items():
        module = PKG if pkg == "root" else f"{PKG}.{pkg}"
        out.get(module, set()).difference_update(table)
    return out


def _imports(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    for node in ast.walk(ast.parse("\n".join(lines))):
        if isinstance(node, ast.ImportFrom) and node.module and node.module.split(".")[0] == PKG:
            marked = bool(MARK.search(lines[node.lineno - 1]))
            yield node.module, [a.name for a in node.names], marked, node.lineno
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] == PKG:
                    marked = bool(MARK.search(lines[node.lineno - 1]))
                    yield alias.name, [], marked, node.lineno


def _offences():
    public = _public()
    bad, internal = [], 0
    for path in _scripts():
        rel = path.relative_to(ROOT).as_posix()
        for module, names, marked, line in _imports(path):
            parts = module.split(".")
            if len(parts) > 1 and parts[1] in TOOLKITS:
                continue
            if marked:
                internal += max(len(names), 1)
                continue
            allowed = public.get(module)
            if allowed is None:
                bad.append(f"{rel}:{line}: {module} is not a public package")
                continue
            for name in names:
                if name not in allowed:
                    bad.append(f"{rel}:{line}: {module}.{name} is not public")
            if not names:
                bad.append(f"{rel}:{line}: import {module}: use `from {module} import <name>`")
    return bad, internal


def test_examples_import_public_names():
    bad, _ = _offences()
    assert not bad, (
        "Numbered examples import public names only (tests/test_example_imports.py); "
        "import from the package, or mark a check of an implementation with "
        "`# internal: <what it checks>`:\n" + "\n".join(bad)
    )


def test_internal_imports_only_fall():
    _, internal = _offences()
    assert internal <= INTERNAL_CEILING, (
        f"{internal} names imported under `# internal:` marks, ceiling {INTERNAL_CEILING}: "
        "use the public API instead"
    )


@pytest.mark.parametrize("module", sorted(_public()))
def test_public_packages_import(module):
    importlib.import_module(module)
