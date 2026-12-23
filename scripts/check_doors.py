"""Check that every directory of the library is entered through its door (decision 0053).

    python scripts/check_doors.py            # exit 1 on a problem not in the baseline
    python scripts/check_doors.py --update   # rewrite the baseline (only to shrink it)

A directory's door is the ``__all__`` of its ``__init__.py``. The check reads the
source with ``ast`` (nothing is imported) and reports six kinds of problem, one
line each:

``no-door DIR``
    a directory with modules whose ``__init__.py`` declares no ``__all__``.
``past-door FILE -> MODULE``
    a file outside a directory imports from a module behind that directory's
    door. From ``blade/loft/loft.py``, ``section`` is a door and
    ``section.layout.section_layout`` is two levels past it. A module that the
    door's ``__all__`` lists by name (``geos.lib``) is entered through the door.
``private FILE -> MODULE:NAME``
    an underscore name, or a name from an underscore module, imported into a
    directory that neither holds it nor sits below the one that does.
``two-way DIR: A <-> B``
    two siblings in ``DIR`` that import each other, so they have no order. A
    sibling is a subdirectory, or ``(modules)``: the directory's own modules
    apart from ``__init__.py``.
``dependent DIR: A -> B``
    a sibling in ``DIR`` that imports from a sibling it is declared independent
    of (``INDEPENDENT``). The two integration methods, ``integration/boundary``
    and ``integration/area``, check each other, so neither may import the other
    (decision 0042). This kind is never baselined away: it is not in the
    baseline today.
``long-file FILE``
    a file of more than 1,000 lines, not counting lines that are only a comment
    (decision 0053, amendment 1).

Imports inside functions and under ``TYPE_CHECKING`` count like any other: they
name the same path. Modules of one directory import each other directly, and a
module may import from the modules of the directories above it (``tolerance``,
``_numeric``).

``docs/door-baseline.txt`` lists the problems that existed when the check was
added. The check fails on a problem that is not in the baseline and on a baseline
line that no longer happens, so the baseline only shrinks.
"""

from __future__ import annotations

import argparse
import ast
import sys
from collections.abc import Iterator
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = "implicit_geometry_kernel"
SOURCE = ROOT / "src" / PACKAGE
BASELINE = ROOT / "docs" / "door-baseline.txt"
LOOSE = "(modules)"
MAX_LINES = 1000
# directory -> siblings in it that must not import each other, in either direction
INDEPENDENT: dict[str, frozenset[str]] = {"integration": frozenset({"area", "boundary"})}


def _directories(source: Path) -> list[Path]:
    """Directories under ``source`` (itself included) that hold a Python module."""
    found = [source] + sorted(p for p in source.rglob("*") if p.is_dir() and p.name != "__pycache__")
    return [d for d in found if any(d.glob("*.py"))]


def _has_door(directory: Path) -> bool:
    """Whether the directory's ``__init__.py`` assigns a non-empty ``__all__``."""
    init = directory / "__init__.py"
    if not init.exists():
        return False
    for node in ast.parse(init.read_text(encoding="utf-8")).body:
        targets: list[ast.expr] = []
        if isinstance(node, ast.Assign):
            targets = list(node.targets)
        elif isinstance(node, (ast.AugAssign, ast.AnnAssign)):
            targets = [node.target]
        if any(isinstance(t, ast.Name) and t.id == "__all__" for t in targets):
            value = getattr(node, "value", None)
            if not isinstance(value, (ast.List, ast.Tuple)) or value.elts:
                return True
    return False


def _imports(path: Path, source: Path) -> Iterator[tuple[str, list[str]]]:
    """Each kernel import of a file as (absolute dotted module, imported names)."""
    here = [PACKAGE, *path.parent.relative_to(source).parts]
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.ImportFrom):
            if node.level:
                base = here[: len(here) - (node.level - 1)]
                module = ".".join(base + ([node.module] if node.module else []))
            else:
                module = node.module or ""
            names = [alias.name for alias in node.names]
            # ``from . import sibling`` and ``from ..pkg import module`` name modules
            if module == PACKAGE or module.startswith(PACKAGE + "."):
                yield module, names
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == PACKAGE or alias.name.startswith(PACKAGE + "."):
                    yield alias.name, []


def _resolve(module: str, source: Path) -> tuple[Path, list[str]]:
    """Split a dotted kernel module into its deepest directory and what is left."""
    parts = module.split(".")[1:]
    directory = source
    for i, part in enumerate(parts):
        if (directory / part).is_dir():
            directory = directory / part
        else:
            return directory, parts[i:]
    return directory, []


def code_lines(text: str) -> int:
    """Lines of a file, leaving out the lines that are only a comment."""
    return sum(1 for line in text.splitlines() if not line.lstrip().startswith("#"))


def _label(path: Path, source: Path) -> str:
    rel = path.relative_to(source).as_posix()
    return "." if rel == "." else rel


def _door_names(directory: Path) -> frozenset[str]:
    """The names a literal ``__all__`` of the directory's ``__init__.py`` lists (empty if none)."""
    init = directory / "__init__.py"
    if not init.exists():
        return frozenset()
    for node in ast.parse(init.read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "__all__" for t in node.targets):
            if isinstance(node.value, (ast.List, ast.Tuple)):
                return frozenset(e.value for e in node.value.elts if isinstance(e, ast.Constant) and isinstance(e.value, str))
    return frozenset()


def problems(source: Path = SOURCE, independent: dict[str, frozenset[str]] | None = None) -> list[str]:
    """Every door problem of the tree under ``source``, as sorted lines.

    Parameters
    ----------
    source : pathlib.Path
        The package directory to read; the kernel's own by default.
    independent : dict, optional
        For a directory (its path under ``source``), the siblings in it that must
        not import each other; ``INDEPENDENT`` by default.

    Returns
    -------
    list of str
        One line per problem, in the six forms the module docstring lists.
    """
    found: set[str] = set()
    apart = INDEPENDENT if independent is None else independent
    for directory in _directories(source):
        if not _has_door(directory):
            found.add(f"no-door {_label(directory, source)}")
    uses: set[tuple[Path, str, str]] = set()  # (parent directory, importing sibling, imported sibling)
    for path in sorted(source.rglob("*.py")):
        here = path.parent
        above = [here, *here.parents]
        file_label = _label(path, source)
        if code_lines(path.read_text(encoding="utf-8")) > MAX_LINES:
            found.add(f"long-file {file_label}")
        for module, names in _imports(path, source):
            target, rest = _resolve(module, source)
            # a name imported from a package may itself be a module or a subdirectory;
            # a module the door lists by name is entered through the door
            leaves = [(target, rest, names)]
            if not rest:
                leaves = []
                for name in names or [""]:
                    if name and (target / name).is_dir():
                        leaves.append((target / name, [], []))
                    elif name and (target / f"{name}.py").exists() and name not in _door_names(target):
                        leaves.append((target, [name], []))
                    else:
                        leaves.append((target, [], [name] if name else []))
            for leaf_dir, leaf_rest, leaf_names in leaves:
                common = next(a for a in [leaf_dir, *leaf_dir.parents] if a in above)
                dotted = ".".join([*leaf_dir.relative_to(source).parts, *leaf_rest]) or "."
                inside = leaf_dir == common  # the target's directory holds the importer, or is above it
                if not inside:
                    below = leaf_dir.relative_to(common).parts
                    if len(below) > 1 or leaf_rest:
                        found.add(f"past-door {file_label} -> {dotted}")
                    hidden = [p for p in (*below, *leaf_rest) if p.startswith("_")]
                    for name in leaf_names:
                        if name.startswith("_") or hidden:
                            found.add(f"private {file_label} -> {dotted}:{name}")
                    if hidden and not leaf_names:
                        found.add(f"private {file_label} -> {dotted}:*")
                # sibling order inside the common directory
                mine = here.relative_to(common).parts
                theirs = leaf_dir.relative_to(common).parts
                if path.name == "__init__.py" and not mine:
                    continue  # a door imports what it re-exports
                if not theirs and not leaf_rest:
                    continue  # the common directory's own door
                a = mine[0] if mine else LOOSE
                b = theirs[0] if theirs else LOOSE
                if a != b:
                    uses.add((common, a, b))
    for parent, a, b in uses:
        if {a, b} <= apart.get(_label(parent, source), frozenset()):
            found.add(f"dependent {_label(parent, source)}: {a} -> {b}")
        if a < b and (parent, b, a) in uses:
            found.add(f"two-way {_label(parent, source)}: {a} <-> {b}")
    return sorted(found)


def read_baseline() -> list[str]:
    """Lines of the baseline file, without blanks or comments."""
    if not BASELINE.exists():
        return []
    lines = BASELINE.read_text(encoding="utf-8").splitlines()
    return [line for line in lines if line and not line.startswith("#")]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--update", action="store_true", help="rewrite the baseline")
    args = parser.parse_args(argv)
    found = problems()
    if args.update:
        header = (
            "# Door problems that predate scripts/check_doors.py (decision 0053).\n"
            "# This list only shrinks: fix an import, then delete its line.\n"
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
