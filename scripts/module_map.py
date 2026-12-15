"""Write the module map, docs/d/D11_module_map*, from the source tree.

    python scripts/module_map.py            # rewrite the pages
    python scripts/module_map.py --check    # exit 1 if a page is out of date
    python scripts/module_map.py --coverage # also list public names no doc names

The map has one page per package. Each page lists every module under the
package, with its one-line summary and line count, and every public class,
function and method in it, by name in backticks, with the first sentence of its
docstring. Public follows the documentation convention of the shared standard:
a name without a leading underscore (dunder methods aside), in any module. A
module, class or function lists under its own dotted name, a method as
``Class.method``, so the documentation audit finds each one named.

The index page adds the package dependency table: which kernel packages each
package imports, read from the import statements.

The map is read from the abstract syntax tree only, so it needs no install and
imports nothing. ``tests/test_module_map.py`` fails when a committed page no
longer matches the source.
"""

from __future__ import annotations

import argparse
import ast
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PKG_NAME = "implicit_geometry_kernel"
SRC = ROOT / "src" / PKG_NAME
DOCS = ROOT / "docs"
INDEX = DOCS / "d" / "D11_module_map.md"
PAGES = DOCS / "d" / "D11_module_map"
TOP = "top_level"

HEADER = (
    "<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:\n"
    "     change the docstrings, then run `python scripts/module_map.py`. -->\n"
)


@dataclass
class Symbol:
    name: str
    kind: str
    summary: str


@dataclass
class Module:
    dotted: str
    path: Path
    package: bool
    summary: str
    lines: int
    symbols: list[Symbol] = field(default_factory=list)
    imports: set[str] = field(default_factory=set)


_ROLE = re.compile(r":[a-z]+(?::[a-z]+)?:`~?([^`<]*?)(?:\s*<[^>]*>)?`")
_LITERAL = re.compile(r"``([^`]+)``")


def summary(doc: str | None) -> str:
    """First sentence of a docstring, as Markdown on one line."""
    if not doc:
        return ""
    para = doc.strip().split("\n\n")[0]
    text = " ".join(line.strip() for line in para.splitlines())
    text = _ROLE.sub(lambda m: f"`{m.group(1).split('.')[-1] if m.group(1).count('.') > 1 else m.group(1)}`", text)
    text = _LITERAL.sub(r"`\1`", text)
    m = re.search(r"(?<!\be\.g)(?<!\bi\.e)(?<!\bcf)(?<!\bvs)\.(\s|$)", text)
    if m and m.start() < len(text) - 1:
        text = text[: m.start() + 1]
    text = text.replace("|", "\\|")
    if len(text) > 220:
        text = text[:217].rsplit(" ", 1)[0] + " …"
    return text


def _public(name: str) -> bool:
    return not name.startswith("_")


def _resolve_import(mod: Module, node: ast.ImportFrom | ast.Import) -> list[str]:
    out = []
    if isinstance(node, ast.Import):
        out = [a.name for a in node.names]
    else:
        if node.level:
            base = mod.dotted.split(".")
            if not mod.package:
                base = base[:-1]
            base = base[: len(base) - (node.level - 1)]
            target = ".".join(base + ([node.module] if node.module else []))
        else:
            target = node.module or ""
        out = [target]
    return [t for t in out if t == PKG_NAME or t.startswith(PKG_NAME + ".")]


def read_module(path: Path) -> Module:
    rel = path.relative_to(SRC.parent).with_suffix("")
    parts = list(rel.parts)
    package = parts[-1] == "__init__"
    if package:
        parts = parts[:-1]
    text = path.read_text(encoding="utf-8")
    tree = ast.parse(text)
    mod = Module(".".join(parts), path, package, summary(ast.get_docstring(tree)), len(text.splitlines()))
    for node in tree.body:
        dunder = node.name.startswith("__") and node.name.endswith("__") if hasattr(node, "name") else False
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and (_public(node.name) or dunder):
            mod.symbols.append(Symbol(node.name, "function", summary(ast.get_docstring(node))))
        elif isinstance(node, ast.ClassDef) and _public(node.name):
            mod.symbols.append(Symbol(node.name, "class", summary(ast.get_docstring(node))))
            for sub in node.body:
                if isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef)) and _public(sub.name):
                    kind = "property" if any(
                        (isinstance(d, ast.Name) and d.id in ("property", "cached_property"))
                        or (isinstance(d, ast.Attribute) and d.attr in ("cached_property", "setter"))
                        for d in sub.decorator_list
                    ) else "method"
                    if any(isinstance(d, ast.Attribute) and d.attr == "setter" for d in sub.decorator_list):
                        continue
                    mod.symbols.append(Symbol(f"{node.name}.{sub.name}", kind, summary(ast.get_docstring(sub))))
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            mod.imports.update(_resolve_import(mod, node))
    return mod


def read_tree() -> list[Module]:
    files = sorted(p for p in SRC.rglob("*.py") if "graphify-out" not in p.parts)
    return [read_module(p) for p in files]


def package_of(dotted: str) -> str:
    parts = dotted.split(".")
    if len(parts) == 1:
        return TOP
    first = parts[1]
    return first if (SRC / first).is_dir() else TOP


def _source_link(mod: Module, depth: int) -> str:
    rel = mod.path.relative_to(ROOT).as_posix()
    return "../" * depth + rel


def _kind_order(s: Symbol) -> tuple:
    return (s.name.split(".")[0], "." in s.name)


def render_package(pkg: str, mods: list[Module]) -> str:
    title = f"`{PKG_NAME}`, top-level modules" if pkg == TOP else f"`{PKG_NAME}.{pkg}`"
    out = [HEADER, f"# D11 · {title}\n"]
    head = next((m for m in mods if m.package and package_of(m.dotted) == pkg and m.dotted.count(".") <= 1), None)
    if head and head.summary:
        out.append(head.summary + "\n")
    n_sym = sum(len(m.symbols) for m in mods)
    out.append(
        f"{len(mods)} modules, {sum(m.lines for m in mods):,} lines, {n_sym} public names. "
        "↑ [Module map](../D11_module_map.md)\n"
    )
    for m in mods:
        label = "package" if m.package else "module"
        out.append(f"## `{m.dotted}`\n")
        line = f"{label.capitalize()}, {m.lines:,} lines, [source]({_source_link(m, 3)})."
        if m.summary:
            line = m.summary + " " + line
        out.append(line + "\n")
        if m.symbols:
            out.append("| Name | Kind | Summary |\n|---|---|---|")
            for s in m.symbols:
                out.append(f"| `{s.name}` | {s.kind} | {s.summary} |")
            out.append("")
    return "\n".join(out).rstrip() + "\n"


def render_index(groups: dict[str, list[Module]]) -> str:
    out = [HEADER, "# D11 · Module map\n"]
    out.append(
        "Every module in `src/implicit_geometry_kernel`, one page per package, with its "
        "public classes, functions and methods and the first sentence of each docstring. "
        "The pages are written from the source by `scripts/module_map.py`, and a test fails "
        "when they fall behind it, so the map is always the code on `main`. The "
        "[API reference](../api/index.md) documents the supported names (each package's "
        "`__all__`) in full; [API stability](../u/U5_stability.md) says which names are "
        "public. A name listed here but not in an `__all__` is internal: it may change "
        "without a deprecation.\n"
    )
    out.append("| Package | Modules | Lines | Public names | Does |\n|---|---|---|---|---|")
    for pkg, mods in groups.items():
        head = next((m for m in mods if m.package and m.dotted.count(".") <= 1), None)
        does = head.summary if head and pkg != TOP else "The package root, deprecation helpers, profiling and tolerances."
        name = "top level" if pkg == TOP else f"`{pkg}`"
        out.append(
            f"| [{name}](D11_module_map/{pkg}.md) | {len(mods)} | {sum(m.lines for m in mods):,} | "
            f"{sum(len(m.symbols) for m in mods)} | {does} |"
        )
    total = [m for ms in groups.values() for m in ms]
    out.append(
        f"| **Total** | **{len(total)}** | **{sum(m.lines for m in total):,}** | "
        f"**{sum(len(m.symbols) for m in total)}** | |\n"
    )
    out.append("## Package dependencies\n")
    out.append(
        "Which kernel packages each package imports (any import, including ones made inside "
        "a function to break a cycle). Rows import columns. The layer rules that limit these "
        "edges are in [module architecture](D2_contributing/module_architecture.md) and are "
        "checked by `tests/test_import_boundary.py`.\n"
    )
    names = [p for p in groups if p != TOP]
    out.append("| Imports → | " + " | ".join(f"`{p}`" for p in names) + " |")
    out.append("|---|" + "---|" * len(names))
    for p in names:
        deps = {package_of(i) for m in groups[p] for i in m.imports}
        out.append(f"| `{p}` | " + " | ".join("●" if (q in deps and q != p) else "" for q in names) + " |")
    out.append("")
    out.append("```{toctree}\n:hidden:\n")
    for pkg in groups:
        out.append(f"D11_module_map/{pkg}")
    out.append("```")
    return "\n".join(out).rstrip() + "\n"


def build() -> dict[Path, str]:
    mods = read_tree()
    groups: dict[str, list[Module]] = {}
    for m in mods:
        groups.setdefault(package_of(m.dotted), []).append(m)
    order = sorted(groups, key=lambda p: (p == TOP, p))
    groups = {p: sorted(groups[p], key=lambda m: m.dotted) for p in order}
    pages = {INDEX: render_index(groups)}
    for pkg, ms in groups.items():
        pages[PAGES / f"{pkg}.md"] = render_package(pkg, ms)
    return pages


def coverage() -> list[str]:
    """Public names (modules, classes, functions, methods) that no doc page names
    in backticks, outside the module map itself."""
    named: set[str] = set()
    tick = re.compile(r"`([A-Za-z_][\w.]*)(?:\(\))?`")
    for p in DOCS.rglob("*.md"):
        if p == INDEX or PAGES in p.parents:
            continue
        named.update(tick.findall(p.read_text(encoding="utf-8")))
    missing = []
    for m in read_tree():
        if not m.package and Path(m.dotted.split(".")[-1]).name[:1] != "_" and m.dotted not in named:
            missing.append(m.dotted)
        for s in m.symbols:
            if s.name not in named and f"{m.dotted}.{s.name}" not in named:
                missing.append(f"{m.dotted}.{s.name}")
    return missing


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true", help="exit 1 if a page is out of date")
    ap.add_argument("--coverage", action="store_true", help="list public names only the map names")
    args = ap.parse_args(argv)
    pages = build()
    if args.coverage:
        miss = coverage()
        print("\n".join(miss))
        print(f"{len(miss)} public names are named only in the module map", file=sys.stderr)
        return 0
    stale = [p for p, text in pages.items() if not p.exists() or p.read_text(encoding="utf-8") != text]
    extra = [p for p in PAGES.glob("*.md") if p not in pages] if PAGES.exists() else []
    if args.check:
        for p in stale + extra:
            print(f"out of date: {p.relative_to(ROOT)}")
        if stale or extra:
            print("run: python scripts/module_map.py", file=sys.stderr)
            return 1
        return 0
    PAGES.mkdir(parents=True, exist_ok=True)
    for p in extra:
        p.unlink()
    for p in stale:
        p.write_text(pages[p], encoding="utf-8")
    print(f"wrote {len(stale)} page(s), removed {len(extra)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
