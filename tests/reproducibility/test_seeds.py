"""No result depends on an unseeded random generator (G3, plan RR2).

Randomness in ``src/`` must come from a generator built with a fixed seed
(``np.random.default_rng(<int>)``). The global NumPy state, the ``random`` module
and seedless generators make two runs differ, so they are refused here. U4 lists
the seeded generators.
"""

import ast
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "src" / "implicit_geometry_kernel"

# The one seeded generator today; a new one is added here and to U4 on purpose.
SEEDED = {"mesh/fill/delaunay.py"}
GENERATORS = {"default_rng", "RandomState", "Generator", "SeedSequence", "PCG64", "MT19937", "Philox", "SFC64"}


def _dotted(node: ast.AST) -> str:
    parts = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        parts.append(node.id)
    return ".".join(reversed(parts))


def _problems(path: Path) -> list[str]:
    rel = path.relative_to(SRC).as_posix()
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else [node.module or ""]
            if any(n == "random" or n.startswith("random.") for n in names):
                out.append(f"{rel}:{node.lineno} imports the random module")
        if isinstance(node, ast.Call):
            name = _dotted(node.func)
            if ".random." not in f".{name}" and not name.startswith("random."):
                continue
            leaf = name.rsplit(".", 1)[-1]
            if leaf in GENERATORS:
                seeded = bool(node.args) and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, int)
                if not seeded:
                    out.append(f"{rel}:{node.lineno} {name}() without a fixed integer seed")
                elif rel not in SEEDED:
                    out.append(f"{rel}:{node.lineno} new seeded generator: add it to SEEDED and to U4")
            else:
                out.append(f"{rel}:{node.lineno} {name}() draws from global random state")
    return out


def test_every_random_generator_in_src_has_a_fixed_seed():
    problems = [p for path in sorted(SRC.rglob("*.py")) for p in _problems(path)]
    assert problems == []


def test_the_scan_catches_unseeded_use(tmp_path):
    bad = tmp_path / "bad.py"
    bad.write_text("import numpy as np\nimport random\nnp.random.rand(3)\nnp.random.default_rng()\n", encoding="utf-8")
    global SRC
    old, SRC = SRC, tmp_path
    try:
        found = _problems(bad)
    finally:
        SRC = old
    assert len(found) == 3
