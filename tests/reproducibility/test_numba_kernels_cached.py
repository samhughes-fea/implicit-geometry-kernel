"""Every Numba kernel caches its compiled code on disk (plan P1d)."""

from __future__ import annotations

import ast
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "src" / "implicit_geometry_kernel"


def test_every_numba_kernel_sets_cache_true():
    missing = []
    for path in SRC.rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not isinstance(node, ast.FunctionDef):
                continue
            for dec in node.decorator_list:
                name = dec.func if isinstance(dec, ast.Call) else dec
                ident = getattr(name, "id", getattr(name, "attr", ""))
                if ident not in ("njit", "jit", "vectorize", "guvectorize"):
                    continue
                cached = isinstance(dec, ast.Call) and any(
                    k.arg == "cache" and isinstance(k.value, ast.Constant) and k.value.value is True
                    for k in dec.keywords
                )
                if not cached:
                    missing.append(f"{path.relative_to(SRC)}:{node.lineno} {node.name}")
    assert not missing, "Numba kernels without cache=True: " + ", ".join(missing)
