"""The tolerance model (plan row TM, ``implicit_geometry_kernel.tolerance``)."""

import re
from pathlib import Path

import pytest

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES, Tolerances

PACKAGE = Path(__file__).resolve().parents[1] / "src" / "implicit_geometry_kernel"
LITERAL = re.compile(r"(?<![\w.])\d*\.?\d+e-\d+\b")

# Bare tolerance-like literals (``1e-9``, ``2.5e-4`` ...) left in the library when the
# model was introduced. New code reads ``tolerance.py``; lower this number as old
# literals move there, never raise it.
LITERAL_CEILING = 722


def _count_literals() -> int:
    count = 0
    for path in PACKAGE.rglob("*.py"):
        if path.name == "tolerance.py":
            continue
        for line in path.read_text(encoding="utf-8").splitlines():
            code = line.split("#", 1)[0]
            count += len(LITERAL.findall(code))
    return count


def test_the_defaults_are_the_documented_classes():
    t = DEFAULT_TOLERANCES
    assert (t.coincident, t.collinear, t.parameter, t.solve, t.gap, t.fidelity) == (
        1e-9, 1e-10, 1e-9, 1e-6, 1e-4, 1e-3)


def test_coincidence_scales_with_length():
    assert DEFAULT_TOLERANCES.coincident_at(80.0) == pytest.approx(8e-8)
    assert DEFAULT_TOLERANCES.coincident_at(0.0) == DEFAULT_TOLERANCES.coincident


def test_a_changed_copy_keeps_the_rest_and_refuses_non_positive_values():
    t = DEFAULT_TOLERANCES.with_(fidelity=1e-4)
    assert t.fidelity == 1e-4 and t.coincident == DEFAULT_TOLERANCES.coincident
    with pytest.raises(ValueError, match="fidelity"):
        Tolerances(fidelity=0.0)


def test_named_constants_take_their_value_from_the_model():
    import importlib

    graph = importlib.import_module("implicit_geometry_kernel.blade.topology.graph")
    partition_mesh = importlib.import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")
    smooth_curve = importlib.import_module("implicit_geometry_kernel.sdf.shapes.smooth_curve")
    builders = importlib.import_module("implicit_geometry_kernel.section.cells.builders")

    assert partition_mesh._T_TOL == DEFAULT_TOLERANCES.parameter
    assert partition_mesh._U_TOL == DEFAULT_TOLERANCES.solve
    assert smooth_curve.COLLINEAR_TOL == DEFAULT_TOLERANCES.collinear
    assert builders.WEB_FOOT_COINCIDENCE_TOL_M == DEFAULT_TOLERANCES.coincident
    assert builders._SKIN_CHAIN_GAP_TOL_M == DEFAULT_TOLERANCES.gap
    assert graph._Z_KEY_TOL == DEFAULT_TOLERANCES.parameter


def test_bare_tolerance_literals_do_not_grow():
    n = _count_literals()
    assert n <= LITERAL_CEILING, (
        f"{n} bare literals like 1e-9 in src (ceiling {LITERAL_CEILING}): "
        "take new tolerances from implicit_geometry_kernel.tolerance")
