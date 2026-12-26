"""Readers of a zero set check its record; an erosion of a superset is refused (decision 0056, LV2)."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.sdf import (
    Box,
    Circle,
    GeometrySolver,
    Offset,
    Shell,
    Slab,
    Union,
    ZeroSetError,
    declare_distance,
    distance_record,
    erosions_of_supersets,
    require_zero_set,
)

TOUCHING = Union(Box(-0.5, 0.0, 0.5, 0.5), Box(0.5, 0.0, 0.5, 0.5))  # two boxes sharing the face x = 0
APART = Union(Box(-1.0, 0.0, 0.4, 0.5), Box(1.0, 0.0, 0.4, 0.5))


def test_the_touching_union_is_the_case_in_hand():
    assert distance_record(TOUCHING).zero_set == "superset"
    assert distance_record(APART).zero_set == "boundary"
    middle = np.array([[0.0, 0.0, 0.0]])
    assert TOUCHING.evaluate(middle).phi[0] == 0.0, "phi = 0 on the shared face, inside the solid"
    assert Offset(TOUCHING, -0.1).evaluate(middle).phi[0] == pytest.approx(0.1), "its erosion is two solids"


@pytest.mark.parametrize("node", [Offset(TOUCHING, -0.1), Shell(TOUCHING, 0.1), Slab(TOUCHING, 0.1)],
                         ids=["offset", "shell", "slab"])
def test_an_erosion_of_a_superset_is_found_and_refused(node):
    assert erosions_of_supersets(node) == (node,)
    assert erosions_of_supersets(Union(node, Circle(3.0, 0.0, 0.2))) == (node,), "found below the root too"
    with pytest.raises(ZeroSetError, match="shared faces"):
        require_zero_set(node, "a test reader")
    assert issubclass(ZeroSetError, ValueError)


@pytest.mark.parametrize("node", [
    Offset(TOUCHING, 0.1),  # a dilation buries the shared face
    Offset(APART, -0.1),  # members apart: the union's zero set is the boundary
    Offset(Box(0.0, 0.0, 1.0, 0.5), -0.1),  # the same solid as one exact member
    Shell(Circle(0.0, 0.0, 1.0), 0.1),
    TOUCHING,
], ids=["dilation", "apart", "one-box", "shell-of-circle", "union-itself"])
def test_sound_trees_pass(node):
    assert erosions_of_supersets(node) == ()
    assert require_zero_set(node, "a test reader") == distance_record(node)


def test_a_declared_base_answers_for_itself():
    base = declare_distance(Union(Box(-0.5, 0.0, 0.5, 0.5), Box(0.5, 0.0, 0.5, 0.5)), "outside", 1.0, "boundary")
    assert erosions_of_supersets(Offset(base, -0.1)) == ()


def test_the_solver_refuses_before_it_projects():
    solver = GeometrySolver()
    points = np.array([[0.3, 0.45, 0.0]])
    with pytest.raises(ZeroSetError):
        solver.project(Offset(TOUCHING, -0.1), points)
    with pytest.raises(ZeroSetError):
        solver.intersect(Circle(0.0, 0.0, 1.0), Offset(TOUCHING, -0.1), points)
    assert solver.project(TOUCHING, points).converged.all()


def test_zero_loops_report_a_superset_and_a_stall():
    from implicit_geometry_kernel.extract import extract_zero_loops
    from implicit_geometry_kernel.provenance import capture_events

    bounds = (-1.5, 1.5, -1.0, 1.0)
    with capture_events() as events:
        loops = extract_zero_loops(Circle(0.0, 0.0, 0.6), 0.0, bounds)
    assert len(loops) == 1 and not events

    with capture_events() as events:
        extract_zero_loops(TOUCHING, 0.0, bounds)
    assert [e.kind for e in events] == ["zero_set"]

    with capture_events() as events:
        extract_zero_loops(Circle(0.0, 0.0, 0.6), 0.0, bounds, n=12, solver=GeometrySolver(iterations=0))
    assert [e.kind for e in events] == ["stall"]
    assert events[0].data["residual"] > 1e-6

    with pytest.raises(ZeroSetError):
        extract_zero_loops(Offset(TOUCHING, -0.1), 0.0, bounds)


def test_the_area_method_refuses_an_eroded_superset():
    from implicit_geometry_kernel.integration import QuadtreeSpec
    from implicit_geometry_kernel.section.properties.area_mesh import check_refine_band

    spec = QuadtreeSpec(x_min=-1.5, x_max=1.5, y_min=-1.0, y_max=1.0)
    assert check_refine_band({"wall": TOUCHING}, spec) == 1.0, "the sign of a superset is enough for an area"
    with pytest.raises(ZeroSetError, match="wall"):
        check_refine_band({"wall": Offset(TOUCHING, -0.1)}, spec)
