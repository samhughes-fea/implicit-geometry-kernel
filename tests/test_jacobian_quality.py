"""Element Jacobian quality: scaled Jacobian and condition number (R9.21)."""
from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
from implicit_geometry_kernel.mesh.quality import (
    JACOBIAN_DTYPE,
    QUALITY_DTYPE,
    curved_jacobian_quality,
    element_quality,
    linear_jacobian_quality,
)
from implicit_geometry_kernel.mesh.shell import (
    ShellMeshInvariantError,
    check_quadratic_shell_mesh,
    check_shell_mesh,
    scaled_jacobians,
)

S3 = np.sqrt(3.0)


def _one(points, element=None):
    points = np.asarray(points, float)
    if points.shape[1] == 2:
        points = np.column_stack([points, np.zeros(len(points))])
    element = tuple(range(len(points))) if element is None else element
    row = linear_jacobian_quality(points, [element])[0]
    return float(row["scaled_jacobian"]), float(row["condition"])


def _regular(n, r=1.0):
    a = 2.0 * np.pi * np.arange(n) / n
    return np.column_stack([r * np.cos(a), r * np.sin(a)])


# --- linear elements --------------------------------------------------------------

@pytest.mark.parametrize("points", [
    [(0, 0), (1, 0), (0.5, S3 / 2)],
    [(0, 0), (1, 0), (1, 1), (0, 1)],
    _regular(5), _regular(6), _regular(9),
])
def test_ideal_elements_score_one(points):
    scaled, cond = _one(points)
    assert scaled == pytest.approx(1.0, abs=1e-12)
    assert cond == pytest.approx(1.0, abs=1e-12)


def test_known_values_match_verdict():
    # right isosceles triangle: Verdict tri_condition = 2 / sqrt(3)
    assert _one([(0, 0), (1, 0), (0, 1)])[1] == pytest.approx(2.0 / S3)
    # 2 x 1 rectangle: square corners, condition (4 + 1) / (2 * 2)
    assert _one([(0, 0), (2, 0), (2, 1), (0, 1)]) == pytest.approx((1.0, 1.25))
    # rhombus with 60 degree corners: scaled Jacobian sin 60
    rhombus = [(0, 0), (1, 0), (1.5, S3 / 2), (0.5, S3 / 2)]
    assert _one(rhombus)[0] == pytest.approx(S3 / 2)
    assert _one(rhombus)[1] == pytest.approx(1.0 / (S3 / 2))


def test_measures_ignore_size_position_rotation_and_first_node():
    rng = np.random.default_rng(3)
    for n in (3, 4, 6):
        p = _regular(n) + rng.normal(0.0, 0.08, (n, 2))
        ref = _one(p)
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        if np.linalg.det(q) < 0:
            q[:, 0] *= -1.0
        moved = 7.0 * np.column_stack([p, np.zeros(n)]) @ q.T + [1.0, -2.0, 3.0]
        assert _one(moved) == pytest.approx(ref)
        assert _one(np.roll(p, 1, axis=0)) == pytest.approx(ref)


def test_folded_and_degenerate_elements_are_not_positive():
    bowtie = [(0, 0), (1, 0), (0, 1), (1, 1)]
    dart = [(0, 0), (2, 0), (0.5, 0.5), (0, 2)]  # reflex corner at node 2
    collapsed = [(0, 0), (1, 0), (1, 0), (0, 1)]
    for points in (bowtie, dart):
        scaled, cond = _one(points)
        assert scaled <= 0.0 and cond == np.inf
    assert _one(dart)[0] < 0.0
    scaled, cond = _one(collapsed)
    assert scaled <= 0.0 and cond == np.inf


def test_star_shaped_concave_polygon_is_valid():
    star = _regular(10) * np.where(np.arange(10) % 2 == 0, 1.0, 0.6)[:, None]
    scaled, cond = _one(star)
    assert 0.0 < scaled < 1.0 and 1.0 < cond < np.inf


def test_elements_that_are_too_short_are_left_at_zero():
    out = linear_jacobian_quality(np.zeros((2, 3)), [(0, 1)])
    assert out.dtype == JACOBIAN_DTYPE
    assert out["scaled_jacobian"][0] == 0.0 and out["condition"][0] == np.inf


def test_element_quality_carries_the_measures():
    nodes = np.array([(0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0), (1, 2, 0)], float)
    table = element_quality(nodes, [(0, 1, 2, 3), (3, 2, 4)], [0.004, 0.004])
    assert set(JACOBIAN_DTYPE.names) <= set(QUALITY_DTYPE.names)
    assert table["scaled_jacobian"][0] == pytest.approx(1.0)
    assert table["condition"][0] == pytest.approx(1.25)
    assert 0.0 < table["scaled_jacobian"][1] < 1.0


# --- curved elements --------------------------------------------------------------

def _curved(corners, bulge=None):
    corners = np.column_stack([np.asarray(corners, float), np.zeros(len(corners))])
    k = len(corners)
    mids = 0.5 * (corners + np.roll(corners, -1, axis=0))
    if bulge is not None:
        mids[bulge[0]] += bulge[1]
    nodes = np.vstack([corners, mids])
    return nodes, [tuple(range(2 * k))]


def test_straight_curved_elements_match_their_linear_corners():
    for corners in ([(0, 0), (2, 0), (2.3, 1), (0, 1.2)], [(0, 0), (1, 0), (0.2, 0.9)]):
        nodes, conn = _curved(corners)
        curved = curved_jacobian_quality(nodes, conn)[0]
        linear = linear_jacobian_quality(nodes[: len(corners)], [tuple(range(len(corners)))])[0]
        assert curved["scaled_jacobian"] == pytest.approx(linear["scaled_jacobian"])
        assert curved["condition"] >= linear["condition"] - 1e-12


def test_equilateral_tri6_scores_one_from_any_first_corner():
    corners = [(0, 0), (1, 0), (0.5, S3 / 2)]
    values = []
    for shift in range(3):
        nodes, conn = _curved(np.roll(corners, shift, axis=0))
        row = curved_jacobian_quality(nodes, conn)[0]
        values.append((row["scaled_jacobian"], row["condition"]))
    assert np.allclose(values, 1.0)


def test_curved_element_that_folds_inside_is_caught_while_corners_look_fine():
    square = [(0, 0), (1, 0), (1, 1), (0, 1)]
    nodes, conn = _curved(square, bulge=(0, (0.0, 1.3, 0.0)))  # edge 0-1 bulges past edge 2-3
    assert linear_jacobian_quality(nodes[:4], [(0, 1, 2, 3)])["scaled_jacobian"][0] == pytest.approx(1.0)
    row = curved_jacobian_quality(nodes, conn)[0]
    assert row["scaled_jacobian"] <= 0.0 and row["condition"] == np.inf
    # a bulge that stays inside is still valid but no longer ideal
    nodes, conn = _curved(square, bulge=(0, (0.0, 0.1, 0.0)))
    row = curved_jacobian_quality(nodes, conn)[0]
    assert 0.0 < row["scaled_jacobian"] < 1.0 and 1.0 < row["condition"] < np.inf


def test_curved_quality_refuses_other_node_counts():
    with pytest.raises(ValueError):
        curved_jacobian_quality(np.zeros((4, 3)), [(0, 1, 2, 3)])


# --- on kernel meshes -------------------------------------------------------------

def _blade():
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3),
                Station(2.0, 0.7, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-1R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture(scope="module")
def geo():
    return _blade()


@pytest.fixture(scope="module")
def linear(geo):
    return shell_mesh(geo, h=0.25, method="partition")


@pytest.fixture(scope="module")
def curved(linear, geo):
    return quadratic_shell_mesh(linear, geo)


def test_kernel_mesh_quality_and_rollup(linear):
    q = linear.element_quality
    quads = list(linear.quads)
    inside = {k for k, origin in enumerate(linear.node_origin) if origin == "transition"}
    plain = [i for i in quads if not inside & set(linear.elements[i])]
    assert np.min(q["scaled_jacobian"][plain]) > 0.9
    assert np.min(q["scaled_jacobian"][quads]) >= 0.3  # a count change's pattern (R9.29)
    assert np.all(q["scaled_jacobian"] > 0.0) and np.all(np.isfinite(q["condition"]))
    for row in linear.quality:
        idx = [i for i, p in enumerate(linear.partition) if p == row.partition]
        assert row.scaled_jacobian_min == pytest.approx(float(np.min(q["scaled_jacobian"][idx])))
        assert row.condition_max == pytest.approx(float(np.max(q["condition"][idx])))


def test_gate_catches_a_folded_quad(linear):
    i = linear.quads[len(linear.quads) // 2]
    a, b, c, d = linear.elements[i]
    elements = list(linear.elements)
    elements[i] = (a, b, d, c)  # bowtie: same edges are no longer a ring
    bad = dataclasses.replace(linear, elements=tuple(elements))
    problems = check_shell_mesh(bad)
    assert any("scaled Jacobian" in p and f"({i}," in p for p in problems)


def test_gate_threshold_is_adjustable(linear):
    assert check_shell_mesh(linear) == []
    problems = check_shell_mesh(linear, min_scaled_jacobian=0.999)
    assert any("at or below 0.999" in p for p in problems)


def test_curved_gate_passes_and_agrees_with_scaled_jacobians(curved, geo, linear):
    assert check_quadratic_shell_mesh(curved) == []
    q = curved_jacobian_quality(curved.nodes, curved.elements)
    assert np.all(np.sign(q["scaled_jacobian"]) == np.sign(scaled_jacobians(curved)))
    assert quadratic_shell_mesh(linear, geo, strict=True).elements == curved.elements


def test_curved_gate_catches_a_fold_and_a_broken_mid_node(curved):
    quad = curved.quads[0]
    conn = curved.elements[quad]
    nodes = np.array(curved.nodes, float)
    corners = nodes[list(conn[:4])]
    nodes[conn[4]] = corners.mean(axis=0) + 1.5 * (corners.mean(axis=0) - nodes[conn[4]])
    problems = check_quadratic_shell_mesh(dataclasses.replace(curved, nodes=nodes))
    assert any("curved elements with a scaled Jacobian" in p for p in problems)

    elements = list(curved.elements)
    elements[quad] = conn[:4] + (conn[5], conn[4]) + conn[6:]
    problems = check_quadratic_shell_mesh(dataclasses.replace(curved, elements=tuple(elements)))
    assert any("not shared on its edge" in p for p in problems)
    with pytest.raises(ShellMeshInvariantError):
        from implicit_geometry_kernel.mesh.shell import assert_quadratic_shell_mesh

        assert_quadratic_shell_mesh(dataclasses.replace(curved, elements=tuple(elements)))
