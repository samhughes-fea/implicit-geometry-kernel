"""The five-node transition quadrilateral and its prism (R15)."""
from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.mesh.elements import (
    PENTA5_NODES, penta5_halves, penta5_order, penta5_rule, penta5_shape, penta10_halves, penta10_rule,
    penta10_shape,
)

_POINTS = [(-0.7, -0.3), (-0.2, 0.9), (0.0, 0.0), (0.3, -1.0), (0.85, 0.4), (-1.0, 1.0)]


def test_the_shape_functions_are_one_at_their_node_and_zero_at_the_others():
    for i, (xi, eta) in enumerate(PENTA5_NODES):
        assert penta5_shape(xi, eta)[0] == pytest.approx(np.eye(5)[i], abs=1e-15)


@pytest.mark.parametrize("xi, eta", _POINTS)
def test_they_sum_to_one_and_reproduce_a_linear_field(xi, eta):
    """Linear completeness (R15.1): the patch test's condition."""
    N, dN = penta5_shape(xi, eta)
    assert N.sum() == pytest.approx(1.0, abs=1e-15)
    assert dN.sum(axis=0) == pytest.approx(np.zeros(2), abs=1e-15)
    assert N @ PENTA5_NODES == pytest.approx((xi, eta), abs=1e-15)
    assert dN.T @ PENTA5_NODES == pytest.approx(np.eye(2), abs=1e-15)


def test_the_three_node_side_is_linear_between_its_nodes_and_the_others_are_a_quads():
    for xi in np.linspace(-1.0, 1.0, 9):
        N = penta5_shape(xi, -1.0)[0]
        want = [max(-xi, 0.0), 1.0 - abs(xi), max(xi, 0.0), 0.0, 0.0]
        assert N == pytest.approx(want, abs=1e-15)
        top = penta5_shape(xi, 1.0)[0]
        assert top == pytest.approx([0.0, 0.0, 0.0, 0.5 * (1 + xi), 0.5 * (1 - xi)], abs=1e-15)
    for eta in np.linspace(-1.0, 1.0, 5):
        assert penta5_shape(1.0, eta)[0] == pytest.approx([0, 0, 0.5 * (1 - eta), 0.5 * (1 + eta), 0], abs=1e-15)


def test_the_derivatives_are_the_shape_functions_slopes():
    h = 1e-6
    for xi, eta in _POINTS[:3] + [(0.3, -0.6)]:
        dN = penta5_shape(xi, eta)[1]
        fd = np.column_stack([(penta5_shape(xi + h, eta)[0] - penta5_shape(xi - h, eta)[0]) / (2 * h),
                              (penta5_shape(xi, eta + h)[0] - penta5_shape(xi, eta - h)[0]) / (2 * h)])
        if abs(xi) > h:
            assert dN == pytest.approx(fd, abs=1e-9)


def _area(X):
    pts, w = penta5_rule()
    return sum(wi * np.linalg.det(penta5_shape(*p)[1].T @ X) for p, wi in zip(pts, w))


def test_the_rule_gives_the_area_with_the_edge_node_anywhere_on_its_side():
    """Exact for a straight-sided element (R15.3): a trapezium whose edge node is off the middle."""
    X = np.array([(0.0, 0.0), (0.3, 0.0), (2.0, 0.0), (1.6, 1.0), (0.2, 1.0)])
    assert _area(X) == pytest.approx(0.5 * (2.0 + 1.4) * 1.0, rel=1e-14)
    a, b = penta5_halves(X)
    shoelace = lambda P: 0.5 * abs(sum(P[i, 0] * P[(i + 1) % 4, 1] - P[(i + 1) % 4, 0] * P[i, 1] for i in range(4)))
    assert shoelace(a) + shoelace(b) == pytest.approx(1.7, rel=1e-14)


def test_the_jacobian_is_positive_at_the_edge_node_where_a_pentagons_is_zero():
    X = np.array([(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (1.6, 1.0), (0.2, 1.0)])
    for xi in (-1e-9, 0.0, 1e-9):
        assert np.linalg.det(penta5_shape(xi, -1.0)[1].T @ X) == pytest.approx(0.5, rel=1e-8)


def test_the_prism_is_the_element_through_a_row():
    X5 = np.array([(0.0, 0.0), (0.3, 0.0), (2.0, 0.0), (1.6, 1.0), (0.2, 1.0)])
    X = np.vstack([np.column_stack([X5, np.zeros(5)]), np.column_stack([X5, np.full(5, 0.25)])])
    pts, w = penta10_rule()
    vol = 0.0
    for p, wi in zip(pts, w):
        N, dN = penta10_shape(*p)
        assert N.sum() == pytest.approx(1.0, abs=1e-15)
        assert N @ X == pytest.approx(penta10_shape(*p)[0] @ X)
        vol += wi * np.linalg.det(dN.T @ X)
    assert vol == pytest.approx(1.7 * 0.25, rel=1e-14)
    a, b = penta10_halves(X)
    assert a.shape == b.shape == (8, 3)
    assert a[4:, 2] == pytest.approx(0.25) and b[:4, 2] == pytest.approx(0.0)


def test_the_reference_order_starts_on_the_side_with_three_nodes():
    """The mesh lists the root-side row then the tip-side row backwards; either may hold three."""
    assert penta5_order([0.0, 0.0, 0.0, 1.0, 1.0]) == (0, 1, 2, 3, 4)
    assert penta5_order([0.0, 0.0, 1.0, 1.0, 1.0]) == (2, 3, 4, 0, 1)
    with pytest.raises(ValueError, match="three"):
        penta5_order([0.0, 0.0, 0.0, 0.0, 1.0])
