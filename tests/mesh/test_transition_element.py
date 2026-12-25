"""The five-node transition quadrilateral and its prism (R15)."""
from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.mesh.elements import (
    PENTA5_NODES, PENTA25_NODES, PENTAQ10_NODES, penta5_halves, penta5_order, penta5_rule, penta5_shape,
    penta10_halves, penta10_rule, penta10_shape, penta25_rule, penta25_shape, pentaq10_rule, pentaq10_shape,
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


# ------------------------------------------------------------------ the quadratic forms (R15.5 to R15.7)
_QUADRATIC = [(PENTAQ10_NODES, pentaq10_shape), (PENTA25_NODES, penta25_shape)]


def _points(dim: int) -> np.ndarray:
    return np.random.default_rng(15).uniform(-1.0, 1.0, (40, dim))


@pytest.mark.parametrize("nodes, shape", _QUADRATIC, ids=["ten nodes", "prism"])
def test_the_quadratic_functions_are_one_at_their_node_and_zero_at_the_others(nodes, shape):
    assert np.array([shape(*p)[0] for p in nodes]) == pytest.approx(np.eye(len(nodes)), abs=1e-14)


@pytest.mark.parametrize("nodes, shape", _QUADRATIC, ids=["ten nodes", "prism"])
def test_they_reproduce_every_quadratic_field_and_its_gradient(nodes, shape):
    dim = nodes.shape[1]
    A = np.arange(1.0, dim * dim + 1.0).reshape(dim, dim)
    A = A + A.T
    b = np.arange(1.0, dim + 1.0)
    f = lambda x: 0.7 + b @ x + 0.5 * x @ A @ x
    values = np.array([f(q) for q in nodes])
    for p in _points(dim):
        N, dN = shape(*p)
        assert N.sum() == pytest.approx(1.0, abs=1e-13)
        assert N @ values == pytest.approx(f(p), abs=1e-12)
        assert dN.T @ values == pytest.approx(b + A @ p, abs=1e-11)


def test_each_half_of_the_wide_side_is_a_quadratic_edge_of_its_own():
    """On the wide side only its five nodes act, and each half is the three-node edge of the
    quadrilateral beside it; the other three sides are the eight-node quadrilateral's."""
    edge = lambda t: np.array([0.5 * t * (t - 1.0), 1.0 - t * t, 0.5 * t * (t + 1.0)])
    for t in np.linspace(-1.0, 1.0, 9):
        N = pentaq10_shape(-0.5 + 0.5 * t, -1.0)[0]
        assert N[[0, 5, 1]] == pytest.approx(edge(t), abs=1e-14) and np.abs(N[[2, 3, 4, 6, 7, 8, 9]]).max() < 1e-14
        N = pentaq10_shape(0.5 + 0.5 * t, -1.0)[0]
        assert N[[1, 6, 2]] == pytest.approx(edge(t), abs=1e-14) and np.abs(N[[0, 3, 4, 5, 7, 8, 9]]).max() < 1e-14
        assert pentaq10_shape(1.0, t)[0][[2, 7, 3]] == pytest.approx(edge(t), abs=1e-14)
        assert pentaq10_shape(-t, 1.0)[0][[3, 8, 4]] == pytest.approx(edge(t), abs=1e-14)


def test_each_half_of_the_prisms_wide_face_is_the_eight_node_face_of_a_hexahedron():
    """The face on the wide station: each half carries the serendipity functions of the
    twenty-node hexahedron beside it, on that half's eight nodes."""
    def serendipity(s, t):   # corners (-1,-1), (1,-1), (1,1), (-1,1), then the middles of the sides between
        c = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
        out = [0.25 * (1 + a * s) * (1 + b * t) * (a * s + b * t - 1) for a, b in c]
        out += [0.5 * (1 - s * s) * (1 - t), 0.5 * (1 + s) * (1 - t * t), 0.5 * (1 - s * s) * (1 + t), 0.5 * (1 - s) * (1 - t * t)]
        return np.array(out)
    halves = {-0.5: [0, 1, 6, 5, 10, 21, 15, 20], 0.5: [1, 2, 7, 6, 11, 22, 16, 21]}
    for centre, nodes in halves.items():
        others = [i for i in range(25) if i not in nodes]
        for s in np.linspace(-1.0, 1.0, 5):
            for t in np.linspace(-1.0, 1.0, 5):
                N = penta25_shape(centre + 0.5 * s, -1.0, t)[0]
                assert N[nodes] == pytest.approx(serendipity(s, t), abs=1e-14)
                assert np.abs(N[others]).max() < 1e-14


@pytest.mark.parametrize("nodes, shape", _QUADRATIC, ids=["ten nodes", "prism"])
def test_the_quadratic_derivatives_are_the_functions_slopes(nodes, shape):
    h = 1e-6
    for p in _points(nodes.shape[1])[:12]:
        if abs(p[0]) < 1e-3:
            continue
        dN = shape(*p)[1]
        for d in range(len(p)):
            e = np.zeros(len(p))
            e[d] = h
            assert dN[:, d] == pytest.approx((shape(*(p + e))[0] - shape(*(p - e))[0]) / (2 * h), abs=1e-8)


def test_the_quadratic_rules_give_the_measure_of_a_curved_element():
    """With its nodes off the straight element the Jacobian is a polynomial in each half, which
    three points a direction integrate: the area is the boundary's (Green), to round-off."""
    X = PENTAQ10_NODES * np.array([1.0, 0.5]) + 0.06 * np.sin(3.0 * PENTAQ10_NODES[:, ::-1])
    pts, w = pentaq10_rule()
    area = sum(wi * np.linalg.det(pentaq10_shape(*p)[1].T @ X) for p, wi in zip(pts, w))
    ring = []   # the boundary, side by side, each a quadratic edge through its three nodes
    for a, m, b in ((0, 5, 1), (1, 6, 2), (2, 7, 3), (3, 8, 4), (4, 9, 0)):
        for t in np.linspace(-1.0, 1.0, 2001)[:-1]:
            ring.append(0.5 * t * (t - 1.0) * X[a] + (1.0 - t * t) * X[m] + 0.5 * t * (t + 1.0) * X[b])
    R = np.array(ring)
    green = 0.5 * float(np.sum(R[:, 0] * np.roll(R[:, 1], -1) - np.roll(R[:, 0], -1) * R[:, 1]))
    assert area == pytest.approx(green, rel=1e-6)
    pts3, w3 = penta25_rule()
    X3 = np.column_stack([X[[0, 1, 2, 3, 4] * 2 + [5, 6, 7, 8, 9] * 2 + [0, 1, 2, 3, 4]], 0.15 * PENTA25_NODES[:, 2]])
    volume = sum(wi * np.linalg.det(penta25_shape(*p)[1].T @ X3) for p, wi in zip(pts3, w3))
    assert w3.sum() == pytest.approx(8.0, rel=1e-14) and volume == pytest.approx(0.3 * area, rel=1e-13)
