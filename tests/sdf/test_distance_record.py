"""Exact-distance and Lipschitz records of SDF trees (decision 0048, plan row RB4).

Each claim is checked against a brute-force distance to the zero set: where a record
says a side is exact, ``|phi|`` equals the distance there; everywhere a record with
``lipschitz <= 1`` says ``|phi|`` is a bound, it never exceeds the distance.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.sdf import (
    Box,
    CallableField,
    Circle,
    DistanceRecord,
    Intersect,
    Offset,
    Polygon,
    Shell,
    Slab,
    Subtract,
    Union,
    declare_distance,
    distance_record,
)
from implicit_geometry_kernel.sdf.nodes.span import ComplementNode, LawOffsetNode
from implicit_geometry_kernel.sdf.nodes.tagged import FieldOffsetNode, TagNode

_GRID = np.linspace(-2.0, 2.0, 801)


def _phi(node, pts):
    return node.evaluate(np.column_stack([pts, np.zeros(len(pts))])).phi


def _boundary(node) -> np.ndarray:
    """Points of the zero set, from sign changes on a fine grid, refined by bisection."""
    X, Y = np.meshgrid(_GRID, _GRID)
    P = np.column_stack([X.ravel(), Y.ravel()])
    F = _phi(node, P).reshape(X.shape)
    pairs = []
    for a, b in ((F[:, :-1], F[:, 1:]), (F[:-1, :], F[1:, :])):
        pairs.append(np.sign(a) != np.sign(b))
    pts = []
    for mask, (di, dj) in zip(pairs, ((0, 1), (1, 0))):
        ii, jj = np.nonzero(mask)
        p0 = np.column_stack([X[ii, jj], Y[ii, jj]])
        p1 = np.column_stack([X[ii + di, jj + dj], Y[ii + di, jj + dj]])
        f0 = _phi(node, p0)
        for _ in range(40):
            m = 0.5 * (p0 + p1)
            fm = _phi(node, m)
            same = np.sign(fm) == np.sign(f0)
            p0 = np.where(same[:, None], m, p0)
            f0 = np.where(same, fm, f0)
            p1 = np.where(same[:, None], p1, m)
        pts.append(0.5 * (p0 + p1))
    return np.vstack(pts)


def _check(node, record: DistanceRecord, n: int = 400, seed: int = 3) -> None:
    rng = np.random.default_rng(seed)
    q = rng.uniform(-1.8, 1.8, size=(n, 2))
    phi = _phi(node, q)
    zs = _boundary(node)
    d = np.min(np.linalg.norm(q[:, None, :] - zs[None, :, :], axis=2), axis=1)
    tol = 2.5 * (_GRID[1] - _GRID[0])  # the boundary sample spacing
    if record.is_bound:
        assert np.all(np.abs(phi) <= d + 1e-9 + tol * 0.05), "a bound exceeded the distance"
    if record.exact_outside:
        out = phi > 0
        assert np.allclose(phi[out], d[out], atol=tol)
    if record.exact_inside:
        ins = phi < 0
        assert np.allclose(-phi[ins], d[ins], atol=tol)


SQUARE = Polygon(((-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)))
L_SHAPE = Polygon(((-1.0, -1.0), (1.0, -1.0), (1.0, 0.0), (0.0, 0.0), (0.0, 1.0), (-1.0, 1.0)))


@pytest.mark.parametrize(
    "node, sides",
    [
        (Circle(0.2, -0.1, 0.9), "both"),
        (Box(0.0, 0.0, 1.0, 0.5), "both"),
        (L_SHAPE, "both"),
        (Union(Circle(-0.5, 0.0, 0.6), Circle(0.6, 0.1, 0.5)), "outside"),
        (Intersect(Circle(-0.3, 0.0, 1.0), Circle(0.3, 0.0, 1.0)), "inside"),
        (Subtract(SQUARE, Circle(0.0, 0.0, 0.5)), "inside"),
        (Offset(L_SHAPE, 0.2), "outside"),
        (Offset(L_SHAPE, -0.2), "inside"),
        (Shell(Circle(0.0, 0.0, 1.0), 0.2), "outside"),
        (ComplementNode(Union(Circle(-0.5, 0.0, 0.6), Circle(0.6, 0.1, 0.5))), "inside"),
        (TagNode(Circle(0.0, 0.0, 1.0), 3), "both"),
    ],
)
def test_records_hold_against_brute_force_distances(node, sides):
    record = distance_record(node)
    assert record.sides == sides
    assert record.lipschitz == 1.0
    _check(node, record)


def test_one_sided_rules_are_not_over_claimed():
    # Two overlapping discs: at the origin |phi| = 0.1, but the union's boundary is
    # 0.33 away (the lens cusps), so the union is a bound inside, not a distance.
    u = Union(Circle(-0.5, 0.0, 0.6), Circle(0.5, 0.0, 0.6))
    assert not distance_record(u).exact_inside
    phi = _phi(u, np.array([[0.0, 0.0]]))[0]
    assert -phi == pytest.approx(0.1) and np.sqrt(0.6**2 - 0.5**2) > -phi + 0.2


def test_opaque_and_varying_fields_are_unknown_until_declared():
    leaf = CallableField("disc", lambda x, y: np.hypot(x, y) - 1.0)
    assert distance_record(leaf).sides == "none" and distance_record(leaf).lipschitz is None
    declare_distance(leaf, "both")
    assert distance_record(leaf).sides == "both"
    assert distance_record(Union(leaf, Circle(2.0, 0.0, 0.5))).sides == "outside"
    varying = FieldOffsetNode(Circle(0.0, 0.0, 1.0), lambda p: 0.1 * p[:, 0])
    assert distance_record(varying).lipschitz is None
    law = LawOffsetNode(Circle(0.0, 0.0, 1.0), lambda z: 0.1 + 0.0 * z)
    assert distance_record(law).sides == "none" and distance_record(law).lipschitz == 1.0
    assert distance_record(Slab(Circle(0.0, 0.0, 1.0), 0.1)).sides == "none"


def test_record_validates():
    with pytest.raises(ValueError):
        DistanceRecord("sometimes")
    with pytest.raises(ValueError):
        DistanceRecord("both", -1.0)
