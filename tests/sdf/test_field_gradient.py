"""Analytic in-plane gradients of SDF trees (decision 0048, plan row RB5).

The library takes no difference quotient; this test does, as an independent check
(fourth-order central differences away from kinks).
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.sdf import (
    Box,
    CallableField,
    Capsule,
    Circle,
    GeometrySolver,
    GradientUnavailable,
    HalfPlane,
    Intersect,
    LoftedPolygonSDF,
    Offset,
    OrientedBox,
    Polygon,
    Rotate,
    RoundedBox,
    Shell,
    Slab,
    Subtract,
    Union,
    declare_gradient,
    field_gradient,
)
from implicit_geometry_kernel.sdf.nodes.span import ComplementNode, LawOffsetNode, MaxNode, SpanIntervalNode
from implicit_geometry_kernel.sdf.nodes.tagged import FieldOffsetNode, MidSurfaceNode, PolylineBandSDF, TagNode

L_SHAPE = Polygon(((-1.0, -1.0), (1.0, -1.0), (1.0, 0.0), (0.0, 0.0), (0.0, 1.0), (-1.0, 1.0)))


def _fd4(node, pts, h=1e-4):
    def f(q):
        return node.evaluate(q).phi

    g = np.zeros((len(pts), 2))
    for d in range(2):
        e = np.zeros(3)
        e[d] = h
        g[:, d] = (-f(pts + 2 * e) + 8 * f(pts + e) - 8 * f(pts - e) + f(pts - 2 * e)) / (12 * h)
    return g


NODES = [
    Circle(0.2, -0.1, 0.9),
    HalfPlane(0.3, 0.8, 0.1),
    Box(0.1, 0.0, 1.0, 0.5),
    RoundedBox(0.0, 0.1, 0.9, 0.6, 0.2),
    OrientedBox(0.1, -0.2, 0.8, 0.4, 0.6),
    Capsule(-0.5, -0.2, 0.7, 0.4, 0.3),
    L_SHAPE,
    PolylineBandSDF(np.array([[-1.0, -0.5], [0.0, 0.4], [1.0, -0.2]]), 0.15),
    Union(Circle(-0.5, 0.0, 0.6), Circle(0.6, 0.1, 0.5)),
    Intersect(Circle(-0.3, 0.0, 1.0), Box(0.0, 0.0, 1.0, 0.6)),
    Subtract(Box(0.0, 0.0, 1.2, 1.0), Circle(0.2, 0.1, 0.5)),
    Offset(L_SHAPE, 0.1),
    Shell(Circle(0.0, 0.0, 1.0), 0.2),
    Slab(Circle(0.0, 0.0, 1.0), 0.3),
    Rotate(Box(0.2, 0.1, 0.9, 0.3), 0.7, 0.1, -0.2),
    ComplementNode(Circle(0.0, 0.0, 0.8)),
    MaxNode(Circle(0.0, 0.0, 1.0), HalfPlane(1.0, 0.0, -0.2)),
    LawOffsetNode(Circle(0.0, 0.0, 0.8), lambda z: 0.1 + 0.0 * z),
    TagNode(L_SHAPE, 2),
    MidSurfaceNode(Circle(0.0, 0.0, 1.0), Offset(Circle(0.0, 0.0, 1.0), -0.2)),
    LoftedPolygonSDF(lambda z: np.array([[-1.0, -0.4], [1.0, -0.4], [1.0, 0.4], [-1.0, 0.4]]) * (1.0 + 0.1 * z)),
]


@pytest.mark.parametrize("node", NODES, ids=lambda n: type(n).__name__)
def test_analytic_gradient_matches_differences_away_from_kinks(node):
    rng = np.random.default_rng(11)
    pts = np.column_stack([rng.uniform(-1.6, 1.6, (300, 2)), np.zeros(300)])
    phi, g = field_gradient(node, pts)
    assert np.array_equal(phi, node.evaluate(pts).phi)
    ref = _fd4(node, pts)
    smooth = np.all(np.isfinite(g), axis=1) & (np.abs(_fd4(node, pts, 3e-4) - ref).max(axis=1) < 1e-6)
    assert smooth.sum() > 200  # most points are away from kinks
    assert np.allclose(g[smooth], ref[smooth], atol=1e-7)


def test_exact_distances_have_unit_gradients():
    rng = np.random.default_rng(12)
    pts = rng.uniform(-1.6, 1.6, (500, 2))
    _, g = field_gradient(L_SHAPE, pts)
    assert np.allclose(np.linalg.norm(g, axis=1), 1.0)


def test_on_the_boundary_the_polygon_gradient_is_the_outward_normal():
    pts = np.array([[0.5, -1.0], [1.0, -0.5], [-1.0, 0.3]])
    _, g = field_gradient(L_SHAPE, pts)
    assert np.allclose(g, [[0.0, -1.0], [1.0, 0.0], [-1.0, 0.0]])


def test_opaque_nodes_raise_until_declared():
    leaf = CallableField("disc", lambda x, y: np.hypot(x, y) - 1.0)
    with pytest.raises(GradientUnavailable):
        field_gradient(Union(leaf, Circle(2.0, 0.0, 0.5)), np.array([[0.5, 0.2]]))
    declare_gradient(leaf, lambda x, y: (x / np.hypot(x, y), y / np.hypot(x, y)))
    _, g = field_gradient(leaf, np.array([[3.0, 4.0]]))
    assert np.allclose(g, [[0.6, 0.8]])
    with pytest.raises(GradientUnavailable):
        field_gradient(FieldOffsetNode(Circle(), lambda p: 0.1 * p[:, 0]), np.array([[0.5, 0.2]]))
    out = SpanIntervalNode(Circle(), 0.0, 1.0)
    _, g = field_gradient(out, np.array([[0.5, 0.2, 2.0]]))
    assert np.all(np.isnan(g))


def test_solver_uses_analytic_gradients_and_reports_the_method():
    solver = GeometrySolver(tolerance=1e-12, max_step=1.0)
    res = solver.project(L_SHAPE, np.array([[0.3, 0.6, 0.0], [1.4, -0.3, 0.0]]))
    assert res.gradient_method == "analytic" and res.converged.all()
    leaf = CallableField("disc", lambda x, y: np.hypot(x, y) - 1.0)
    with pytest.raises(GradientUnavailable):
        solver.project(leaf, np.array([[0.3, 0.6, 0.0]]))
    res = GeometrySolver(tolerance=1e-10, max_step=1.0, gradient_method="difference").project(leaf, np.array([[0.3, 0.6, 0.0]]))
    assert res.gradient_method == "difference" and res.converged.all()
    with pytest.raises(ValueError):
        GeometrySolver(gradient_method="guess")
