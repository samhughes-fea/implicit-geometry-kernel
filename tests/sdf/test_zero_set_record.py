"""Zero-set records of SDF trees, and the four cases where CSG stops being a distance.

Decision 0056 item 2, plan row LV1, V1 section 3.4. A record with ``zero_set="boundary"``
claims that ``phi = 0`` holds on the boundary of the solid the tree describes and
nowhere else. Each claim is checked on a grid by the necessary condition that every
zero has points of both signs near it. Each ``"superset"`` case has a witness: a zero
that is not on the boundary of the described solid.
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
from implicit_geometry_kernel.sdf.nodes.tagged import FieldOffsetNode, MidSurfaceNode, PriorityUnionNode, TagNode

_GRID = np.linspace(-2.0, 2.0, 401)
_RADIUS = 0.03


def _phi(node, pts):
    return node.evaluate(np.column_stack([pts, np.zeros(len(pts))])).phi


def _not_on_boundary(node, pts: np.ndarray) -> np.ndarray:
    """Which of ``pts`` have no point of the other sign within ``_RADIUS``."""
    ang = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)
    ring = np.concatenate([r * np.column_stack([np.cos(ang), np.sin(ang)]) for r in (0.3 * _RADIUS, _RADIUS)])
    near = (pts[:, None, :] + ring[None, :, :]).reshape(-1, 2)
    f = _phi(node, near).reshape(len(pts), len(ring))
    return ~((f < 0.0).any(axis=1) & (f > 0.0).any(axis=1))


def _zero_points(node) -> np.ndarray:
    """Grid points where ``phi`` vanishes to round-off, and zero crossings between grid points."""
    X, Y = np.meshgrid(_GRID, _GRID)
    P = np.column_stack([X.ravel(), Y.ravel()])
    F = _phi(node, P).reshape(X.shape)
    on = np.abs(F) < 1e-12
    pts = [np.column_stack([X[on], Y[on]])]
    for a, b, pa, pb in (
        (F[:, :-1], F[:, 1:], (X[:, :-1], Y[:, :-1]), (X[:, 1:], Y[:, 1:])),
        (F[:-1, :], F[1:, :], (X[:-1, :], Y[:-1, :]), (X[1:, :], Y[1:, :])),
    ):
        cross = (a < 0.0) & (b > 0.0) | (a > 0.0) & (b < 0.0)
        t = a[cross] / (a[cross] - b[cross])
        pts.append(np.column_stack([pa[0][cross] + t * (pb[0][cross] - pa[0][cross]), pa[1][cross] + t * (pb[1][cross] - pa[1][cross])]))
    return np.vstack(pts)


L_SHAPE = Polygon(((-1.0, -1.0), (1.0, -1.0), (1.0, 0.0), (0.0, 0.0), (0.0, 1.0), (-1.0, 1.0)))
FACES = Union(Box(-0.5, 0.0, 0.5, 0.5), Box(0.5, 0.0, 0.5, 0.5))  # two solids sharing the face x = 0
APART = Union(Box(-1.0, 0.0, 0.4, 0.4), Box(1.0, 0.0, 0.4, 0.4))
DISJOINT = Intersect(Circle(-0.6, 0.0, 0.5), Circle(0.6, 0.0, 0.5))  # empty; phi has a minimum 0.1 at the origin
SWALLOWED = Subtract(Circle(0.0, 0.0, 0.5), Circle(0.0, 0.0, 1.0))  # empty; phi has a minimum 0.25 on |x| = 0.75


@pytest.mark.parametrize(
    "node",
    [
        Circle(0.2, -0.1, 0.9),
        L_SHAPE,
        APART,
        Intersect(Circle(-0.3, 0.0, 1.0), Circle(0.3, 0.0, 1.0)),
        Subtract(Box(0.0, 0.0, 1.0, 0.5), Circle(0.0, 0.9, 0.6)),
        Offset(L_SHAPE, 0.2),
        Offset(L_SHAPE, -0.2),
        Offset(FACES, 0.1),  # a dilation buries the shared face
        Shell(Circle(0.0, 0.0, 1.0), 0.2),
        Slab(Box(0.0, 0.0, 1.0, 0.8), 0.2),
        ComplementNode(APART),
        TagNode(L_SHAPE, 3),
        MidSurfaceNode(Circle(0.0, 0.0, 1.0), Circle(0.0, 0.0, 0.8)),
    ],
)
def test_a_boundary_record_has_no_zero_off_the_boundary(node):
    record = distance_record(node)
    assert record.zero_set == "boundary" and record.zero_set_is_boundary
    pts = _zero_points(node)
    assert len(pts) > 100
    assert not _not_on_boundary(node, pts).any()


def test_union_of_solids_sharing_a_face_is_a_superset():
    # Case 4: phi = 0 along the shared face, inside the solid.
    assert distance_record(FACES).zero_set == "superset"
    face = np.column_stack([np.zeros(9), np.linspace(-0.4, 0.4, 9)])
    assert np.all(_phi(FACES, face) == 0.0)
    assert _not_on_boundary(FACES, face).all()


def test_inward_offset_of_a_union_splits_it():
    # Case 2: eroding by 0.1 leaves phi = +0.1 on the face, so the solid falls in two,
    # though the box [-1, 1] x [-0.5, 0.5] eroded by 0.1 is one solid.
    eroded = Offset(FACES, -0.1)
    assert distance_record(eroded).zero_set == "superset"
    assert _phi(eroded, np.array([[0.0, 0.0]]))[0] == pytest.approx(0.1)
    assert _phi(Offset(Box(0.0, 0.0, 1.0, 0.5), -0.1), np.array([[0.0, 0.0]]))[0] == pytest.approx(-0.4)


def test_outward_offset_of_an_intersection_has_a_false_minimum():
    # Case 3: the intersection is empty, yet phi has a minimum of 0.1 at the origin; its
    # offset by 0.1 has a zero set of one point with no solid around it.
    assert distance_record(DISJOINT).zero_set == "boundary"
    dilated = Offset(DISJOINT, 0.1)
    assert distance_record(dilated).zero_set == "superset"
    origin = np.array([[0.0, 0.0]])
    assert _phi(dilated, origin)[0] == pytest.approx(0.0, abs=1e-15)
    assert _not_on_boundary(dilated, origin).all()


def test_difference_with_a_false_extremum():
    # Case 1: a cutter that swallows the base leaves an empty set whose phi has a ring of
    # minima at 0.25; the true distance to an empty set has none. Offsetting by the
    # minimum gives a circle of zeros with no solid.
    assert distance_record(SWALLOWED).sides == "inside"
    ring = 0.75 * np.column_stack([np.cos(np.linspace(0, 6, 7)), np.sin(np.linspace(0, 6, 7))])
    assert np.allclose(_phi(SWALLOWED, ring), 0.25)
    dilated = Offset(SWALLOWED, 0.25)
    assert distance_record(dilated).zero_set == "superset"
    assert _not_on_boundary(dilated, ring).all()


def test_superset_survives_every_combinator_and_erosion():
    for node in (
        Offset(FACES, -0.05),
        Shell(FACES, 0.1),
        Slab(FACES, 0.1),
        LawOffsetNode(FACES, lambda z: 0.0 * z + 0.05),
        FieldOffsetNode(FACES, lambda p: 0.05 + 0.0 * p[:, 0]),
        Intersect(FACES, Circle(0.0, 0.0, 2.0)),
        Subtract(Circle(0.0, 0.0, 2.0), FACES),
        ComplementNode(FACES),
        TagNode(FACES, 1),
        MidSurfaceNode(FACES, Offset(Box(0.0, 0.0, 1.0, 0.5), -0.1)),
    ):
        assert distance_record(node).zero_set == "superset", node


def test_priority_union_of_tiling_regions_is_a_superset():
    tiled = PriorityUnionNode((Box(-0.5, 0.0, 0.5, 0.5), Box(0.5, 0.0, 0.5, 0.5)), (1, 2))
    assert distance_record(tiled).zero_set == "superset"
    apart = PriorityUnionNode((Box(-1.0, 0.0, 0.4, 0.4), Box(1.0, 0.0, 0.4, 0.4)), (1, 2))
    assert distance_record(apart).zero_set == "boundary"


def test_opaque_leaves_are_unknown_until_declared():
    leaf = CallableField("disc", lambda x, y: np.hypot(x, y) - 1.0)
    assert distance_record(leaf).zero_set == "unknown"
    assert distance_record(Union(leaf, Circle(3.0, 0.0, 0.5))).zero_set == "unknown"
    declare_distance(leaf, "both")
    assert distance_record(leaf).zero_set == "boundary"
    other = declare_distance(CallableField("faces", lambda x, y: x * 0.0), "none", 1.0, zero_set="superset")
    assert distance_record(other).zero_set == "superset"


def test_record_validates_zero_set():
    with pytest.raises(ValueError):
        DistanceRecord("both", 1.0, "sometimes")
