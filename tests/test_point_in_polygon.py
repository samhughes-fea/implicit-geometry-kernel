"""The kernel's one point-in-polygon test: even-odd with exact orientation signs (decision 0048)."""

import numpy as np

from implicit_geometry_kernel.geos import (
    Point,
    Polygon,
    orientation,
    orientations,
    point_in_ring,
    points_in_edges,
    points_in_ring,
)
from implicit_geometry_kernel.mesh.fill import points_in_ring as in_or_on_ring

RING = np.array([[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [2.0, 1.0], [0.0, 3.0]])  # a notch at the top


def test_inside_and_outside_of_a_concave_ring():
    pts = np.array([[1.0, 0.5], [2.0, 0.5], [2.0, 2.0], [3.9, 2.8], [-0.1, 1.0], [5.0, 1.0]])
    assert points_in_ring(RING, pts).tolist() == [True, True, False, True, False, False]
    assert point_in_ring(RING, (1.0, 0.5)) and not point_in_ring(RING, (2.0, 2.0))


def test_orientation_and_a_repeated_first_vertex_change_nothing():
    rng = np.random.default_rng(3)
    pts = rng.uniform(-1.0, 5.0, (400, 2))
    got = points_in_ring(RING, pts)
    assert np.array_equal(points_in_ring(RING[::-1], pts), got)
    assert np.array_equal(points_in_ring(np.vstack([RING, RING[:1]]), pts), got)
    shuffled = rng.permutation(len(RING))  # the edges of a ring in any order and direction
    start, end = RING[shuffled], np.roll(RING, -1, axis=0)[shuffled]
    flip = rng.random(len(RING)) < 0.5
    assert np.array_equal(points_in_edges(pts, np.where(flip[:, None], end, start), np.where(flip[:, None], start, end)), got)
    assert not points_in_ring(RING[:2], pts).any() and points_in_ring(RING, np.zeros((0, 2))).shape == (0,)


def test_a_point_a_rounding_error_from_an_edge_is_decided_exactly():
    """Points one unit in the last place either side of a slanted edge fall on their true sides."""
    a, b = np.array([0.1, 0.1]), np.array([0.7, 0.3])
    ring = np.array([a, b, [0.4, 0.9]])  # anticlockwise: inside is to the left of a -> b
    on = a + 0.5 * (b - a)
    above, below = np.array([on[0], np.nextafter(on[1], 1.0)]), np.array([on[0], np.nextafter(on[1], -1.0)])
    for p in (above, below):
        assert point_in_ring(ring, p) == (orientation(a, b, p) > 0)
    assert orientation(a, b, above) != orientation(a, b, below)


def test_the_array_signs_are_the_exact_predicate():
    rng = np.random.default_rng(5)
    a, b = rng.normal(size=(300, 2)), rng.normal(size=(300, 2))
    c = a + (b - a) * rng.uniform(size=(300, 1))  # collinear up to rounding
    got = orientations(a, b, c)
    assert all(got[i] == orientation(a[i], b[i], c[i]) for i in range(300))
    assert orientations([0.0, 0.0], [1.0, 0.0], [[0.5, 1.0], [0.5, -1.0], [2.0, 0.0]]).tolist() == [1, -1, 0]


def test_the_callers_share_it():
    poly = Polygon(RING)
    assert poly.contains(Point(1.0, 0.5)) and not poly.contains(Point(2.0, 2.0))
    # the rib fill also counts a point on the ring
    assert in_or_on_ring(RING, np.array([[1.0, 0.5], [2.0, 2.0], [2.0, 0.0]])).tolist() == [True, False, True]
    assert not point_in_ring(RING, (2.0, -1e-300))
