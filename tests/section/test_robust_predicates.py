"""Robust orientation predicate (decision 0048, plan row RB1).

The sign of every combinatorial decision must be exact for any input of doubles.
The reference is the determinant in rational arithmetic.
"""

from __future__ import annotations

import math
import random
from fractions import Fraction

import numpy as np
import pytest

from implicit_geometry_kernel.geos import orientation, segments_cross
from implicit_geometry_kernel.geos.geom import _point_in_ring
from implicit_geometry_kernel.mesh.fill.delaunay import _segments_cross
from implicit_geometry_kernel.section.cells.builders import _segments_meet


def _reference(a, b, c) -> int:
    det = (Fraction(a[0]) - Fraction(c[0])) * (Fraction(b[1]) - Fraction(c[1])) - (
        Fraction(a[1]) - Fraction(c[1])
    ) * (Fraction(b[0]) - Fraction(c[0]))
    return (det > 0) - (det < 0)


def _naive(a, b, c) -> int:
    det = (a[0] - c[0]) * (b[1] - c[1]) - (a[1] - c[1]) * (b[0] - c[0])
    return (det > 0.0) - (det < 0.0)


def test_near_collinear_grid_is_exact_where_floating_point_is_not():
    # Shewchuk's classic: points a few ulps from the line y = x.
    a, b = (12.0, 12.0), (24.0, 24.0)
    wrong_naive = 0
    for i in range(64):
        for j in range(64):
            c = (0.5 + i * 2.0**-53, 0.5 + j * 2.0**-53)
            assert orientation(a, b, c) == _reference(a, b, c)
            wrong_naive += _naive(a, b, c) != _reference(a, b, c)
    assert wrong_naive > 0  # the grid does exercise the exact path


def test_random_and_extreme_inputs_match_rational_arithmetic():
    rng = random.Random(48)
    specials = [0.0, 1.0, -1.0, 1e-310, -1e-300, 1e300, -1e300, 2.0**-1074]
    for _ in range(20000):
        pts = [
            tuple(rng.uniform(-1.0, 1.0) if rng.random() < 0.6 else rng.choice(specials) for _ in range(2))
            for _ in range(3)
        ]
        assert orientation(*pts) == _reference(*pts), pts


def test_signs_and_symmetries():
    a, b, c = (0.0, 0.0), (1.0, 0.0), (0.0, 1.0)
    assert orientation(a, b, c) == 1
    assert orientation(a, c, b) == -1
    assert orientation(a, b, (2.0, 0.0)) == 0
    assert orientation(b, c, a) == orientation(a, b, c)  # cyclic


def test_non_finite_coordinates_raise():
    with pytest.raises(ValueError):
        orientation((0.0, 0.0), (1.0, math.nan), (0.0, 1.0))
    with pytest.raises(ValueError):
        orientation((0.0, 0.0), (1.0, 0.0), (math.inf, 1.0))


def test_crossing_and_touching_segments():
    assert segments_cross((0, 0), (1, 1), (0, 1), (1, 0))
    assert not segments_cross((0, 0), (1, 1), (1, 1), (2, 0))  # shared end
    assert not segments_cross((0, 0), (2, 0), (1, 0), (3, 0))  # collinear overlap
    assert _segments_meet((0, 0), (1, 1), (1, 1), (2, 0))  # closed: touching counts
    assert _segments_meet((0, 0), (2, 0), (1, 0), (3, 0))
    assert not _segments_meet((0, 0), (1, 0), (0, 1e-300), (1, 1e-300))
    pts = np.array([[0.0, 0.0], [1.0, 1.0], [0.0, 1.0], [1.0, 0.0]])
    assert _segments_cross(pts, 0, 1, 2, 3)


def test_touch_a_few_ulps_away_is_decided_exactly():
    # b0 lies a few ulps off segment a: floating point calls it on the line.
    a0, a1 = (0.1, 0.1), (0.7, 0.7)
    b0 = (0.3, np.nextafter(0.3, 1.0))
    b1 = (0.3, 1.0)
    assert orientation(a0, a1, b0) == _reference(a0, a1, b0)
    assert _segments_meet(a0, a1, b0, b1) == (_reference(a0, a1, b0) == 0)


def test_point_in_ring_uses_exact_signs():
    ring = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    assert _point_in_ring(0.5, 0.5, ring)
    assert not _point_in_ring(1.5, 0.5, ring)
    # A slanted edge and points one ulp either side of it.
    tri = np.array([[0.0, 0.0], [3.0, 1.0], [0.0, 1.0]])
    y = 1.0 / 3.0
    x_on = 1.0  # on the line x = 3 y as far as doubles allow
    for x in (np.nextafter(x_on, 0.0), np.nextafter(x_on, 2.0)):
        inside = _reference((0.0, 0.0), (3.0, 1.0), (x, y)) > 0
        assert _point_in_ring(x, y, tri) == inside


# --- compiled predicates (plan RB2) ---------------------------------------------------

from implicit_geometry_kernel.geos.predicates import incircle, orient2d  # noqa: E402
from implicit_geometry_kernel.mesh.fill.delaunay import _bowyer_watson_numba  # noqa: E402


def _incircle_reference(a, b, c, p) -> int:
    ax, ay = Fraction(a[0]) - Fraction(p[0]), Fraction(a[1]) - Fraction(p[1])
    bx, by = Fraction(b[0]) - Fraction(p[0]), Fraction(b[1]) - Fraction(p[1])
    cx, cy = Fraction(c[0]) - Fraction(p[0]), Fraction(c[1]) - Fraction(p[1])
    det = (
        (ax * ax + ay * ay) * (bx * cy - cx * by)
        + (bx * bx + by * by) * (cx * ay - ax * cy)
        + (cx * cx + cy * cy) * (ax * by - bx * ay)
    )
    return (det > 0) - (det < 0)


def test_compiled_orientation_matches_the_python_one():
    a, b = (12.0, 12.0), (24.0, 24.0)
    for i in range(32):
        for j in range(32):
            c = (0.5 + i * 2.0**-53, 0.5 + j * 2.0**-53)
            assert orient2d(*a, *b, *c) == _reference(a, b, c)
    rng = random.Random(7)
    for _ in range(5000):
        pts = [(rng.uniform(-1, 1), rng.choice([rng.uniform(-1, 1), 0.0, 0.5])) for _ in range(3)]
        assert orient2d(*pts[0], *pts[1], *pts[2]) == _reference(*pts)


def test_incircle_is_exact_near_cocircular():
    rng = random.Random(8)
    wrong_naive = 0
    for _ in range(5000):
        t = [rng.uniform(0.0, 2.0 * math.pi) for _ in range(4)]
        pts = [(math.cos(x), math.sin(x)) for x in t]
        p = (pts[3][0] + rng.choice([-1, 0, 1]) * 2.0**-52, pts[3][1])
        ref = _incircle_reference(pts[0], pts[1], pts[2], p)
        assert incircle(*pts[0], *pts[1], *pts[2], *p) == ref
    for _ in range(2000):  # squares: exactly cocircular
        s, x0, y0 = rng.uniform(0.1, 3.0), rng.uniform(-5, 5), rng.uniform(-5, 5)
        sq = [(x0, y0), (x0 + s, y0), (x0 + s, y0 + s), (x0, y0 + s)]
        ref = _incircle_reference(*sq)
        assert incircle(*sq[0], *sq[1], *sq[2], *sq[3]) == ref
        adx, ady = sq[0][0] - sq[3][0], sq[0][1] - sq[3][1]
        bdx, bdy = sq[1][0] - sq[3][0], sq[1][1] - sq[3][1]
        cdx, cdy = sq[2][0] - sq[3][0], sq[2][1] - sq[3][1]
        naive = ((adx * adx + ady * ady) * (bdx * cdy - cdx * bdy) + (bdx * bdx + bdy * bdy)
                 * (cdx * ady - adx * cdy) + (cdx * cdx + cdy * cdy) * (adx * bdy - bdx * ady))
        wrong_naive += ((naive > 0) - (naive < 0)) != ref
    assert wrong_naive > 0


def test_bowyer_watson_on_a_cocircular_lattice_is_delaunay_and_tiles():
    xs, ys = np.meshgrid(np.linspace(0.1, 0.9, 9), np.linspace(0.3, 1.1, 9))
    pts = np.column_stack([xs.ravel(), ys.ravel()])
    tris = _bowyer_watson_numba(pts)
    area = 0.0
    for a, b, c in tris:
        assert orient2d(*pts[a], *pts[b], *pts[c]) > 0
        area += 0.5 * float((pts[b, 0] - pts[a, 0]) * (pts[c, 1] - pts[a, 1])
                            - (pts[b, 1] - pts[a, 1]) * (pts[c, 0] - pts[a, 0]))
    assert area == pytest.approx(0.8 * 0.8, rel=1e-12)  # the convex hull, no gap or overlap
    for a, b, c in tris:  # empty circumcircles: no point strictly inside any triangle's circle
        for q in range(len(pts)):
            if q not in (a, b, c):
                assert incircle(*pts[a], *pts[b], *pts[c], *pts[q]) <= 0
