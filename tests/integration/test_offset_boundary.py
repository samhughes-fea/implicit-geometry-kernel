"""Clipped rings of a polygon and its offsets as true arcs and straight cuts (R7.20)."""

from __future__ import annotations

import numpy as np

from implicit_geometry_kernel.integration.boundary.green import SecondMomentTensor, raw_moments
from implicit_geometry_kernel.integration.boundary.offset_boundary import BoundaryTagger, polygon_path

R, D, N = 1.0, 0.1, 64


def _circle(radius: float, n: int = N) -> np.ndarray:
    a = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    return radius * np.column_stack([np.cos(a), np.sin(a)])


def _on_chord(ring: np.ndarray, angle: float) -> np.ndarray:
    """The point of the polygon ``ring`` (a regular polygon about the origin) at ``angle``."""
    n = len(ring)
    k = int(np.floor(angle / (2.0 * np.pi / n))) % n
    a, b = ring[k], ring[(k + 1) % n]
    d = np.array([np.cos(angle), np.sin(angle)])
    # a + t (b - a) parallel to d
    m = np.column_stack([b - a, -d])
    t, _ = np.linalg.solve(m, -a)
    return a + t * (b - a)


def _sector(outer: np.ndarray, inner: np.ndarray, a0: float, a1: float) -> np.ndarray:
    """Annular sector of the polygons between angles ``a0`` < ``a1`` (anticlockwise ring)."""
    step = 2.0 * np.pi / len(outer)
    ks = [k for k in range(len(outer)) if a0 < k * step < a1]
    out = [_on_chord(outer, a0)] + [outer[k] for k in ks] + [_on_chord(outer, a1)]
    inn = [_on_chord(inner, a1)] + [inner[k] for k in ks[::-1]] + [_on_chord(inner, a0)]
    return np.array(out + inn)


def test_sector_of_annulus_integrates_the_circles_not_the_chords():
    outer, inner = _circle(R), _circle(R - D)
    tagger = BoundaryTagger(outer, {D: [inner]})
    a0, a1 = 0.3, 2.0  # cuts fall between vertices
    ring = _sector(outer, inner, a0, a1)
    path = tagger.path(ring)
    assert path.arcs >= 2 * 15
    exact = 0.5 * (a1 - a0) * (R**2 - (R - D) ** 2)
    green = raw_moments(path)[0]
    shoelace = raw_moments(polygon_path(ring))[0]
    # the cut ends move onto the spline along the chord (an O(h^2) shift of the
    # cut, not of the curve), so the sector is not exact to round-off
    assert abs(green / exact - 1.0) < 5e-6
    assert abs(shoelace / exact - 1.0) > 100.0 * abs(green / exact - 1.0)


def test_second_moments_and_rotation_of_the_annulus_sector():
    outer, inner = _circle(R), _circle(R - D)
    tagger = BoundaryTagger(outer, {D: [inner]})
    a0, a1 = 0.0, np.pi  # cuts on vertices
    ring = _sector(outer, inner, a0 - 1e-15, a1)
    t = SecondMomentTensor.from_raw(raw_moments(tagger.path(ring)))
    ro, ri = R, R - D
    sxx = (ro**4 - ri**4) / 4.0 * (a1 - a0) / 2.0  # int y^2 dA over a half annulus = int x^2 dA
    area = 0.5 * np.pi * (ro**2 - ri**2)
    cy = (2.0 / 3.0) * (ro**3 - ri**3) / area
    assert abs(t.area / area - 1.0) < 1e-6
    assert abs(t.centroid[1] / cy - 1.0) < 1e-6
    assert abs(t.Iyy / sxx - 1.0) < 1e-6
    turned = SecondMomentTensor.from_raw(raw_moments(tagger.path(ring, rotation=0.4)))
    c, s = np.cos(0.4), np.sin(0.4)
    q = np.array([[c, -s], [s, c]])
    np.testing.assert_allclose(turned.matrix, q @ t.matrix @ q.T, atol=1e-12)


def test_points_on_no_source_and_cuts_stay_straight():
    outer = _circle(R)
    tagger = BoundaryTagger(outer)
    square = np.array([[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]])
    path = tagger.path(square)
    assert path.arcs == 0
    assert abs(raw_moments(path)[0] - 1.0) < 1e-14
