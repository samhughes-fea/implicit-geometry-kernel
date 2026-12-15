"""Vectorised point-to-polyline distances match the per-point routine bit for bit."""

from __future__ import annotations

import numpy as np

from implicit_geometry_kernel.section.midlines.ring_geometry import (
    point_to_open_polyline_nearest,
    points_to_open_polyline_distances,
)


def test_points_to_open_polyline_distances_matches_per_point():
    rng = np.random.default_rng(7)
    s = np.linspace(0.0, 1.0, 57)
    line = np.c_[s, 0.1 * np.sin(6.0 * s)]
    pts = rng.uniform(-0.2, 1.2, size=(600, 2))
    want = np.array([point_to_open_polyline_nearest(p, line)[0] for p in pts])
    np.testing.assert_array_equal(points_to_open_polyline_distances(pts, line, chunk=64), want)


def test_points_to_open_polyline_distances_degenerate_line():
    d = points_to_open_polyline_distances(np.zeros((3, 2)), np.zeros((1, 2)))
    assert d.shape == (3,) and np.all(np.isinf(d))
