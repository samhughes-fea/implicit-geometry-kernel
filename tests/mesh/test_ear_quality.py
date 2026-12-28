"""An ear of a face mesh is judged against what its corner allows (BG-228, R9.44)."""
from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.quality import ear_quality, linear_jacobian_quality
from tests.test_shell_topology import _09_geo


def _corner(angle_deg, long_edge):
    """An ear at node 0 with the given corner, and a quad beyond its third edge so that only node 0 is a corner of the face."""
    a = np.radians(angle_deg)
    p1, p2 = np.array([long_edge, 0.0, 0.0]), np.array([np.cos(a), np.sin(a), 0.0])
    out = (p1 + p2) / np.linalg.norm(p1 + p2)
    return np.array([[0.0, 0.0, 0.0], p1, p2, p1 + out, p2 + out])


FACE = [(0, 1, 2), (1, 3, 4, 2)]


@pytest.mark.parametrize("angle", [10.0, 60.0, 120.0])
def test_an_ear_with_equal_edges_is_as_good_as_its_corner_allows(angle):
    row = ear_quality(_corner(angle, 1.0), FACE)[0]
    assert row["ratio"] == pytest.approx(1.0, abs=1e-12)
    assert row["allowed"] == pytest.approx(row["scaled_jacobian"], abs=1e-12)
    assert row["edge_ratio"] == pytest.approx(1.0, abs=1e-12)


def test_a_sharp_corner_allows_less_than_a_triangles_own_corner_and_unequal_edges_show_in_the_ratio():
    sharp, fair = ear_quality(_corner(10.0, 1.0), FACE)[0], ear_quality(_corner(60.0, 1.0), FACE)[0]
    assert fair["allowed"] == pytest.approx(1.0, abs=1e-12) and sharp["allowed"] < 0.5
    uneven = ear_quality(_corner(10.0, 2.5), FACE)[0]
    assert uneven["node"] == 0 and uneven["angle"] == pytest.approx(10.0, abs=1e-9)
    assert uneven["edge_ratio"] == pytest.approx(2.5, abs=1e-12)
    assert uneven["allowed"] == pytest.approx(sharp["allowed"], abs=1e-12)
    assert uneven["ratio"] < 0.6 and uneven["scaled_jacobian"] == pytest.approx(uneven["ratio"] * uneven["allowed"], abs=1e-12)


def test_only_a_triangle_with_two_boundary_edges_is_an_ear():
    # A fan about node 0: its two end triangles are ears at the fan's ends, the middle one is none.
    nodes = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.9, 0.5, 0.0], [0.5, 0.9, 0.0], [0.0, 1.0, 0.0]])
    rows = ear_quality(nodes, [(0, 1, 2), (0, 2, 3), (0, 3, 4), (5, 6, 7, 8)][:3])
    assert rows["element"].tolist() == [0, 2] and rows["node"].tolist() == [1, 4]


def test_the_tip_closures_ear_at_a_sharp_trailing_edge_is_reported_with_its_corner():
    mesh = shell_mesh(_09_geo("2D-F-LC-0R"), h=0.2)
    tip = [i for i, s in enumerate(mesh.surface) if s == "tip_closure"]
    rows = ear_quality(mesh.nodes, [mesh.elements[i] for i in tip])
    assert len(rows) >= 1
    own = linear_jacobian_quality(np.asarray(mesh.nodes, float), [mesh.elements[tip[int(r["element"])]] for r in rows])
    assert rows["scaled_jacobian"] == pytest.approx(own["scaled_jacobian"], abs=1e-12)
    assert np.all(rows["ratio"] <= 1.0 + 1e-12) and np.all(rows["allowed"] <= 1.0 + 1e-12)
    sharpest = rows[int(np.argmin(rows["angle"]))]
    assert sharpest["angle"] < 60.0 and sharpest["allowed"] < 1.0
