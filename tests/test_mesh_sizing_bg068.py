"""Regression tests for BG-068 and BG-069: the shell mesh follows h on a smooth loft.

Each skin region took the sagitta edge of its sharpest point (a nose, or the
trailing-edge corner of the mid ring) along its whole length, so one corner
set the count of a whole panel whatever ``h`` was. The region count and the
node spacing now follow :func:`graded_edge`, the rule the partition mesher uses.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.topology.sizing import (
    GRADING,
    edge_measure,
    graded_edge,
)
from implicit_geometry_kernel.mesh.shell import shell_mesh

# The ruled-strip mesher is deprecated in 0.9.7; remove these with it in 0.9.8.
pytestmark = pytest.mark.filterwarnings("ignore:the ruled-strip shell mesher:DeprecationWarning")


def _geo():
    af = Airfoil.naca4("2418")
    stations = [Station(z=0.0, chord=1.5, airfoil=af, twist=8.0), Station(z=3.0, chord=1.0, airfoil=af, twist=0.0)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.012,
                         shear_web_thickness=0.006, pitch_axis=0.3)


GEO = _geo()


def _corner(length=1.0, n=401):
    """An open run along x that turns 90 degrees at its far end."""
    a = np.column_stack([np.linspace(0.0, length, n), np.zeros(n)])
    b = np.column_stack([np.full(40, length), np.linspace(0.0, 0.1, 41)[1:]])
    return np.vstack([a, b])


def test_graded_edge_is_short_only_near_the_corner():
    pts = _corner()
    edge = graded_edge(pts, 1.0, 1.0)
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    corner = int(np.argmin(edge))
    assert abs(s[corner] - 1.0) < 0.05
    assert edge[corner] < 0.1
    # Away from the corner the edge grows at no more than GRADING per metre.
    assert np.all(np.abs(np.diff(edge)) <= GRADING * seg + 1e-12)
    assert edge[0] > 5.0 * edge[corner]


def test_edge_measure_counts_fewer_edges_than_the_sharpest_edge_over_the_whole_run():
    pts = _corner()
    s_total = float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1)))
    w = edge_measure(pts, 1.0, 1.0)
    uniform = s_total / float(np.min(graded_edge(pts, 1.0, 1.0)))
    assert 0.0 < w[-1] < 0.5 * uniform


@pytest.fixture(scope="module")
def ruled():
    return shell_mesh(GEO, h=0.5, method="ruled")


def test_ruled_and_partition_skin_rings_are_alike_bg068(ruled):
    """Both meshers grade by the same rule, so their skin rings have similar counts."""
    part = shell_mesh(GEO, h=0.5, method="partition")

    def per_bay(m):
        zs = np.unique(np.round(m.nodes[:, 2], 9))
        skin = sum(1 for s in m.surface if s == "skin")
        return skin / (len(zs) - 1)

    assert per_bay(ruled) <= 1.25 * per_bay(part)



def _sampled(n):
    """The linear taper of :func:`_geo` given by ``n`` defining stations: the same loft."""
    af = Airfoil.naca4("2418")
    zs = np.linspace(0.0, 3.0, n)
    stations = [Station(z=float(z), chord=1.5 - 0.5 * z / 3.0, airfoil=af, twist=8.0 * (1.0 - z / 3.0)) for z in zs]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.012,
                         shear_web_thickness=0.006, pitch_axis=0.3, span_interp="linear")


@pytest.mark.parametrize("method", ["ruled", "partition"])
def test_plain_defining_stations_are_not_mesh_anchors_bg069(method):
    """Sampling the same loft at 31 stations gives the mesh stations of 2 (BG-069)."""
    coarse = shell_mesh(_sampled(2), h=0.5, method=method)
    dense = shell_mesh(_sampled(31), h=0.5, method=method)
    assert len(dense.stations) == len(coarse.stations)
    assert np.allclose(dense.stations, coarse.stations, atol=1e-9)
