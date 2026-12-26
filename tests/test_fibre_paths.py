"""Geodesic and fixed-angle fibre paths on partition patches (plan W7, R8.24, R8.25)."""

from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import fixed_angle_path, geodesic_path
from implicit_geometry_kernel.blade.patch import PartitionPatch

LE = "skin_suction_surface:leading_edge"


def _blade(tip_chord):
    foil = Airfoil.ellipse(1.0)
    stations = [Station(0.0, 1.0, foil, pitch_axis=0.5), Station(4.0, tip_chord, foil, pitch_axis=0.5)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.5)


@pytest.fixture(scope="module")
def cylinder():
    return PartitionPatch(_blade(1.0), LE, np.linspace(0.0, 4.0, 9))


@pytest.fixture(scope="module")
def cone():
    return PartitionPatch(_blade(0.5), LE, np.linspace(0.0, 4.0, 9))


@pytest.mark.parametrize("angle", [10.0, -10.0])
def test_a_geodesic_on_a_cylinder_is_a_helix(cylinder, angle):
    g = geodesic_path(cylinder, 0.5, 0.2, angle)
    assert g.kind == "geodesic" and len(g.s) > 50
    a = np.radians(angle)
    assert g.z - g.z[0] == pytest.approx(g.s * np.cos(a), abs=2e-5)
    assert np.degrees(g.angle) == pytest.approx(np.full(len(g.s), angle), abs=1e-2)  # R8.12: integrated path
    assert np.max(np.abs(g.geodesic_curvature[2:-2])) < 1e-4
    # the tangent stays a unit vector in the tangent plane
    assert np.linalg.norm(g.tangent, axis=1) == pytest.approx(np.ones(len(g.s)))


def test_a_fixed_angle_path_on_a_cylinder_is_the_same_helix(cylinder):
    f = fixed_angle_path(cylinder, 0.5, 0.2, 10.0)
    g = geodesic_path(cylinder, 0.5, 0.2, 10.0)
    n = min(len(f.s), len(g.s))
    assert f.points[:n] == pytest.approx(g.points[:n], abs=5e-5)
    assert np.max(np.abs(f.geodesic_curvature[2:-2])) < 1e-4


def test_on_a_taper_the_ply_angle_needs_steering_and_the_geodesic_drifts(cone):
    f = fixed_angle_path(cone, 0.5, 0.2, 10.0)
    g = geodesic_path(cone, 0.5, 0.2, 10.0)
    assert np.degrees(f.angle) == pytest.approx(np.full(len(f.s), 10.0), abs=1e-2)  # R8.12: integrated path
    assert np.max(np.abs(f.geodesic_curvature[2:-2])) > 1e-2
    assert np.max(np.abs(g.geodesic_curvature[2:-2])) < 1e-3
    assert abs(np.degrees(g.angle[-1] - g.angle[0])) > 0.2


def test_paths_stop_at_the_patch_edge_or_length(cylinder):
    g = geodesic_path(cylinder, 0.5, 0.2, 10.0, max_length=0.3)
    assert g.s[-1] <= 0.3 + 1e-9
    assert np.all((g.t >= 0.0) & (g.t <= 1.0) & (g.z >= 0.0) & (g.z <= 4.0))
    with pytest.raises(ValueError):
        geodesic_path(cylinder, 1.5, 0.2, 10.0)


def _interior(path):
    """Samples away from the partition ends, where the patch's end curvature is a fit (R8.8)."""
    return (path.t > 0.15) & (path.t < 0.85)


@pytest.mark.parametrize("angle", [10.0, -10.0, 40.0])
def test_a_helix_on_a_cylinder_has_the_darboux_frame_of_a_helix(cylinder, angle):
    """kappa_g = 0, kappa_n = sin^2(a) / R and tau_g = sin(a) cos(a) / R (R8.30)."""
    g = geodesic_path(cylinder, 0.5, 0.2, angle)
    a, r = np.radians(angle), 0.5 - 0.002
    k = _interior(g)
    assert np.max(np.abs(g.geodesic_curvature)) < 1e-12  # analytic: the geodesic equation makes it vanish
    assert g.normal_curvature[k] == pytest.approx(np.full(k.sum(), np.sin(a) ** 2 / r), rel=1e-2)  # R8.8: patch fit
    assert g.geodesic_torsion[k] == pytest.approx(np.full(k.sum(), np.sin(a) * np.cos(a) / r), rel=1e-2)  # R8.8: patch fit


def test_the_darboux_frame_is_consistent_on_a_taper(cone):
    """Euler's formula exactly; kappa_g, |T'| and n' . (n x T) against differences of the samples."""
    f = fixed_angle_path(cone, 0.5, 0.2, 10.0)
    st = cone.tensors(f.t, f.z)
    assert f.normal_curvature == pytest.approx(st.normal_curvature(f.tangent), abs=1e-12)
    n = np.cross(st.x_t, st.x_z)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    dt = np.gradient(f.tangent, f.s, axis=0, edge_order=2)
    dn = np.gradient(n, f.s, axis=0, edge_order=2)
    inner = slice(2, -2)
    kg_fd = np.einsum("ij,ij->i", dt, np.cross(n, f.tangent))
    assert f.geodesic_curvature[inner] == pytest.approx(kg_fd[inner], abs=1e-5)
    curvature = np.hypot(f.geodesic_curvature, f.normal_curvature)
    assert curvature[inner] == pytest.approx(np.linalg.norm(dt, axis=1)[inner], abs=1e-5)
    tau_fd = -np.einsum("ij,ij->i", dn, np.cross(n, f.tangent))
    assert f.geodesic_torsion[inner] == pytest.approx(tau_fd[inner], abs=1e-4)  # R13.4: central differences of n


class _Sheet:
    """A one-run section whose edge runs along ``x = sweep * max(z - 1, 0)``, ``y = fold * max(z - 1, 0)``."""

    span_interp = "linear"

    def __init__(self, sweep, fold):
        self.sweep, self.fold = sweep, fold

    def section_at(self, z):
        past = max(z - 1.0, 0.0)
        pts = np.column_stack([self.sweep * past + np.linspace(0.0, 1.0, 9), np.full(9, self.fold * past)])
        graph = SimpleNamespace(loop=(SimpleNamespace(name="sheet", points=pts),), webs=())
        return SimpleNamespace(shell_graph=lambda: graph)


@pytest.mark.parametrize("start", [(0.4, 0.0, 10.0), (0.4, 0.0, -10.0), (0.5, 2.0, 190.0), (0.5, 1.0, 170.0)])
def test_a_geodesic_on_a_flat_sheet_is_straight_where_its_edges_kink(start):
    # BG-152: a ruled patch's x_z jumps at a station; keeping (t', z') there turned the path by 17 degrees
    patch = PartitionPatch(_Sheet(0.3, 0.0), "sheet", [0.0, 1.0, 2.0])
    g = geodesic_path(patch, *start)
    assert g.z.min() < 1.0 or g.z.max() > 1.0
    line = g.points - g.points[0]
    assert np.linalg.norm(np.cross(line, g.tangent[0]), axis=1) == pytest.approx(np.zeros(len(g.s)), abs=1e-12)
    assert np.degrees(g.angle) == pytest.approx(np.full(len(g.s), g.angle[0] * 180.0 / np.pi), abs=1e-9)


def test_a_geodesic_crosses_a_fold_along_a_station_as_on_the_unfolded_sheet():
    patch = PartitionPatch(_Sheet(0.3, 0.5), "sheet", [0.0, 1.0, 2.0])
    g = geodesic_path(patch, 0.4, 0.0, 10.0)
    assert g.z[-1] > 1.2
    # the fold runs along x: unfolded, the path is straight, so its component along x never changes
    assert g.tangent[:, 0] == pytest.approx(np.full(len(g.s), g.tangent[0, 0]), abs=1e-12)
    assert np.linalg.norm(np.diff(g.points, axis=0), axis=1).sum() == pytest.approx(g.s[-1])
