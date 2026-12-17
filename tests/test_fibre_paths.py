"""Geodesic and fixed-angle fibre paths on partition patches (plan W7, R8.24, R8.25)."""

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
