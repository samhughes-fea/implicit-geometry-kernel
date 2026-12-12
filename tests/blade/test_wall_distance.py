"""The 3D signed distance of the blade's walls from the field (plan CR11, decision 0041)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField


@pytest.fixture(scope="module")
def field():
    st = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
          Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(st, "2D-F-LC-0R", lambda z: 0.006 - 0.0005 * z, spar_cap_thickness=0.012,
                        shear_web_thickness=0.006, pitch_axis=0.3, trailing_edge="pinch")
    return BladeField(geo)


def test_the_faces_of_a_wall_are_its_zero_level(field):
    name, z = "skin_suction_surface:leading_edge", 1.7
    t = np.array([0.3, 0.5, 0.7])
    F = field.reference_frame(name, t, z)
    X = field.point(name, t, z)
    g = field.gauge(name, z)
    assert g == pytest.approx(0.006 - 0.0005 * z, rel=1e-9)
    for sign in (-1.0, 1.0):
        d = field.wall_distance(X + sign * 0.5 * g * F[:, 2], runs=[name])
        np.testing.assert_allclose(d, 0.0, atol=1e-7)
    np.testing.assert_allclose(field.wall_distance(X, runs=[name]), -0.5 * g, atol=1e-7)
    np.testing.assert_allclose(field.wall_distance(X + 0.02 * F[:, 2], runs=[name]), 0.02 - 0.5 * g, atol=1e-6)
