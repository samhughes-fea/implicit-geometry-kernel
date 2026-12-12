"""Design derivatives of the blade field (decision 0045, plan CR15)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe, with_parameter


@pytest.fixture(scope="module")
def blade():
    st = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
          Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                        pitch_axis=0.3, trailing_edge="pinch")
    return geo, BladeField(geo)


@pytest.mark.parametrize("parameter", ["chord[1]", "twist[0]", "skin_thickness"])
def test_chained_derivatives_equal_finite_differences_of_rebuilt_blades(blade, parameter):
    geo, field = blade
    d = field.derivative(parameter)
    got = d.jet(1.3)
    h = 1e-3 * (abs(d.value) or 1.0)
    base = probe(field, 1.3).integrals()
    plus = probe(BladeField(with_parameter(geo, parameter, d.value + h)), 1.3).integrals()
    minus = probe(BladeField(with_parameter(geo, parameter, d.value - h)), 1.3).integrals()
    for key in ("area", "ixx", "iyy"):
        fd = (getattr(plus, key) - getattr(minus, key)) / (2 * h)
        # Rotation keeps the area, so its derivative is noise: compare against
        # the size of the quantity, not only against the derivative itself.
        scale = abs(getattr(base, key)) * 1e-4
        assert got[key] == pytest.approx(fd, rel=2e-3, abs=scale), key


def test_a_point_derivative_is_in_the_section_plane(blade):
    _, field = blade
    d = field.derivative("chord[1]")
    name = field.run_names(2.0)[0]
    dX = d.point(name, [0.2, 0.5], 2.0)
    assert np.all(dX[:, 2] == 0.0) and np.abs(dX[:, :2]).max() > 0.0


def test_jet_covariance_is_the_jacobian_sandwich(blade):
    _, field = blade
    params = ["chord[1]", "skin_thickness"]
    std = np.array([0.01, 0.0002])
    cov = field.jet_covariance(1.3, params, std**2)
    assert cov.shape == (6, 6)
    np.testing.assert_allclose(cov, cov.T)
    d = [field.derivative(p).jet(1.3)["area"] for p in params]
    assert cov[0, 0] == pytest.approx(sum((di * si) ** 2 for di, si in zip(d, std)), rel=1e-9)
