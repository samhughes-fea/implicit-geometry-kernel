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


# Plan CR9: sensitivities of the jet on either plane, per run point and per solid region.


def test_run_and_vertex_derivatives_are_always_given(blade):
    _, field = blade
    for p in ("chord[1]", "skin_thickness"):
        d = field.derivative(p).jet(1.3)
        jet = probe(field, 1.3)
        assert set(d["runs"]) == set(jet.runs)
        for name, run in jet.runs.items():
            assert d["runs"][name].shape == run.points.shape and np.isfinite(d["runs"][name]).all()
        assert d["points"] is not None and d["points"].shape == np.asarray(jet.mid_surface().points).shape
        assert np.isfinite(d["points"]).mean() > 0.9


@pytest.mark.parametrize("parameter", ["chord[1]", "skin_thickness"])
def test_region_derivatives_add_up_and_equal_rebuilt_blades(blade, parameter):
    geo, field = blade
    d = field.derivative(parameter)
    got = d.jet(1.3)["regions"]
    h = 1e-3 * (abs(d.value) or 1.0)
    plus = {r.name: r for r in probe(BladeField(with_parameter(geo, parameter, d.value + h)), 1.3).regions()}
    minus = {r.name: r for r in probe(BladeField(with_parameter(geo, parameter, d.value - h)), 1.3).regions()}
    base = {r.name: r for r in probe(field, 1.3).regions()}
    total = sum(base[n].area for n in base)
    fd_total = sum(plus[n].area - minus[n].area for n in base) / (2 * h)
    assert sum(g["area"] for g in got.values()) == pytest.approx(fd_total, rel=2e-3, abs=total * 1e-4)
    for name, r in base.items():
        if r.area < 0.05 * total:
            continue
        fd = (plus[name].area - minus[name].area) / (2 * h)
        assert got[name]["area"] == pytest.approx(fd, rel=2e-3, abs=r.area * 1e-4), name
        fd = (plus[name].iyy - minus[name].iyy) / (2 * h)
        assert got[name]["iyy"] == pytest.approx(fd, rel=2e-3, abs=r.iyy * 1e-4), name


def test_the_two_planes_agree_on_a_straight_axis(blade):
    _, field = blade
    d = field.derivative("chord[1]")
    z, n = d.jet(1.3), d.jet(1.3, plane="normal")
    for key in ("area", "ixx", "iyy", "ixy"):
        assert n[key] == pytest.approx(z[key], rel=1e-6, abs=1e-12), key
    for name in z["regions"]:
        assert n["regions"][name]["area"] == pytest.approx(z["regions"][name]["area"], rel=1e-6, abs=1e-12)
    for name in z["runs"]:
        np.testing.assert_allclose(n["runs"][name], z["runs"][name], atol=1e-9)


def test_region_covariance_is_the_jacobian_sandwich(blade):
    _, field = blade
    params = ["chord[1]", "skin_thickness"]
    std = np.array([0.01, 0.0002])
    keys, cov = field.region_covariance(1.3, params, std**2)
    assert cov.shape == (len(keys), len(keys))
    np.testing.assert_allclose(cov, cov.T)
    name = keys[0][0]
    k = keys.index((name, "area"))
    d = [field.derivative(p).jet(1.3)["regions"][name]["area"] for p in params]
    assert cov[k, k] == pytest.approx(sum((di * si) ** 2 for di, si in zip(d, std)), rel=1e-9)
