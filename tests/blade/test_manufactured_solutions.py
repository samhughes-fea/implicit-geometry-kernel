"""Manufactured solutions for the blade field, its probe and its inverse map (G6, plan RR6).

A self-similar blade has a field known in closed form. One aerofoil, the pitch axis at
the same chord fraction, a straight axis, no twist, and every wall gauge proportional
to the chord: the section at ``z`` is the root section scaled by ``k(z) = c(z) / c(0)``
about the pitch axis, with the chord linear in ``z``. So, exactly,

* every run point is ``X(t, z) = k(z) X(t, 0)`` in the section plane;
* its span rate is ``k'(z) / k(z)`` times its plane coordinates;
* thin-wall area scales as ``k**2``, the centroid as ``k`` and second moments as ``k**4``;
* moving the tip station by ``d`` along x moves every point by ``d z / L``, rigidly,
  so ``dX/d offset_x[tip] = (z / L, 0, 0)`` and the area and moments do not change;
* ``locate(X(t, z) + n N)`` returns ``(run, t, z, n)``.

The field, the jet and the inverse map have to reproduce these to round-off (or to the
solver tolerance where a Newton solve stands between), not just to their fidelity
tolerance: any interpolation that is not exact for a linear family shows up here.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe

C0, C1, L = 2.0, 1.0, 4.0
ZS = (0.7, 1.9, 3.3)


def chord(z):
    return C0 + (C1 - C0) * z / L


def scale(z):
    return chord(z) / C0


@pytest.fixture(scope="module")
def field():
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, C0, foil, pitch_axis=0.3), Station(L, C1, foil, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", lambda z: 0.004 * chord(z),
                        spar_cap_thickness=lambda z: 0.006 * chord(z),
                        shear_web_thickness=lambda z: 0.003 * chord(z),
                        pitch_axis=0.3, trailing_edge="pinch")
    return BladeField(geo)


def test_every_run_point_is_the_root_section_scaled(field):
    t = np.linspace(0.05, 0.95, 7)
    for name in field.run_names(1.0):
        root = field.point(name, t, 0.0)
        for z in ZS:
            expected = np.column_stack([root[:, :2] * scale(z), np.full(len(t), z)])
            np.testing.assert_allclose(field.point(name, t, z), expected, rtol=0, atol=1e-14)


@pytest.mark.parametrize("s", [0.9, 2.5])
def test_jet_rates_are_the_scaling_rate(field, s):
    jet = probe(field, s)
    rates = jet.rates()
    k_rate = (C1 - C0) / L / chord(jet.z)
    for name, run in jet.runs.items():
        np.testing.assert_allclose(rates.runs[name].total, run.points[:, :2] * k_rate, rtol=0, atol=1e-14)


@pytest.mark.parametrize("s", [0.9, 2.5])
def test_jet_integrals_scale_as_powers_of_the_chord(field, s):
    root = probe(field, 0.0).integrals()
    jet = probe(field, s)
    got, k = jet.integrals(), scale(jet.z)
    assert got.area == pytest.approx(root.area * k**2, rel=1e-13)
    assert got.centroid[0] == pytest.approx(root.centroid[0] * k, rel=1e-13)
    assert got.ixx == pytest.approx(root.ixx * k**4, rel=1e-13)
    assert got.iyy == pytest.approx(root.iyy * k**4, rel=1e-13)


@pytest.mark.parametrize("parameter, axis", [("offset_x[1]", 0), ("offset_y[1]", 1)])
def test_moving_the_tip_station_is_a_rigid_shear(field, parameter, axis):
    z = 2.2
    d = field.derivative(parameter)
    expected = np.zeros(3)
    expected[axis] = z / L
    for name in field.run_names(z):
        np.testing.assert_allclose(d.point(name, [0.2, 0.5, 0.8], z), np.tile(expected, (3, 1)), rtol=0, atol=1e-12)
    # The jet's derivative is a central difference of rebuilt blades (decision 0045) at
    # step 1e-4: exact for this linear family, so what is left is round-off over the
    # step, about 1e-16 / 1e-4 per metre.
    jet = d.jet(z)
    np.testing.assert_allclose(jet["points"], np.tile(expected[:2], (len(jet["points"]), 1)), rtol=0, atol=1e-9)
    assert jet["centroid"][axis] == pytest.approx(z / L, abs=1e-9)
    for key in ("area", "ixx", "iyy", "ixy"):
        assert abs(jet[key]) < 1e-11, key


def test_locate_returns_the_manufactured_parameters(field):
    z, t, n = 2.2, 0.37, 0.002
    names, points = [], []
    for name in field.run_names(z):
        X, xt, xz = field._tangents(name, t, z)
        N = np.cross(xt, xz)
        names.append(name)
        points.append(X + n * N / np.linalg.norm(N))
    loc = field.locate(np.array(points))
    assert list(loc.run) == names
    np.testing.assert_allclose(loc.t, t, rtol=0, atol=1e-9)  # Newton to the parameter tolerance
    np.testing.assert_allclose(loc.z, z, rtol=0, atol=1e-12)
    np.testing.assert_allclose(loc.n, n, rtol=0, atol=1e-15)
