"""The inverse map of the blade field (plan CR13): X⁻¹(X(run, t, z) + n N) returns the parameters."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, reference_axis


@pytest.fixture(scope="module")
def field():
    st = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
          Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                        pitch_axis=0.3, trailing_edge="pinch")
    return BladeField(geo)


def _cases(field, n=24, seed=0):
    rng = np.random.default_rng(seed)
    names = field.run_names(1.0)
    out = []
    for _ in range(n):
        name = names[rng.integers(len(names))]
        t, z, off = float(rng.uniform(0.05, 0.95)), float(rng.uniform(0.2, 3.8)), float(rng.uniform(-3e-3, 3e-3))
        X, xt, xz = field._tangents(name, t, z)
        N = np.cross(xt, xz)
        out.append((name, t, z, off, X + off * N / np.linalg.norm(N)))
    return out


def test_locate_inverts_the_field(field):
    cases = _cases(field)
    loc = field.locate(np.array([c[4] for c in cases]))
    for (name, t, z, off, _), run, lt, lz, ln in zip(cases, loc.run, loc.t, loc.z, loc.n):
        assert run == name
        assert lt == pytest.approx(t, abs=1e-7) and lz == pytest.approx(z, abs=1e-7)
        assert ln == pytest.approx(off, abs=1e-9)
    np.testing.assert_allclose(loc.s, reference_axis(field.geo).arc_length(loc.z))


def test_a_point_on_the_field_is_its_own_foot(field):
    P = field.point(field.run_names(2.0)[0], [0.3, 0.6], 2.0)
    loc = field.locate(P)
    np.testing.assert_allclose(loc.foot, P, atol=1e-9)
    np.testing.assert_allclose(loc.distance, 0.0, atol=1e-9)
