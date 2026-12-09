"""Reference-axis offsets are a C2 cubic spline, so the axis curvature is continuous (BG-072, decision 0034)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import reference_axis
from implicit_geometry_kernel.structure.laws import CubicSplineLaw, PchipLaw, spline_slopes

FOIL = Airfoil.naca4("0018")


def _prebend(z):
    """A prebend shaped like a windIO one: flat inboard, bending away towards the tip."""
    return -0.2 * np.maximum(z - 1.0, 0.0) ** 2 + 0.05 * np.sin(1.7 * z)


def _blade(n=31, length=6.0):
    zs = np.linspace(0.0, length, n)
    stations = [Station(float(z), 1.0, FOIL, pitch_axis=0.3, offset=(0.0, float(_prebend(z)))) for z in zs]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3)


@pytest.mark.parametrize("n", [3, 4, 7, 20])
def test_spline_slopes_are_the_not_a_knot_spline(n):
    scipy = pytest.importorskip("scipy.interpolate")
    z = np.cumsum(np.r_[0.0, np.random.default_rng(n).uniform(0.5, 1.5, n - 1)])
    v = np.sin(z) + 0.1 * z**2
    law = CubicSplineLaw(z, v, sampling="flag")
    ref = scipy.CubicSpline(z, v, bc_type="not-a-knot")
    zz = np.linspace(z[0], z[-1], 301)
    assert spline_slopes(z, v) == pytest.approx(ref(z, 1), rel=1e-10, abs=1e-12)
    assert law(zz) == pytest.approx(ref(zz), abs=1e-12)
    assert law.derivative(zz, 2) == pytest.approx(ref(zz, 2), abs=1e-9)


def test_windio_style_offsets_build_spline_laws_and_the_curvature_is_continuous():
    geo = _blade()
    assert geo.span_law_interp["offset[1]"] == "cubic"
    axis = reference_axis(geo)
    assert all(isinstance(law, CubicSplineLaw) for law in axis._offset_laws)
    knots = np.asarray(axis._offset_laws[1].z)[1:-1]
    eps = 1e-7
    left, right = axis.curvature(knots - eps), axis.curvature(knots + eps)
    peak = axis.curvature(np.linspace(0.0, 6.0, 601)).max()
    assert np.max(np.abs(right - left)) < 1e-5 * peak


def test_pchip_offsets_would_jump_at_the_knots():
    """What BG-072 was: the same knots through PCHIP give a second derivative that jumps."""
    geo = _blade()
    law = reference_axis(geo)._offset_laws[1]
    p = PchipLaw(law.z, law.values, sampling="flag")
    knots = np.asarray(law.z)[1:-1]
    eps = 1e-7
    jump = np.abs(p.derivative(knots + eps, 2) - p.derivative(knots - eps, 2))
    assert jump.max() > 0.1 * np.abs(p.derivative(np.linspace(0.0, 6.0, 601), 2)).max()
