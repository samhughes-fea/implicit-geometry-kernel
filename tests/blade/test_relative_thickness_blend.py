"""A ``relative_thickness`` law sets each bay's blend (windIO's ``rthick``; R3.21, BG-180).

windIO gives the section's ``t/c`` along the span (``rthick``) and says it governs
how the aerofoils blend between their positions. The loft blended each bay by span
alone, so between stations its ``t/c`` went linearly (thickness rule) or along a
smoothstep (beside a circle), whatever the file said. With the law given, the
section's peak ``t/c`` at every ``z`` is the law's, moved onto the bay's two
aerofoils: ``t_a + f (t_b - t_a)`` with ``f`` the law's fraction of its own change
over the bay. That is the closed form these tests check.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

#: Peak ``t/c`` against the law. The thickness rule sets the peak exactly on the
#: 401-point grid it is measured on; smoothstep and linear bays invert it by
#: bisection to far below this. The peak is read here on the loft's own samples.
PEAK_TOL = 1e-4

Z = (0.0, 4.0, 10.0)


def _peak(geo: BladeGeometry, z: float) -> float:
    _c, _t, _p, _o, (_x, upper, lower) = geo.interpolate(float(z))
    return float(np.max(upper - lower))


def _blade(foils, law=None, **kwargs) -> BladeGeometry:
    stations = [Station(z, 2.0, f, pitch_axis=0.3) for z, f in zip(Z, foils)]
    return BladeGeometry(stations, "0A-LC-0R", 0.005, pitch_axis=0.3, n_airfoil_points=401,
                         relative_thickness=law, **kwargs)


def _target(geo, law, z):
    zs = np.array(Z)
    k = int(np.clip(np.searchsorted(zs, z, side="right") - 1, 0, len(zs) - 2))
    ta, tb = _peak(geo, Z[k]), _peak(geo, Z[k + 1])
    la, lb = law(Z[k]), law(Z[k + 1])
    return ta + (law(z) - la) / (lb - la) * (tb - ta)


def _pchip(z, v):
    from scipy.interpolate import PchipInterpolator

    return PchipInterpolator(z, v)


# a law that is not linear between the stations, with its station values a little
# off the aerofoils' own (as published files are)
LAW_Z = (0.0, 1.0, 4.0, 6.0, 10.0)
AEROFOIL_LAW = (0.302, 0.27, 0.24, 0.20, 0.179)
CIRCLE_LAW = (1.0, 0.93, 0.40, 0.25, 0.181)


@pytest.mark.parametrize("z", [0.5, 1.0, 2.5, 3.9, 5.0, 7.5, 9.9])
def test_thickness_bays_follow_the_law(z):
    law = _pchip(LAW_Z, AEROFOIL_LAW)
    foils = (Airfoil.naca4("0030"), Airfoil.naca4("0024"), Airfoil.naca4("0018"))
    geo = _blade(foils, (LAW_Z, AEROFOIL_LAW))
    assert _peak(geo, z) == pytest.approx(_target(geo, law, z), abs=PEAK_TOL)


@pytest.mark.parametrize("z", [0.5, 1.0, 2.5, 3.9])
def test_a_circle_bay_follows_the_law(z):
    law = _pchip(LAW_Z, CIRCLE_LAW)
    foils = (Airfoil.ellipse(1.0), Airfoil.naca4("0040"), Airfoil.naca4("0018"))
    geo = _blade(foils, (LAW_Z, CIRCLE_LAW))
    assert _peak(geo, z) == pytest.approx(_target(geo, law, z), abs=PEAK_TOL)


def test_stations_keep_their_own_aerofoils():
    foils = (Airfoil.naca4("0030"), Airfoil.naca4("0024"), Airfoil.naca4("0018"))
    with_law, without = _blade(foils, (LAW_Z, AEROFOIL_LAW)), _blade(foils)
    for z in Z:
        a, b = with_law.interpolate(z)[4], without.interpolate(z)[4]
        assert np.array_equal(a[1], b[1]) and np.array_equal(a[2], b[2])


def test_without_a_law_the_blend_is_by_span():
    foils = (Airfoil.naca4("0030"), Airfoil.naca4("0024"), Airfoil.naca4("0018"))
    geo = _blade(foils)
    t0, t1 = _peak(geo, 0.0), _peak(geo, 4.0)
    assert _peak(geo, 1.0) == pytest.approx(t0 + 0.25 * (t1 - t0), abs=PEAK_TOL)


def test_many_cuts_agree_with_one():
    foils = (Airfoil.ellipse(1.0), Airfoil.naca4("0040"), Airfoil.naca4("0018"))
    geo = _blade(foils, (LAW_Z, CIRCLE_LAW))
    zs = np.array([0.7, 2.2, 5.1, 8.8])
    _c, _t, _p, _o, _x, upper, lower = geo.interpolate_many(zs)
    for i, z in enumerate(zs):
        u, lo = geo.interpolate(float(z))[4][1:]
        assert np.allclose(upper[i], u, atol=1e-12) and np.allclose(lower[i], lo, atol=1e-12)


def test_the_pchip_morph_refuses_a_law():
    foils = (Airfoil.naca4("0030"), Airfoil.naca4("0024"), Airfoil.naca4("0018"))
    with pytest.raises(ValueError, match="relative_thickness"):
        _blade(foils, (LAW_Z, AEROFOIL_LAW), airfoil_morph="pchip")
