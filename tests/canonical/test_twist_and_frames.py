"""Closure checks for one twist and one exchange frame (decision 0035, issue #282).

The blade is ``X(s, t) = r(s) + xi_1 d_1(s) + xi_2 d_2(s)``: the frame ``d_i`` is the
rotation-minimising frame of the reference axis turned by the twist, and its Darboux
vector ``k`` carries all of prebend, presweep and pretwist. These checks hold the frame,
its rates and the twist a section cut measures to one definition.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import reference_axis
from implicit_geometry_kernel.blade.normal_cut import _section_normal_at as section_normal_at
from implicit_geometry_kernel.frames import transform_vectors_B_to_swapped, transform_vectors_swapped_to_B

FOIL = Airfoil.naca4("0018")
LENGTH = 4.0


def _blade(offset, twist=lambda z: 20.0 - 3.0 * z, n=41):
    zs = np.linspace(0.0, LENGTH, n)
    stations = [Station(float(z), 1.0, FOIL, twist=float(twist(z)), pitch_axis=0.3, offset=tuple(offset(z)))
                for z in zs]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, span_interp="pchip", trailing_edge="pinch")


STRAIGHT = {"straight": lambda z: (0.0, 0.0), "offset": lambda z: (0.1, -0.05)}
BENT = {"flapwise": lambda z: (0.0, 0.05 * z * z), "edgewise": lambda z: (0.05 * z * z, 0.0),
        "both": lambda z: (0.03 * z * z, 0.04 * z * z)}
ZS = (1.0, 2.0, 3.0)


def _frame_rates_by_differences(axis, z, h=1e-4):
    """Darboux components (k1, k2, k3) per metre of arc from differences of the frames."""
    fm, f0, fp = axis.frames([z - h, z, z + h]).frame
    ds = float(axis.arc_length([z + h])[0] - axis.arc_length([z - h])[0])
    d = (fp - fm) / ds
    e1, e2, e3 = f0
    return np.array([d[1] @ e3, d[2] @ e1, d[0] @ e2])


@pytest.mark.parametrize("offset", [*STRAIGHT.values(), *BENT.values()], ids=[*STRAIGHT, *BENT])
def test_the_frame_is_orthonormal_right_handed_and_its_third_axis_is_the_tangent(offset):
    axis = reference_axis(_blade(offset))
    frames = axis.frames(list(ZS))
    for f, t in zip(frames.frame, axis.tangent(list(ZS))):
        assert f @ f.T == pytest.approx(np.eye(3), abs=1e-12)
        assert np.linalg.det(f) == pytest.approx(1.0, abs=1e-12)
        assert f[2] == pytest.approx(t, abs=1e-12)


@pytest.mark.parametrize("offset", [*STRAIGHT.values(), *BENT.values()], ids=[*STRAIGHT, *BENT])
def test_frame_rates_add_back_to_the_turning_of_the_frame(offset):
    """``d_i' = k x d_i``: the reported Darboux vector is the frame's own rotation rate."""
    axis = reference_axis(_blade(offset))
    kappa = axis.frames(list(ZS)).kappa
    for z, k in zip(ZS, kappa):
        assert _frame_rates_by_differences(axis, z) == pytest.approx(k, rel=1e-5, abs=1e-7)


def test_a_straight_axis_has_no_bending_rates():
    axis = reference_axis(_blade(STRAIGHT["offset"]))
    kappa = axis.frames(list(ZS)).kappa
    assert kappa[:, :2] == pytest.approx(np.zeros((len(ZS), 2)), abs=1e-12)
    assert kappa[:, 2] == pytest.approx(np.full(len(ZS), np.radians(3.0)), abs=1e-12)


@pytest.mark.parametrize("bend", ["flapwise", "edgewise"])
def test_an_untwisted_planar_bend_has_no_twist_rate(bend):
    """The chord stays the rotation-minimising u1 when the axis bends in one plane."""
    geo = _blade(BENT[bend], twist=lambda z: 0.0)
    axis = reference_axis(geo)
    assert axis.section_twist(list(ZS)) == pytest.approx(np.zeros(len(ZS)), abs=1e-9)
    assert axis.frames(list(ZS)).kappa[:, 2] == pytest.approx(np.zeros(len(ZS)), abs=1e-9)


@pytest.mark.parametrize("pseudo", [False, True])
def test_the_exchange_frame_round_trip_is_the_identity(pseudo):
    frames = reference_axis(_blade(BENT["both"])).frames(list(ZS))
    for v in (frames.frame.reshape(-1, 3), frames.kappa):
        b = transform_vectors_swapped_to_B(v, pseudo=pseudo)
        assert transform_vectors_B_to_swapped(b, pseudo=pseudo) == pytest.approx(v, abs=0.0)


def _measured_twist(geo, axis, z):
    return np.radians(section_normal_at(geo, z, axis=axis).cut.twist)


@pytest.mark.parametrize("offset", list(STRAIGHT.values()), ids=list(STRAIGHT))
def test_on_a_straight_axis_the_section_twist_is_the_authored_twist(offset):
    geo = _blade(offset)
    axis = reference_axis(geo)
    assert axis.section_twist(list(ZS)) == pytest.approx(axis.placed_twist(list(ZS)), abs=1e-12)
    for z in ZS:
        assert _measured_twist(geo, axis, z) == pytest.approx(axis.placed_twist([z])[0], abs=1e-9)


@pytest.mark.parametrize("offset", [*STRAIGHT.values(), *BENT.values()], ids=[*STRAIGHT, *BENT])
def test_the_frame_twist_is_the_measured_twist(offset):
    """BG-100: the frame's e1 is the chord line of the normal cut."""
    geo = _blade(offset)
    axis = reference_axis(geo)
    frames = axis.frames(list(ZS))
    for z, e in zip(ZS, frames.frame):
        cut = section_normal_at(geo, z, axis=axis)
        tau = np.radians(cut.cut.twist)
        chord = np.cos(tau) * cut.frame[0] - np.sin(tau) * cut.frame[1]
        assert axis.section_twist([z])[0] == pytest.approx(tau, abs=1e-9)
        assert e[0] == pytest.approx(chord, abs=1e-9)


@pytest.mark.parametrize("offset", [*STRAIGHT.values(), *BENT.values()], ids=[*STRAIGHT, *BENT])
def test_k3_is_minus_the_rate_of_the_measured_twist(offset):
    geo = _blade(offset)
    axis = reference_axis(geo)
    h = 1e-3
    for z in ZS:
        ds = float(axis.arc_length([z + h])[0] - axis.arc_length([z - h])[0])
        rate = (_measured_twist(geo, axis, z + h) - _measured_twist(geo, axis, z - h)) / ds
        assert axis.frames([z]).kappa[0, 2] == pytest.approx(-rate, rel=1e-5, abs=1e-8)
