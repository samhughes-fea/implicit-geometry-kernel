"""The reference axis: analytic derivatives, arc length, rotation-minimising frames (decision 0024, R8.26, R8.27)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import reference_axis, reference_axis_frames

FOIL = Airfoil.naca4("0018")


def _blade(station_offset, *, n=41, length=4.0, twist=lambda z: 0.0, span_interp="pchip", **kw):
    zs = np.linspace(0.0, length, n)
    stations = [Station(float(z), 1.0, FOIL, twist=float(twist(z)), pitch_axis=0.3, offset=tuple(station_offset(z)))
                for z in zs]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, span_interp=span_interp, **kw)


def _helix(a=0.5, c=3.0):
    def offset(z):
        return (a * np.cos(z / c) - a, a * np.sin(z / c))

    return offset


def test_points_and_twist_match_the_loft():
    geo = _blade(lambda z: (0.01 * z * z, 0.02 * z * z), twist=lambda z: 10.0 - 3.0 * z)
    axis = reference_axis(geo)
    z = np.array([0.0, 0.3, 1.05, 2.05, 3.7, 4.0])
    loft = np.array([geo.interpolate(float(v))[3] for v in z])
    assert axis.point(z)[:, :2] == pytest.approx(loft, abs=1e-14)
    twist = np.radians([geo.interpolate(float(v))[1] for v in z])
    assert axis.placed_twist(z) == pytest.approx(twist, abs=1e-14)


def test_analytic_derivatives_match_central_differences_of_the_loft():
    geo = _blade(lambda z: (0.01 * z * z, 0.02 * z**3 / 4.0))
    axis = reference_axis(geo)
    assert axis.analytic
    h = 1e-4
    for z in (0.55, 1.95, 3.15):
        def r(v):
            return np.array([*geo.interpolate(v)[3], v])

        d1 = (r(z + h) - r(z - h)) / (2 * h)
        d2 = (r(z + h) - 2 * r(z) + r(z - h)) / h**2
        assert axis.derivative([z], 1)[0] == pytest.approx(d1, rel=1e-7, abs=1e-10)
        assert axis.derivative([z], 2)[0] == pytest.approx(d2, rel=1e-4, abs=1e-6)


def test_straight_axis_frames_agree_and_twist_rate_is_the_law():
    geo = _blade(lambda z: (0.0, 0.0), n=2, twist=lambda z: 20.0 - 5.0 * z, span_interp="linear")
    zs = [0.0, 1.0, 2.5, 4.0]
    rmf = reference_axis_frames(geo, zs, frame="rmf")
    proj = reference_axis_frames(geo, zs, frame="projected")
    assert rmf.frame == pytest.approx(proj.frame, abs=1e-12)
    # nose-up twist falls 5 deg/m: the frame turns by +5 deg/m about +z
    assert rmf.kappa == pytest.approx(np.tile([0.0, 0.0, np.radians(5.0)], (4, 1)), abs=1e-12)
    assert rmf.s == pytest.approx(zs, abs=1e-12)
    assert rmf.kind == "rmf" and proj.kind == "projected"


def test_planar_bend_rmf_untwisted_equals_projection_and_curvature_is_analytic():
    geo = _blade(lambda z: (0.0, 0.02 * z * z))
    zs = np.array([1.05, 2.05, 3.05])
    rmf = reference_axis_frames(geo, zs, frame="rmf")
    proj = reference_axis_frames(geo, zs, frame="projected")
    # no twist: the projected +x is already rotation-minimising on a planar axis
    assert rmf.frame == pytest.approx(proj.frame, abs=1e-8)  # the projected tangent is a difference
    curvature = reference_axis(geo).curvature(zs)
    assert np.hypot(rmf.kappa[:, 0], rmf.kappa[:, 1]) == pytest.approx(curvature, rel=1e-12)
    assert np.hypot(proj.kappa[:, 0], proj.kappa[:, 1]) == pytest.approx(curvature, rel=1e-6)


def test_bent_axis_frame_takes_the_section_twist():
    """Decision 0035: on a bent axis the frame turns by the chord angle in the normal plane, not the authored twist."""
    tau = 20.0
    geo = _blade(lambda z: (0.0, 0.05 * z * z), twist=lambda z: tau)
    axis = reference_axis(geo)
    z = 3.05
    rmf = reference_axis_frames(geo, [z], frame="rmf").frame[0]
    base = axis.rmf([z])[0]
    section = axis.section_twist([z])[0]
    assert rmf[0] == pytest.approx(np.cos(section) * base[0] - np.sin(section) * base[1], abs=1e-12)
    # the authored twist about z is not the angle in the normal plane on a bent axis
    assert abs(section - np.radians(tau)) > 1e-3
    # and the chord line in the normal plane lies close to the projected chord
    proj = reference_axis_frames(geo, [z], frame="projected").frame[0]
    assert np.arccos(np.clip(rmf[0] @ proj[0], -1.0, 1.0)) < 1e-3


def test_helix_rmf_turns_against_the_frenet_frame_at_the_torsion():
    a, c = 0.5, 3.0
    offset = _helix(a, c)
    geo = _blade(offset, n=5, length=8.0, offset=offset)  # a callable: central differences
    axis = reference_axis(geo, h=1e-3)
    assert not axis.analytic and axis.is_c1 is None
    z = np.linspace(0.5, 7.5, 8)
    assert axis.curvature(z) == pytest.approx(np.full(8, a / (a * a + c * c)), rel=1e-6)
    s = axis.arc_length(z)
    assert s == pytest.approx(z * np.hypot(a, c) / c, rel=1e-8)
    assert axis.z_at(s) == pytest.approx(z, abs=1e-10)
    frames = axis.rmf(z)
    d1, d2 = axis.derivative(z, 1), axis.derivative(z, 2)
    t = d1 / np.linalg.norm(d1, axis=1)[:, None]
    n = d2 - np.sum(d2 * t, axis=1)[:, None] * t
    n /= np.linalg.norm(n, axis=1)[:, None]
    b = np.cross(t, n)
    angle = np.unwrap(np.arctan2(np.sum(frames[:, 0] * b, axis=1), np.sum(frames[:, 0] * n, axis=1)))
    torsion = c / (a * a + c * c)
    assert np.diff(angle) / np.diff(s) == pytest.approx(np.full(7, -torsion), rel=1e-6)
    kappa = axis.frames(z).kappa
    # no twist about z, but the chord turns against the RMF in the normal plane (decision 0035)
    assert kappa[:, 2] == pytest.approx(-axis.section_twist_rate(z), abs=1e-12)
    h = 1e-3
    rate = (axis.section_twist(z + h) - axis.section_twist(z - h)) / (axis.arc_length(z + h) - axis.arc_length(z - h))
    assert axis.section_twist_rate(z) == pytest.approx(rate, rel=1e-4, abs=1e-8)
    assert np.hypot(kappa[:, 0], kappa[:, 1]) == pytest.approx(np.full(8, a / (a * a + c * c)), rel=1e-6)


def test_rmf_frames_are_orthonormal_and_right_handed():
    geo = _blade(lambda z: (0.03 * z * z, 0.02 * z**3 / 4.0), twist=lambda z: 15.0 - 4.0 * z)
    frames = reference_axis_frames(geo, np.linspace(0.0, 4.0, 17), frame="rmf").frame
    for f in frames:
        assert f @ f.T == pytest.approx(np.eye(3), abs=1e-12)
        assert np.linalg.det(f) == pytest.approx(1.0, abs=1e-12)


def test_linear_offsets_report_their_kinks():
    geo = _blade(lambda z: (0.0, 0.02 * z * z), n=5, span_interp="linear")
    axis = reference_axis(geo)
    kinks = axis.kinks()
    assert [k[0] for k in kinks] == pytest.approx([1.0, 2.0, 3.0])
    slopes = [0.02, 0.06, 0.10, 0.14]  # bay slopes of 0.02 z^2 on knots 0..4
    expected = [np.degrees(abs(np.arctan(b) - np.arctan(a))) for a, b in zip(slopes, slopes[1:])]
    assert [k[1] for k in kinks] == pytest.approx(expected, rel=1e-6)
    assert axis.is_c1 is False
    assert reference_axis(_blade(lambda z: (0.0, 0.02 * z * z))).is_c1 is True


def test_frame_defaults_to_rmf():
    import warnings

    geo = _blade(lambda z: (0.0, 0.0), n=2, span_interp="linear")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = reference_axis_frames(geo, [1.0])
    assert out.kind == "rmf"
    with pytest.raises(ValueError):
        reference_axis_frames(geo, [1.0], frame="frenet")
    with pytest.raises(ValueError):
        reference_axis(geo).point([5.0])
