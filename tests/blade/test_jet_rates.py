"""Span rates of a section jet and rotations on SO(3) (plan CR10, decisions 0035, 0041)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe, reference_axis
from implicit_geometry_kernel.frames.transforms.rotations import interpolate_frames, screw_between, so3_exp, so3_log


@pytest.fixture(scope="module")
def twisted():
    """A prismatic section (one aerofoil, one chord) twisting 20 degrees on a straight axis."""
    st = [Station(0.0, 1.0, Airfoil.naca4("0018"), twist=10.0, pitch_axis=0.3),
          Station(4.0, 1.0, Airfoil.naca4("0018"), twist=-10.0, pitch_axis=0.3)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01, shear_web_thickness=0.005,
                        pitch_axis=0.3, trailing_edge="pinch")
    return geo, BladeField(geo)


def test_rates_close_on_centred_differences_of_the_field(twisted):
    _, field = twisted
    jet = probe(field, 1.3)
    rates = jet.rates()
    h = 1e-3
    for name, run in jet.runs.items():
        fd = (field.point(name, run.t, jet.z + h)[:, :2] - field.point(name, run.t, jet.z - h)[:, :2]) / (2 * h)
        np.testing.assert_allclose(rates.runs[name].total, fd / jet.placement.ds_dz, atol=1e-8)
        np.testing.assert_allclose(rates.runs[name].ends, rates.runs[name].total[[0, -1]])


def test_on_a_twisting_prismatic_blade_the_skins_move_rigidly(twisted):
    """The skins turn with the section: their shape rate's normal part is a sliver of their speed.

    The webs do not: they stay at right angles to B's x axis as the chord turns, so a web
    rolls against the section and its shape rate is real.
    """
    _, field = twisted
    jet = probe(field, 1.3)
    rates = jet.rates()
    np.testing.assert_allclose(rates.screw.in_frame(jet.placement.frame), jet.placement.kappa, atol=1e-12)
    fastest = max(np.abs(r.normal).max() for r in rates.runs.values())
    for name, run in jet.runs.items():
        nrm = np.column_stack([-run.tangent[:, 1], run.tangent[:, 0]])
        shape_n = np.abs(np.sum(rates.runs[name].shape * nrm, axis=1)).max()
        speed = np.abs(rates.runs[name].normal).max()
        if run.surface == "skin":
            assert shape_n <= 0.01 * fastest, name
        else:
            assert shape_n > 0.1 * speed, name


def test_on_a_straight_axis_normal_plane_rates_are_the_z_plane_rates(twisted):
    _, field = twisted
    rz, rn = probe(field, 1.3).rates(), probe(field, 1.3, plane="normal").rates()
    for name in rz.runs:
        np.testing.assert_allclose(rn.runs[name].total, rz.runs[name].total, atol=1e-9)
        np.testing.assert_allclose(rn.runs[name].shape, rz.runs[name].shape, atol=1e-9)


def test_in_the_normal_plane_bending_carries_no_rate():
    """A constant section on a prebent axis: the z plane sees the bend, the moving normal plane barely moves.

    What is left is real: a section authored in planes of constant z is stretched by
    the axis slope in the normal plane, and the slope changes along the span.
    """
    st = [Station(float(z), 1.0, Airfoil.naca4("0018"), twist=0.0, pitch_axis=0.3, offset=(0.0, 0.03 * z * z))
          for z in np.linspace(0.0, 6.0, 25)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01, shear_web_thickness=0.005,
                        pitch_axis=0.3, trailing_edge="pinch", span_interp="pchip")
    field = BladeField(geo)
    rz, rn = probe(field, 3.3).rates(), probe(field, 3.3, plane="normal").rates()
    for name in rz.runs:
        assert np.abs(rn.runs[name].shape).max() < 0.02 * np.abs(rz.runs[name].total).max(), name


def test_so3_log_inverts_exp():
    rng = np.random.default_rng(1)
    for w in [*rng.normal(size=(6, 3)), np.zeros(3), [np.pi - 1e-9, 0.0, 0.0], [0.0, 1e-9, 0.0]]:
        R = so3_exp(w)
        np.testing.assert_allclose(R @ R.T, np.eye(3), atol=1e-12)
        np.testing.assert_allclose(so3_exp(so3_log(R)), R, atol=1e-9)


def test_so3_log_is_exact_up_to_a_half_turn():
    """CF-006: no 1/(pi - theta)^2 loss near a half turn, no O(pi - theta) loss inside it (R12.2, R12.3)."""
    rng = np.random.default_rng(6)
    for theta in [np.pi / 2 - 1e-9, np.pi / 2 + 1e-9, 2.5, *(np.pi - 10.0 ** -np.arange(3, 13))]:
        for _ in range(50):
            k = rng.normal(size=3)
            k /= np.linalg.norm(k)
            R = so3_exp(theta * k)
            np.testing.assert_allclose(so3_log(R), theta * k, rtol=0, atol=1e-14)
            np.testing.assert_allclose(so3_exp(so3_log(R)), R, rtol=0, atol=1e-14)


def test_interpolated_frames_match_the_axis_frames_on_a_straight_twisting_axis(twisted):
    geo, _ = twisted
    axis = reference_axis(geo)
    f = axis.frames([0.0, 2.0, 4.0]).frame
    np.testing.assert_allclose(interpolate_frames(f[0], f[2], 0.5), f[1], atol=1e-9)
    np.testing.assert_allclose(interpolate_frames(f[0], f[2], 0.0), f[0], atol=1e-12)
    sc = screw_between(f[0], [0, 0, 0], f[2], [0, 0, 4.0], 4.0)
    np.testing.assert_allclose(sc.in_frame(f[1]), axis.frames([2.0]).kappa[0], atol=1e-9)


def test_wall_gauge_rates_follow_a_tapering_skin():
    """A skin thinning linearly along the span: its gauge rate is the slope, the webs' is zero."""
    st = [Station(0.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
          Station(4.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)]
    geo = BladeGeometry(st, "2D-F-LC-0R", lambda z: 0.006 - 0.001 * z, spar_cap_thickness=0.01, shear_web_thickness=0.005,
                        pitch_axis=0.3, trailing_edge="pinch")
    rates = probe(BladeField(geo), 1.7).rates()
    skins = [r.thickness for n, r in rates.runs.items() if n.startswith("skin")]
    webs = [r.thickness for n, r in rates.runs.items() if n.startswith("shear_web")]
    assert skins and np.allclose(skins, -0.001, rtol=1e-8)
    assert webs and np.allclose(webs, 0.0, atol=1e-9)


# ---------------------------------------------------------------- second span rates (plan CR10c)


@pytest.fixture(scope="module")
def bent_tapered():
    """A PCHIP blade whose chord shrinks, skin thins and twist turns quadratically, on a prebent axis."""
    st = [Station(float(z), 1.2 - 0.02 * z * z, Airfoil.naca4("0018"), twist=8.0 - 3.0 * z, pitch_axis=0.3,
                  offset=(0.0, 0.03 * z * z)) for z in np.linspace(0.0, 6.0, 25)]
    geo = BladeGeometry(st, "2D-F-LC-0R", lambda z: 0.006 - 0.0005 * z + 0.0001 * z * z, spar_cap_thickness=0.01,
                        shear_web_thickness=0.005, pitch_axis=0.3, trailing_edge="pinch", span_interp="pchip")
    return geo, BladeField(geo)


def test_second_rates_close_on_second_differences_of_the_field(bent_tapered):
    """``second`` is d2/ds2 at fixed t: the field's analytic second span derivative and the
    axis's d2z/ds2 (the arc runs faster than z on a bent axis)."""
    geo, field = bent_tapered
    axis = reference_axis(geo)
    jet = probe(field, 3.3)
    rates = jet.rates()
    h = 1e-3
    zs = axis.z_at([jet.s - h, jet.s, jet.s + h])
    for name, run in jet.runs.items():
        P = [field.point(name, run.t, z)[:, :2] for z in zs]
        fd = (P[0] - 2.0 * P[1] + P[2]) / h ** 2
        np.testing.assert_allclose(rates.runs[name].second, fd, atol=1e-7)


def test_gauge_second_rate_of_a_quadratically_thinning_skin(bent_tapered):
    """``t = 0.006 - 0.0005 z + 0.0001 z^2`` read along the bent axis: t_ss = t_zz z_s^2 + t_z z_ss."""
    geo, field = bent_tapered
    axis = reference_axis(geo)
    jet = probe(field, 3.3)
    z = jet.z
    d1, d2 = axis.derivative([z], 1)[0], axis.derivative([z], 2)[0]
    speed = float(np.linalg.norm(d1))
    expected = 2e-4 / speed ** 2 + (-0.0005 + 2e-4 * z) * (-float(d1 @ d2) / speed ** 4)
    skins = [r.thickness_second for n, r in jet.rates().runs.items() if n.startswith("skin")]
    assert skins and np.allclose(skins, expected, rtol=1e-9)


def test_on_a_straight_axis_normal_plane_second_rates_are_the_z_plane_ones():
    st = [Station(float(z), 1.0 - 0.03 * z * z, Airfoil.naca4("0018"), twist=10.0 - 5.0 * z, pitch_axis=0.3)
          for z in np.linspace(0.0, 4.0, 17)]
    geo = BladeGeometry(st, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01, shear_web_thickness=0.005,
                        pitch_axis=0.3, trailing_edge="pinch", span_interp="pchip")
    field = BladeField(geo)
    rz, rn = probe(field, 1.3).rates(), probe(field, 1.3, plane="normal").rates()
    for name in rz.runs:
        np.testing.assert_allclose(rn.runs[name].second, rz.runs[name].second, atol=1e-7)
        np.testing.assert_allclose(rn.runs[name].shape_second, rz.runs[name].shape_second, atol=1e-7)


@pytest.mark.parametrize("plane", ["z", "normal"])
def test_the_rigid_part_of_a_constant_twist_rate_is_centripetal(twisted, plane):
    """On a straight axis twisting at a constant rate the frame's rigid motion accelerates
    each point by ``-k^2 (p - axis)``: ``second - shape_second`` is that."""
    _, field = twisted
    jet = probe(field, 1.3, plane=plane)
    rates = jet.rates()
    k = float(jet.placement.kappa[2])
    origin = jet.placement.point[:2] if plane == "z" else np.zeros(2)
    for name, run in jet.runs.items():
        rigid = rates.runs[name].second - rates.runs[name].shape_second
        np.testing.assert_allclose(rigid, -k * k * (run.points - origin), atol=1e-8)


def test_point_rate2_is_the_rate_of_point_rate(bent_tapered):
    _, field = bent_tapered
    name = next(iter(field.run_names(3.3)))
    t = np.linspace(0.0, 1.0, 7)
    h = 1e-4
    fd = (field.point_rate(name, t, 3.3 + h) - field.point_rate(name, t, 3.3 - h)) / (2 * h)
    np.testing.assert_allclose(field.point_rate2(name, t, 3.3), fd, atol=1e-6)


def test_second_rates_at_a_station_are_one_sided(bent_tapered):
    """At a station the stencil stays in the tip-side bay: finite and close to just inside it."""
    _, field = bent_tapered
    axis = reference_axis(field.geo)
    s = float(axis.arc_length([3.0])[0])
    at, inside = probe(field, s).rates(), probe(field, s + 0.01).rates()
    for name, r in at.runs.items():
        assert np.all(np.isfinite(r.shape_second))
        assert np.abs(r.second - inside.runs[name].second).max() < 0.05 * np.abs(r.second).max() + 1e-6
