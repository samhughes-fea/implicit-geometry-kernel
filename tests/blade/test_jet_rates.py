"""Span rates of a section jet and rotations on SO(3) (plan CR10, decisions 0035, 0041)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe, reference_axis
from implicit_geometry_kernel.frames.rotations import interpolate_frames, screw_between, so3_exp, so3_log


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
    assert skins and np.allclose(skins, -0.001, rtol=1e-3)
    assert webs and np.allclose(webs, 0.0, atol=1e-9)
