"""Trailing-edge measures (decision 0029, plan TE1, R6.18 to R6.21)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import (
    trailing_edge_crossings,
    trailing_edge_measures,
    trailing_edge_measures_of_surfaces,
)


def _of(airfoil, chord, ts, tp, **kw):
    u, lo = airfoil._upper, airfoil._lower
    return trailing_edge_measures_of_surfaces(u[:, 0], u[:, 1], lo[:, 0], lo[:, 1], chord=chord,
                                              t_suction=ts, t_pressure=tp, **kw)


@pytest.mark.parametrize("half_angle_deg", [3.0, 10.0, 25.0])
@pytest.mark.parametrize("t", [0.002, 0.01])
def test_wedge_meets_where_the_stacks_fill_it(half_angle_deg, t):
    # Symmetric wedge of half-angle a: h = 2 (c - x) tan a, each stack takes t / cos a
    # normal to the chord, so they meet t / sin a ahead of the point (R6.21).
    a = np.radians(half_angle_deg)
    x = np.linspace(0.0, 1.0, 2001)
    y = (1.0 - x) * np.tan(a)
    m = trailing_edge_measures_of_surfaces(x, y, x, -y, chord=1.0, t_suction=t, t_pressure=t)
    assert m.bond and not m.closure and m.face_ends is None
    assert m.face_height == 0.0
    assert m.meet_point[0] == pytest.approx(1.0 - t / np.sin(a), abs=1e-9)
    assert m.bond_length == pytest.approx(t / np.sin(a), abs=1e-9)
    assert m.required_depth == pytest.approx(2 * t / np.cos(a), rel=1e-6)
    assert m.margin == pytest.approx(-m.required_depth)
    # the bond's thickness is the section's: full at the meeting point, zero at the tip
    assert m.bond_thickness[0] == pytest.approx(m.required_depth, rel=1e-6)
    assert m.bond_thickness[-1] == pytest.approx(0.0, abs=1e-12)
    assert np.all(np.diff(m.bond_points[:, 0]) > 0.0)


def test_flatback_face_is_a_closure_with_its_height():
    af = Airfoil.naca4("2418").with_te_thickness(0.05, spacing="cosine")
    m = _of(af, 5.5, 0.02, 0.02)
    assert m.closure and not m.bond and m.meet_point is None and m.bond_length == 0.0
    assert m.face_height == pytest.approx(0.05 * 5.5, rel=1e-9)
    assert m.margin == pytest.approx(m.face_height - m.required_depth)
    assert m.te_point[0] == pytest.approx(5.5, rel=1e-12)


def test_thin_blunt_face_is_a_bond_ending_on_the_face():
    af = Airfoil.naca4("2418").with_te_thickness(0.003, spacing="cosine")
    m = _of(af, 4.0, 0.02, 0.02)
    assert m.bond and m.face_ends is not None
    assert m.face_height == pytest.approx(0.012, rel=1e-9)
    assert m.margin < 0.0
    assert m.bond_points[-1] == pytest.approx(m.te_point, abs=1e-12)
    assert m.bond_thickness[-1] == pytest.approx(m.face_height, rel=1e-9)


def test_cylinder_aft_arc_is_a_quarter_of_the_circle():
    m = _of(Airfoil.ellipse(1.0, n=401), 5.0, 0.1, 0.1)
    assert m.closure and not m.bond
    assert m.face_height == pytest.approx(5.0 * np.sin(np.radians(45.0)), rel=2e-3)
    assert m.face_length == pytest.approx(np.pi * 5.0 / 4.0, rel=2e-3)


def test_margin_is_continuous_and_changes_sign_once_as_a_flatback_closes():
    base = Airfoil.naca4("2418")
    te = np.linspace(0.0, 0.02, 21)
    margins = [_of(base.with_te_thickness(e, spacing="cosine"), 4.0, 0.01, 0.01).margin for e in te]
    assert np.all(np.diff(margins) > 0.0)
    assert np.sum(np.diff(np.sign(margins)) != 0) == 1


def test_face_angle_widens_the_arc():
    af = Airfoil.ellipse(1.0, n=401)
    narrow, wide = _of(af, 1.0, 0.01, 0.01, face_angle_deg=30.0), _of(af, 1.0, 0.01, 0.01, face_angle_deg=60.0)
    assert narrow.face_length < wide.face_length


def test_blade_crossing_between_a_flatback_root_and_a_sharp_tip():
    root = Airfoil.naca4("2424").with_te_thickness(0.04, spacing="cosine")
    tip = Airfoil.naca4("2418")
    stations = [Station(0.0, 3.0, root, pitch_axis=0.3), Station(10.0, 1.5, tip, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01,
                        shear_web_thickness=0.005, web_positions=(0.2, 0.5), pitch_axis=0.3)
    zs = np.linspace(0.0, 10.0, 21)
    crossings, measures = trailing_edge_crossings(geo, zs)
    assert measures[0].closure and measures[-1].bond
    assert len(crossings) == 1 and 0.0 < crossings[0] < 10.0
    m = trailing_edge_measures(geo, 2.0)
    assert m.chord == pytest.approx(geo.interpolate(2.0)[0])
    thick = trailing_edge_measures(geo, 2.0, t_suction=0.05, t_pressure=0.05)
    assert thick.margin < m.margin


def test_bad_inputs_are_refused():
    x = np.linspace(0.0, 1.0, 11)
    with pytest.raises(ValueError):
        trailing_edge_measures_of_surfaces(x, 0.1 * (1 - x), x, -0.1 * (1 - x), chord=0.0,
                                           t_suction=0.01, t_pressure=0.01)
    with pytest.raises(ValueError):
        trailing_edge_measures_of_surfaces(x, 0.1 * (1 - x), x, -0.1 * (1 - x), chord=1.0,
                                           t_suction=-0.01, t_pressure=0.01)
