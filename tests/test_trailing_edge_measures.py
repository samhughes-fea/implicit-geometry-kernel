"""Trailing-edge measures (decision 0030, plan TE1, R6.18 to R6.21)."""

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
    assert m.margin == pytest.approx(-0.5 * m.required_depth)
    # the bond's thickness is the section's: full at the meeting point, zero at the tip
    assert m.bond_thickness[0] == pytest.approx(m.required_depth, rel=1e-6)
    assert m.bond_thickness[-1] == pytest.approx(0.0, abs=1e-12)
    assert np.all(np.diff(m.bond_points[:, 0]) > 0.0)


def test_flatback_face_is_a_closure_with_its_height():
    af = Airfoil.naca4("2418").with_te_thickness(0.05, spacing="cosine")
    m = _of(af, 5.5, 0.02, 0.02)
    assert m.closure and not m.bond and m.meet_point is None and m.bond_length == 0.0
    assert m.face_height == pytest.approx(0.05 * 5.5, rel=1e-9)
    assert m.margin == pytest.approx(m.face_height - 0.5 * m.required_depth)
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
    assert m.face_height == pytest.approx(5.0 * np.sin(np.radians(45.0)), rel=1e-7)
    assert m.face_length == pytest.approx(np.pi * 5.0 / 4.0, rel=1e-5)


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


# --- trailing_edge="medial" on the shell graph (plan TE2) -------------------------------

def _medial_blade(twist=10.0, **kw):
    root = Airfoil.naca4("2424").with_te_thickness(0.04, spacing="cosine")
    tip = Airfoil.naca4("2418")
    stations = [Station(0.0, 3.0, root, pitch_axis=0.3, twist=twist), Station(10.0, 1.5, tip, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01,
                         shear_web_thickness=0.005, web_positions=(0.2, 0.5), pitch_axis=0.3, **kw)


def test_medial_is_the_default_and_pinch_leaves_the_graph_alone():
    pinch, medial = _medial_blade(trailing_edge="pinch"), _medial_blade()
    assert medial.trailing_edge == "medial"
    g = pinch.section_at(9.5).shell_graph()
    assert pinch.section_at(9.5)._te_measures is None
    assert all(not r.available_depth_m for r in g.loop) and not g.branches
    # the ring itself is the same under both
    gm = medial.section_at(9.5).shell_graph()
    assert [r.name for r in gm.loop] == [r.name for r in g.loop]


def test_flatback_station_gets_a_closure_partition_on_the_mid_ring():
    geo = _medial_blade(trailing_edge="medial")
    cut = geo.section_at(0.0)
    g = cut.shell_graph()
    names = [r.name for r in g.loop]
    assert names[0] == "trailing_edge_closure" and not g.branches
    closure = g.loop[0]
    assert closure.surface == "skin" and closure.kind == "trailing_edge_closure"
    # the loop still closes, the closure meets both trailing-edge skins
    assert np.linalg.norm(closure.points[0, :2] - g.loop[1].points[-1, :2]) < 1e-12
    assert np.linalg.norm(closure.points[-1, :2] - g.loop[-1].points[0, :2]) < 1e-12
    # face height 0.04 c less the skin: the closure spans the inset face
    span = np.linalg.norm(closure.points[-1, :2] - closure.points[0, :2])
    assert span == pytest.approx(0.04 * 3.0 - 0.004, rel=2e-2)  # R6.9: inset face
    edges = {(e.name_a, e.name_b) for e in g.partition_edges()}
    assert ("trailing_edge_closure", "skin_suction_surface:trailing_edge") in edges


def test_sharp_station_gets_a_bond_branch_to_the_trailing_edge():
    geo = _medial_blade(trailing_edge="medial", trailing_edge_depth=0.02)
    cut = geo.section_at(9.0)
    g = cut.shell_graph()
    bond = [b for b in g.branches if b.name == "trailing_edge_bond"]
    assert len(bond) == 1 and "trailing_edge_closure" not in [r.name for r in g.loop]
    b = bond[0]
    # starts on the ring's trailing-edge vertex, ends on the outer mould line's trailing
    # point (here the middle of a small face left over from the flatback root)
    assert np.linalg.norm(b.points[0, :2] - g.loop[0].points[-1, :2]) < 1e-12
    oml = np.asarray(geo.oml_polyline(9.0))[:, :2]
    seg_a, seg_b = oml[:-1], oml[1:]
    d = seg_b - seg_a
    t = np.clip(np.einsum("ij,ij->i", b.points[-1, :2] - seg_a, d) / np.einsum("ij,ij->i", d, d), 0, 1)
    assert np.min(np.linalg.norm(seg_a + t[:, None] * d - b.points[-1, :2], axis=1)) < 1e-6
    assert len(b.node_thickness_m) == len(b.points)
    assert b.node_thickness_m[0] > b.node_thickness_m[-1] >= 0.0
    # skins carry their available depth: finite and at least half the gauge aft
    d = np.asarray(g.loop[0].available_depth_m)
    assert len(d) == len(g.loop[0].points)
    aft = np.isfinite(d)
    assert aft.any() and np.all(d[aft] >= 0.5 * g.loop[0].thickness - 1e-12)


def test_bad_trailing_edge_options_are_refused():
    with pytest.raises(ValueError, match="trailing_edge"):
        _medial_blade(trailing_edge="round")
    geo = _medial_blade(trailing_edge="medial", trailing_edge_depth=(0.01, 0.02, 0.03))
    with pytest.raises(ValueError, match="trailing_edge_depth"):
        geo.section_at(5.0)


# --- no structure thinner than two plies (decision 0030, amendment 1) ------------------

@pytest.mark.parametrize("half_angle_deg", [3.0, 10.0])
def test_wedge_bond_stops_where_the_section_is_two_plies_thick(half_angle_deg):
    # h = 2 (c - x) tan a falls to t_min a distance t_min / (2 tan a) ahead of the point
    a, t, t_min = np.radians(half_angle_deg), 0.01, 0.002
    x = np.linspace(0.0, 1.0, 2001)
    y = (1.0 - x) * np.tan(a)
    m = trailing_edge_measures_of_surfaces(x, y, x, -y, chord=1.0, t_suction=t, t_pressure=t,
                                           min_thickness=t_min)
    assert m.bond and m.truncated and m.min_thickness == t_min
    assert m.truncation_point[0] == pytest.approx(1.0 - t_min / (2.0 * np.tan(a)), abs=1e-6)
    assert m.bond_points[-1] == pytest.approx(m.truncation_point, abs=1e-12)
    assert m.bond_thickness[-1] == pytest.approx(t_min)
    assert np.all(m.bond_thickness >= t_min - 1e-12)
    # the meeting point does not move; the bond is shorter by the cut
    full = trailing_edge_measures_of_surfaces(x, y, x, -y, chord=1.0, t_suction=t, t_pressure=t)
    assert m.meet_point == pytest.approx(full.meet_point)
    assert m.bond_length == pytest.approx(full.bond_length - t_min / (2.0 * np.tan(a)), abs=1e-6)
    assert not full.truncated and full.bond_thickness[-1] == pytest.approx(0.0, abs=1e-12)


def test_face_lower_than_two_plies_is_no_closure_and_is_truncated():
    # 1.5 mm face on a 1 m chord: a closure with thin stacks, but under 2 t_ply = 2 mm
    af = Airfoil.naca4("2418").with_te_thickness(0.0015, spacing="cosine")
    open_face = _of(af, 1.0, 0.0002, 0.0002)
    assert open_face.closure
    m = _of(af, 1.0, 0.0002, 0.0002, min_thickness=0.002)
    assert m.bond and not m.closure and m.truncated
    # the stacks reach the face, so the structure ends on the face itself, as a flat
    # edge with no closure partition: the face is too low for one
    assert m.truncation_point[0] == pytest.approx(m.te_point[0], abs=1e-8)
    assert m.bond_length < 1e-3


def test_faces_and_bonds_thicker_than_two_plies_are_unchanged():
    flat = Airfoil.naca4("2418").with_te_thickness(0.05, spacing="cosine")
    a, b = _of(flat, 5.5, 0.02, 0.02, min_thickness=0.002), _of(flat, 5.5, 0.02, 0.02)
    assert a.closure and b.closure and a.margin == b.margin and not a.truncated
    thin = Airfoil.naca4("2418").with_te_thickness(0.003, spacing="cosine")  # 12 mm face
    m = _of(thin, 4.0, 0.02, 0.02, min_thickness=0.002)
    assert m.bond and not m.truncated
    assert m.bond_points[-1] == pytest.approx(m.te_point, abs=1e-12)
    with pytest.raises(ValueError, match="min_thickness"):
        _of(thin, 4.0, 0.02, 0.02, min_thickness=-1.0)


def _sharp_medial_blade(**kw):
    stations = [Station(0.0, 2.0, Airfoil.naca4("2424"), pitch_axis=0.3),
                Station(10.0, 1.0, Airfoil.naca4("2418"), pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.01,
                         shear_web_thickness=0.005, web_positions=(0.2, 0.5), pitch_axis=0.3,
                         trailing_edge="medial", **kw)


def test_structure_ends_two_plies_ahead_of_a_sharp_oml():
    geo = _sharp_medial_blade()
    assert geo.trailing_edge_ply_thickness == pytest.approx(1e-3)
    m = trailing_edge_measures(geo, 5.0)
    assert m.min_thickness == pytest.approx(2e-3) and m.truncated
    # the OML is not cut: its trailing edge is still the aerofoil's point
    oml = np.asarray(geo.oml_polyline(5.0))[:, :2]
    to_point = _sharp_medial_blade(trailing_edge_ply_thickness=0.0)
    assert np.allclose(oml, np.asarray(to_point.oml_polyline(5.0))[:, :2])
    assert not trailing_edge_measures(to_point, 5.0).truncated
    # the bond branch ends on the truncation line, a flat edge 2 t_ply high
    b = [r for r in geo.section_at(5.0).shell_graph().branches if r.name == "trailing_edge_bond"][0]
    # chord-normal thickness at the cut: 2 t_ply / cos(camber slope), a few degrees here
    assert b.node_thickness_m[-1] == pytest.approx(2e-3, rel=1e-2)  # R6.9: camber slope at the cut
    assert min(b.node_thickness_m) >= 2e-3 - 1e-12
    b0 = [r for r in to_point.section_at(5.0).shell_graph().branches if r.name == "trailing_edge_bond"][0]
    assert b0.node_thickness_m[-1] == pytest.approx(0.0, abs=1e-9)
    tip = np.asarray(b.points)[-1, :2]
    assert np.linalg.norm(oml[0] - tip) > 2e-3  # oml[0] is the sharp point
    thick = _sharp_medial_blade(trailing_edge_ply_thickness=2e-3)
    assert trailing_edge_measures(thick, 5.0).bond_length < m.bond_length
    with pytest.raises(ValueError, match="trailing_edge_ply_thickness"):
        _sharp_medial_blade(trailing_edge_ply_thickness=-1e-3)


def test_cut_is_normal_to_the_camber_line_and_two_plies_long():
    af = Airfoil.naca4("4418")  # cambered: the cut tilts away from the chord normal
    m = _of(af, 1.0, 0.004, 0.004, min_thickness=0.002)
    (xu, yu), (xl, yl) = m.truncation_ends
    cut = np.array([xu - xl, yu - yl])
    assert np.linalg.norm(cut) == pytest.approx(0.002, rel=1e-6)
    x0 = m.truncation_point[0]
    xs = np.array([x0 - 1e-5, x0 + 1e-5])
    ym = 0.5 * (af.surface("upper", xs) + af.surface("lower", xs))
    tangent = np.array([xs[1] - xs[0], ym[1] - ym[0]])
    assert abs(cut @ tangent) / (np.linalg.norm(cut) * np.linalg.norm(tangent)) < 1e-3
    assert abs(cut[0]) > 1e-5  # not the chord normal
    # the cut passes through the bond's last point, between the two surfaces
    p = np.asarray(m.truncation_point)
    assert np.allclose(m.bond_points[-1], p)
    d = p - np.array([xl, yl])
    assert cut[0] * d[1] - cut[1] * d[0] == pytest.approx(0.0, abs=1e-9)


def test_a_medial_section_at_a_high_twist_finds_its_trailing_edge_runs_bg111():
    # At 60 degrees of twist the loop builder lists a sliver cap run first, so the
    # trailing-edge runs are not the loop's first and last (it raised a ValueError).
    af = Airfoil.naca4("2418")
    geo = BladeGeometry([Station(0.0, 2.0, af, pitch_axis=0.3, twist=60.0), Station(10.0, 1.0, af, pitch_axis=0.3, twist=60.0)],
                        "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        web_positions=(0.18, 0.48), pitch_axis=0.3)
    g = geo.section_at(4.0).shell_graph()
    assert [b.name for b in g.branches] == ["trailing_edge_bond"]
    assert g.loop[0].name.startswith("skin_suction_surface:trailing_edge")
    assert g.loop[-1].name.startswith("skin_pressure_surface:trailing_edge")


def test_the_bond_carries_both_stacks_with_their_thicknesses_bg112():
    geo = _medial_blade()
    g = geo.section_at(9.5).shell_graph()
    bond = next(b for b in g.branches if b.kind == "trailing_edge_bond")
    assert len(bond.layers) == len(bond.layer_thicknesses_m) == 2
    assert sum(bond.layer_thicknesses_m) == pytest.approx(bond.thickness, rel=1e-12)
    # both skins 4 mm: an even split
    assert bond.layer_thicknesses_m[0] == pytest.approx(bond.layer_thicknesses_m[1], rel=1e-12)


def test_a_medial_blade_builds_its_field_just_before_an_aft_web_ends_bg111():
    # 5D-F-LE-0R: shear_web_4 ends at z = 1.9457 m; 8 mm before it the trailing-edge
    # runs were not the loop's ends, so the shell graph and the blade field failed (#415)
    from implicit_geometry_kernel.blade import BladeField

    af = Airfoil.naca4("0018")
    geo = BladeGeometry([Station(0.0, 1.0, af, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, af, twist=0.0, pitch_axis=0.3)],
                        "5D-F-LE-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3)
    assert [b.name for b in geo.section_at(1.9375).shell_graph().branches] == ["trailing_edge_bond"]
    BladeField(geo)


def test_a_copied_cut_keeps_its_trailing_edge_treatment():
    """BG-125: ``dataclasses.replace`` on a cut used to drop the medial treatment and the wall reference."""
    from dataclasses import replace

    geo = _medial_blade(wall_reference="oml")
    cut = geo.section_at(9.5)
    copy = replace(cut, walls=tuple(replace(w, thickness=float(w.thickness)) for w in cut.walls))
    assert copy._trailing_edge == "medial" and copy._wall_reference == "oml"
    assert copy._te_measures is cut._te_measures
    a, b = cut.shell_graph(), copy.shell_graph()
    assert [r.name for r in b.loop] == [r.name for r in a.loop]
    assert [r.name for r in b.branches] == [r.name for r in a.branches]
    assert any(r.name in ("trailing_edge_closure", "trailing_edge_bond") for r in (*b.loop, *b.branches))
    for ra, rb in zip(a.loop, b.loop):
        np.testing.assert_array_equal(rb.points, ra.points)


def _closing_blade():
    """A 2 % face at the root closing to a sharp trailing edge at the tip (example blade/26)."""
    a = Airfoil.naca4("2424").with_te_thickness(0.02, spacing="cosine")
    stations = [Station(0.0, 2.0, a, pitch_axis=0.3), Station(1.0, 2.0, Airfoil.naca4("2418"), pitch_axis=0.3)]
    return BladeGeometry(stations, "0A-LC-0R", 0.01, pitch_axis=0.3, trailing_edge="medial")


@pytest.mark.parametrize("z", [0.76, 0.78])
def test_the_bond_leaves_a_ring_with_a_face_on_the_mid_line(z):
    """BG-115: past the changeover the ring keeps a short aft face; the bond's root was one of its corners."""
    from implicit_geometry_kernel.blade.trailing_edge import _to_section

    cut = _closing_blade().section_at(z)
    graph, m = cut.shell_graph(), cut._te_measures
    assert m.regime == "bond" and len(graph.branches) == 1
    suction, pressure, bond = graph.loop[0], graph.loop[-1], graph.branches[0]
    np.testing.assert_array_equal(suction.points[-1], pressure.points[0])
    np.testing.assert_array_equal(bond.points[0], suction.points[-1])
    line = np.vstack([m.mid_points, m.bond_points])
    line = line[np.unique(line[:, 0], return_index=True)[1]]
    root = _to_section(cut, suction.points[-1:, :2])[0]
    # measured 0.90 mm and 0.50 mm at these two stations before the fix
    assert abs(root[1] - np.interp(root[0], line[:, 0], line[:, 1])) < 1e-12
    # the root is a point of the face: both neighbours are the face's corners, across the mid-line
    before, after = (_to_section(cut, p[None, :2])[0] for p in (suction.points[-2], pressure.points[1]))
    assert before[1] > root[1] > after[1] and abs(before[0] - after[0]) < 1e-3 * abs(before[1] - after[1])


def test_the_one_point_interpolation_is_numpys_to_the_last_bit():
    """Numerics: the root searches read a surface through their own interpolation, for its speed alone."""
    from implicit_geometry_kernel.blade.trailing_edge import _piecewise_linear

    rng = np.random.default_rng(3)
    for n in (2, 3, 60, 200):
        x, y = np.sort(rng.uniform(0.0, 1.0, n)), rng.normal(size=n)
        if n > 3:
            x[n // 2] = x[n // 2 - 1]  # a step: two heights at one place
        for xs in (x, x[::-1].copy()):  # a surface that does not run forward goes to NumPy itself
            at = _piecewise_linear(xs, y)
            for v in (*rng.uniform(-0.1, 1.1, 200).tolist(), *xs.tolist()):
                assert at(v) == float(np.interp(v, xs, y))
