"""A web foot beside a vertex of the skin takes that vertex's place (SG-047, issue 549)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

SKIN = 0.004
#: A foot nearer a skin vertex than this takes its place: a thousandth of the skin gauge.
REACH = 1e-3 * SKIN


def _section(offset):
    """A round section whose aft web stands ``offset`` metres aft of the crown vertex."""
    foil = Airfoil.ellipse(1.0)
    stations = [Station(z, 1.0, foil, pitch_axis=0.5) for z in (0.0, 4.0)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", SKIN, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.5, web_positions=(0.3, 0.5 + offset), trailing_edge="pinch")
    return geo.section_at(2.0)


def _lengths(mid):
    points = np.asarray(mid.points)
    return np.array([np.linalg.norm(points[s.end] - points[s.start]) for s in mid.segments])


@pytest.mark.parametrize("offset", [0.0, 2e-9, 1e-8, -1e-8, 1e-6, -1e-6, 3e-6])
def test_no_wall_segment_beside_a_foot_is_shorter_than_the_reach(offset):
    assert _lengths(_section(offset).mid_surface()).min() > REACH


@pytest.mark.parametrize("offset", [0.0, 1e-6, 3e-6])
def test_the_foot_stays_on_the_web_axis_and_is_shared_with_the_skin(offset):
    mid = _section(offset).mid_surface()
    web = [s for s in mid.segments if s.name == "shear_web_1"]
    skin_points = {p for s in mid.segments if s.kind == "skin" for p in (s.start, s.end)}
    assert web
    for foot in (web[0].start, web[-1].end):
        # the web is not moved to the vertex: its foot keeps the web's own chord position
        assert mid.points[foot][0] == pytest.approx(offset, abs=1e-12)
        assert foot in skin_points


def test_the_cells_keep_their_area():
    beside, clear = _section(3e-6), _section(1e-5)
    assert len(beside.cells) == len(clear.cells) == 3
    assert sum(c.area for c in beside.cells) == pytest.approx(sum(c.area for c in clear.cells), rel=1e-8)


def test_a_vertex_outside_the_reach_is_kept():
    # the segment from the foot to the vertex is there, and is the shortest
    assert REACH < _lengths(_section(1e-5).mid_surface()).min() < 1.01e-5


@pytest.mark.parametrize("offset", [5e-9, -5e-9, 1e-7])
def test_a_caps_end_beside_a_vertex_takes_its_place_bg231(offset):
    """A skin cut at a cap's end inside a panel, no web near: a vertex within the solve
    tolerance of the cut is the cut, and one further off stays."""
    from implicit_geometry_kernel.contract import ShellMidlineStrip
    from implicit_geometry_kernel.contract.shell_midline_strip import StripBond
    from implicit_geometry_kernel.section.midlines.skin_split_footprints import split_skin_at_cap_footprints

    def split(at):
        skins = [ShellMidlineStrip(f"skin_{side}", "skin", np.c_[np.linspace(0.0, 1.0, 11), np.full(11, y)], SKIN,
                                   closed=False, skin_side=side)
                 for side, y in (("suction_surface", 0.1), ("pressure_surface", -0.1))]
        foot = np.array([[at, 0.1], [0.75, 0.1]])
        line = foot - [0.0, 0.006]
        cap = ShellMidlineStrip("spar_cap_suction_surface", "cap", line, 0.008, closed=False,
                                surface="suction_surface", bonds=(StripBond(skins[0].label, line, foot),))
        out = split_skin_at_cap_footprints((*skins, cap))
        arcs = [np.asarray(s.midline_twisted_pitch_axis_blade_frame) for s in out if s.skin_side == "suction_surface"]
        return arcs, min(np.linalg.norm(np.diff(a, axis=0), axis=1).min() for a in arcs)

    arcs, shortest = split(0.3 + offset)
    assert len(arcs) == 3
    assert shortest > 0.04  # the cap's other end halves a skin segment of 0.1
    # the cut itself has not moved to the vertex
    assert min(abs(a[0, 0] - (0.3 + offset)) for a in arcs) < 1e-12
    assert split(0.3 + 1e-5)[1] == pytest.approx(1e-5, rel=1e-6)


@pytest.mark.parametrize("past", [1e-8, 1e-7, 5e-7, 9e-7, 3e-6, -5e-7])
def test_a_cap_that_ends_a_hair_from_a_webs_foot_stays_bonded_to_the_skin_bg313(past):
    """The skin vertex at the cap's end gives way to the cut at the web's foot, and the cap's
    bond with it: the cut raised "a bond point is not a vertex of its strip". A numerics check."""
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    stations = [Station(z, 1.0, Airfoil.naca4("0024"), pitch_axis=0.3) for z in (0.0, 2.0)]

    def cut(web):
        blade = BladeGeometry(stations, "1B-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                              pitch_axis=0.3, trailing_edge="pinch", web_positions=(web,))
        return blade.section_at(1.0)

    def suction_feet(section):
        cap = next(w for w in section.walls_of("cap") if w.side == "suction")
        skin = {w.label: w.points[:, :2] for w in section.walls_of("skin")}
        return np.vstack([skin[host][on_skin] for host, (_on_cap, on_skin) in cap.bonds.items()])

    # the cap's aft end on the skin does not depend on the web, which stands plumb here
    end = suction_feet(cut(0.42))[:, 0].max()
    foot = max(cut(0.42).walls_of("web")[0].points[[0, -1], :2], key=lambda p: p[1])
    section = cut(0.42 + end - foot[0] + past)
    foot = max(section.walls_of("web")[0].points[[0, -1], :2], key=lambda p: p[1])
    feet = suction_feet(section)
    # to the solve tolerance of the skin's half loop, about one chord long
    assert np.linalg.norm(feet - foot, axis=1).min() == pytest.approx(3e-6 if past == 3e-6 else 0.0, abs=2e-8)
    shortest = min(np.linalg.norm(np.diff(w.points[:, :2], axis=0), axis=1).min() for w in section.walls)
    assert shortest > (2.9e-6 if past == 3e-6 else 1e-4)
    assert section.shell_graph().loop and section.mid_surface().segments
