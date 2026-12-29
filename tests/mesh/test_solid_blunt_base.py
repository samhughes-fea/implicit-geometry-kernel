"""A trailing-edge wedge that ends on a blunt base (R14 Section 3.3; BG-246, BG-195).

The base is the face the outline ends in at a blunt trailing edge. Where it is lower than
two walls are thick the two skins close on each other before it, and the wedge of the
section solid mesh ends on the base's two corners; the section's regions part the two
skins by the medial axis of the outline there.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import solid_regions
from implicit_geometry_kernel.mesh import section_solid_mesh
from implicit_geometry_kernel.mesh.solid.blunt import base_corners, base_face
from implicit_geometry_kernel.mesh.solid.layer_areas import GivenAreas
from implicit_geometry_kernel.mesh.solid.section import _Loop
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: A mesh's area of a region may differ from the section's by this, m2: the round-off of the
#: regions' overlays and the chord error of a quadratic edge on the outline (1 mm2 of
#: regions of 400 mm2 and more).
AREA = 1.0e-6


def _foil(thickness: float, base: float, bulge: float = 0.0) -> Airfoil:
    """A NACA four-digit thickness form of unit chord with a blunt base ``base`` high that bulges aft by ``bulge``."""
    x = (1.0 - np.cos(np.linspace(0.0, np.pi, 81))) / 2.0
    y = 5.0 * thickness * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    y = y + 0.5 * base * x
    ring = np.r_[np.c_[x[::-1], y[::-1]], np.c_[x[1:], -y[1:]]]
    if bulge:
        v = np.array([-0.3, -0.1, 0.1, 0.3])
        aft = np.c_[1.0 + bulge * (1.0 - (2.0 * v) ** 2), base * v]
        ring = np.r_[aft[2:], ring, aft[:2]]
    return Airfoil(ring)


def _cut(kind: str, thickness: float, base: float, skin: float):
    stations = [Station(z, 1.0, _foil(thickness, base), pitch_axis=0.3) for z in (0.0, 6.0)]
    return BladeGeometry(stations, "2D-F-LC-0R", skin, 8e-3, 2e-3, web_positions=(0.18, 0.48), pitch_axis=0.3,
                         trailing_edge=kind).section_at(3.0)


def _walls(cut) -> dict[str, float]:
    return {r.name: float(r.area) for r in solid_regions(cut) if r.kind != "core"}


# the base's height over the skin's thickness: 1, 1.5, 1.5, 1, 0.5 and 2, on a thick and a thin aerofoil
BASES = [("pinch", 0.24, 3.0e-3, 3e-3), ("pinch", 0.12, 3.0e-3, 2e-3), ("medial", 0.12, 3.0e-3, 2e-3),
         ("medial", 0.24, 6.0e-3, 6e-3), ("pinch", 0.24, 1.5e-3, 3e-3), ("pinch", 0.24, 6.0e-3, 3e-3)]


@pytest.mark.parametrize("kind, thickness, base, skin", BASES)
def test_a_base_about_as_high_as_a_skin_is_thick_meshes_with_the_sections_areas_bg246(kind, thickness, base, skin):
    """The wedge ends on both corners of the base: no element is inside out, with sub-layers too, and each
    wall has the section's area. These sections were refused, or built with a triangle beside the base missing."""
    cut = _cut(kind, thickness, base, skin)
    split = {w.label: [1 / 3] * 3 for w in cut.walls if w.kind == "skin"}
    mesh = section_solid_mesh(cut, element_size=0.02, order=2, regions="walls", split=split)
    assert np.all(mesh.min_jacobians() > 0.0)
    areas = mesh.region_areas()
    for name, area in _walls(cut).items():
        assert abs(areas.get(name, 0.0) - area) <= AREA, name


@pytest.mark.parametrize("thickness, base, skin", [(0.4, 3.0e-3, 3e-3), (0.4, 6.0e-3, 6e-3), (0.3, 9.0e-3, 9e-3)])
def test_a_base_one_skin_high_on_a_thick_aerofoil_closes_on_both_corners_bg251(thickness, base, skin):
    """On a section 30 to 40 % thick with a base as high as a skin, both corners of the base are nearest one
    skin's mid-line. The wedge on the base was dropped for that, and the pinched edge left a triangle out."""
    cut = _cut("pinch", thickness, base, skin)
    mesh = section_solid_mesh(cut, element_size=0.02, order=2, regions="walls")
    assert np.all(mesh.min_jacobians() > 0.0)
    areas = mesh.region_areas()
    for name, area in _walls(cut).items():
        assert abs(areas.get(name, 0.0) - area) <= AREA, name


@pytest.mark.parametrize("kind, thickness, base, skin", [("medial", 0.3, 3.6e-3, 3e-3), ("medial", 0.4, 7.2e-3, 6e-3),
                                                         ("medial", 0.5, 3.6e-3, 3e-3), ("pinch", 0.5, 3.0e-3, 3e-3),
                                                         ("medial", 0.3, 4.5e-3, 3e-3), ("pinch", 0.4, 4.5e-3, 3e-3),
                                                         ("medial", 0.5, 3.3e-3, 3e-3), ("pinch", 0.5, 7.2e-3, 6e-3)])
def test_a_short_wide_wedge_is_found_from_the_base_bg251(kind, thickness, base, skin):
    """The walls of a thick section close only a few millimetres before a base about one skin high, between two
    samples or at an angle past the facing rule. These sections were refused, or a skin was 12 mm2 short. On the
    last four a hollow reaches the base and there is no wedge; on the last two of them the mid-line's corners
    at the base were rounded off."""
    cut = _cut(kind, thickness, base, skin)
    mesh = section_solid_mesh(cut, element_size=0.02, order=2, regions="walls")
    assert np.all(mesh.min_jacobians() > 0.0)
    areas = mesh.region_areas()
    for name, area in _walls(cut).items():
        assert abs(areas.get(name, 0.0) - area) <= AREA, name


@pytest.mark.parametrize("thickness, base, skin", [(0.06, 3.0e-3, 4e-3), (0.12, 2.0e-3, 4e-3)])
def test_a_bond_ends_on_the_base_of_a_slender_wedge_bg246(thickness, base, skin):
    """A wedge that stays thinner than two skins for many skin thicknesses still ends on its base: the bond
    has the section's area. Its elements ran on to the point where the two outer lines would meet."""
    cut = _cut("medial", thickness, base, skin)
    mesh = section_solid_mesh(cut, element_size=0.02, order=2, regions="walls")
    areas = mesh.region_areas()
    walls = _walls(cut)
    assert walls["trailing_edge_bond"] > 10.0 * AREA
    for name, area in walls.items():
        if "trailing_edge" in name:
            assert abs(areas.get(name, 0.0) - area) <= AREA, name


def test_a_bonded_edge_with_a_base_as_high_as_a_skin_has_no_folded_element_bg195():
    """The case of BG-195: a 6 mm base and 6 mm skins on a NACA 0018, at two element sizes."""
    cut = _cut("medial", 0.18, 6.0e-3, 6e-3)
    for size in (0.02, 0.005):
        mesh = section_solid_mesh(cut, element_size=size, order=2, regions="walls")
        assert np.all(mesh.min_jacobians() > 0.0)
        areas = mesh.region_areas()
        for name, area in _walls(cut).items():
            assert abs(areas.get(name, 0.0) - area) <= AREA, name


def test_a_low_base_leaves_each_trailing_skin_its_own_material_bg246():
    """The suction skin's mid-line turns into a base three skins high. The column through that joint parted
    the two skins and gave a strip of the suction skin, a tenth of it, to the pressure skin."""
    base, skin = 6.0e-3, 2e-3
    regions = {r.name: r for r in solid_regions(_cut("pinch", 0.12, base, skin))}
    suction, pressure = (regions[f"skin_{side}_surface:trailing_edge"] for side in ("suction", "pressure"))
    for region in (suction, pressure):
        assert len(getattr(region.polygon, "geoms", [region.polygon])) == 1
    # the section is symmetric but for the base, which is one skin's
    assert abs(suction.area - pressure.area) <= 2.0 * base * skin


def test_parts_that_share_an_edge_but_for_round_off_are_one_region_bg246():
    """GEOS 3.12.1 left the two parts of a trailing skin with one end of their shared edge 2e-11 m apart.
    Such parts are one; parts that meet at a point, or stand further apart than the tolerance, are not."""
    from implicit_geometry_kernel.blade.solid_regions import _rejoined
    from implicit_geometry_kernel.geos import Polygon

    tol, off = DEFAULT_TOLERANCES.coincident, 2e-11
    square = Polygon([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
    beside = [(1.0 + off, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0 + off)]
    for ring in (beside, beside[::-1], beside[2:] + beside[:2]):
        joined = _rejoined([square, Polygon(ring)], tol)
        assert len(joined) == 1 and joined[0].area == pytest.approx(2.0, abs=off * 2.0)
    at_a_point = Polygon([(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0)])
    apart = Polygon([(1.0 + 1e-6, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0 + 1e-6, 1.0)])
    assert len(_rejoined([square, at_a_point], tol)) == 2
    assert len(_rejoined([square, apart], tol)) == 2


@pytest.mark.parametrize("thickness, camber, power, skin", [(0.18, 0.04, 6, 3e-3), (0.18, 0.0, 6, 3e-3), (0.12, 0.03, 6, 2e-3)])
def test_a_bond_follows_a_cusped_trailing_edge_to_its_tip_bg250(thickness, camber, power, skin):
    """The two sides of a cusped aerofoil close on each other well before its tip and droop with the camber.
    The bond ran straight to the point where the skins' lines would meet and was a fifth short."""
    x = (1.0 - np.cos(np.linspace(0.0, np.pi, 121))) / 2.0
    y = 5.0 * thickness * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    y = y * (1.0 - x**power)                  # the thickness and its slope both vanish at the tip
    c = 4.0 * camber * x * (1.0 - x)
    af = Airfoil(np.r_[np.c_[x[::-1], (c + y)[::-1]], np.c_[x[1:], (c - y)[1:]]])
    stations = [Station(z, 1.0, af, pitch_axis=0.3) for z in (0.0, 6.0)]
    cut = BladeGeometry(stations, "2D-F-LC-0R", skin, 8e-3, 2e-3, web_positions=(0.18, 0.48), pitch_axis=0.3,
                        trailing_edge="medial").section_at(3.0)
    mesh = section_solid_mesh(cut, element_size=0.02, order=2, regions="walls")
    assert np.all(mesh.min_jacobians() > 0.0)
    areas = mesh.region_areas()
    walls = _walls(cut)
    assert walls["trailing_edge_bond"] > 20.0 * AREA
    for name, area in walls.items():
        if "trailing_edge" in name:
            assert abs(areas.get(name, 0.0) - area) <= AREA, name


@pytest.mark.parametrize("thickness", [0.5, 0.4])
def test_a_cap_that_ends_under_a_web_outside_its_own_run_has_its_area_bg252(thickness):
    """Each spar cap was 22 and 9 mm2 short: its end face stands under the web's foot past the end of the cap's
    own run, and the strip between the two was in no cap element."""
    cut = _cut("pinch", thickness, 9.0e-3, 9e-3)
    caps = {r.name: float(r.area) for r in solid_regions(cut) if r.kind == "cap"}
    areas = section_solid_mesh(cut, element_size=0.02, order=2, regions="walls").region_areas()
    assert len(caps) == 2
    for name, area in caps.items():
        assert abs(areas[name] - area) <= 2.0 * AREA, name


def test_base_corners_are_the_ends_of_a_base_bg251_bg319():
    """Two skins that share a base each end with a part of it: each has the corner of its own side. A skin that
    ends with the whole base has a corner at both ends of it. Points between the corners change nothing."""
    upper = np.array([(0.0, 2.0), (4.0, 1.5), (8.0, 1.0), (8.0, 0.0)])
    lower = upper[::-1] * (1.0, -1.0)
    turns = np.linspace(0.0, np.pi, 40)
    front = np.c_[-2.0 * np.sin(turns), -2.0 * np.cos(turns)]
    for bonds in ([], [np.array([(8.0, 0.0), (9.0, 0.0)])]):
        assert [base_corners([upper, lower, front], k, bonds, 0.1, np.pi / 6.0, 1e-9) for k in range(3)] == [[2], [1], []]
    more = np.insert(upper, 3, [(8.02, 0.7), (8.02, 0.3)], axis=0)
    assert base_corners([more, lower, front], 0, [], 0.1, np.pi / 6.0, 1e-9) == [2]
    whole = [np.vstack([upper[:3], lower[1:2]]), lower[1:], front]
    assert base_corners(whole, 0, [], 0.1, np.pi / 6.0, 1e-9) == [2]
    assert base_corners(whole, 0, [], 3.0, np.pi / 6.0, 1e-9) == []      # no longer than what counts as a stub
    # a skin that goes round a nose to its corner has no base there
    nose = np.vstack([np.c_[-np.sin(turns), np.cos(turns)], [(2.0, -1.0), (2.0, 1.0)]])
    assert base_corners([nose, nose[[-1, 0]]], 0, [], 0.1, np.pi / 6.0, 1e-9) == [len(nose) - 2]


@pytest.mark.parametrize("h, layers", [(0.05, 1), (0.02, 1), (0.02, 3)])
def test_a_base_two_pinched_skins_share_keeps_its_corners_bg319(h, layers):
    """A base that bulges aft has the point where the skins meet between its corners. Each corner has a column:
    each skin has the section's area at any element size, where up to 13 mm2 of 4260 was missing."""
    foil = _foil(0.3, 0.1, bulge=0.02)
    stations = [Station(0.0, 0.8, foil, pitch_axis=0.4), Station(6.0, 1.0, foil, pitch_axis=0.3)]
    cut = BladeGeometry(stations, "2D-F-LC-0R", 8e-3, 8e-3, 2e-3, web_positions=(0.18, 0.48), pitch_axis=0.3,
                        trailing_edge="pinch").section_at(4.0)
    split = {w.label: [1.0 / layers] * layers for w in cut.walls if w.kind == "skin"}
    mesh = section_solid_mesh(cut, element_size=h, split=split)
    assert np.all(mesh.min_jacobians() > 0.0)
    areas, section = mesh.region_areas(), _walls(cut)
    for name in ("skin_suction_surface:trailing_edge", "skin_pressure_surface:trailing_edge"):
        assert areas[name] == pytest.approx(section[name], abs=1.2 * AREA)      # R14.3: chords of the curved sides, 1.1 mm2 at 50 mm


def test_base_face_finds_the_corners_and_the_last_disc():
    """A wedge 10 long from 3 high to a base 1 high: the last disc touches both sides and the base's middle."""
    ring = np.array([[0.0, -1.5], [10.0, -0.5], [10.0, 0.5], [0.0, 1.5]])
    slope = np.hypot(10.0, 1.0)
    # the disc of radius r centred (10 - r, 0) touches the upper side where 1.5 - 0.1 (10 - r) = r slope / 10
    radius = 0.5 / (slope / 10.0 - 0.1)

    def depth(o, d):
        # along the axis from the base's middle the disc is known; off it the depth is less
        return radius - abs(float(o[1]))

    found = base_face(ring, np.array([9.0, 0.0]), np.array([1.0, 0.0]), 4.0, np.radians(30.0), 1e-3, depth)
    assert found is not None
    assert sorted((tuple(found.first), tuple(found.second))) == [(10.0, -0.5), (10.0, 0.5)]
    assert found.touch == pytest.approx([10.0, 0.0], abs=1e-9)
    assert found.centre == pytest.approx([10.0 - radius, 0.0], abs=1e-9)
    # a sharp tip has no base
    sharp = np.array([[0.0, -1.5], [10.0, 0.0], [0.0, 1.5]])
    assert base_face(np.vstack([sharp[:1], [[5.0, -0.75]], sharp[1:]]), np.array([9.0, 0.0]), np.array([1.0, 0.0]),
                     4.0, np.radians(30.0), 1e-3, depth) is None


def _rounded_base(base, r, skin):
    """A 30 % section of 1 m chord with a straight base whose two corners are cut by tangent arcs of radius ``r``."""
    x = (1.0 - np.cos(np.linspace(0.0, np.pi, 81))) / 2.0
    y = 5.0 * 0.3 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4) + 0.5 * base * x
    d = np.array([x[-1] - x[-2], y[-1] - y[-2]])
    a = float(np.arctan2(d[0], -d[1]))                       # the angle of the outward normal beside the base
    d = d / np.linalg.norm(d)
    cut_off = r * np.tan(0.5 * a)                            # the corner is cut by an arc tangent to both its sides
    centre = np.array([x[-1], y[-1]]) - cut_off * d - r * np.array([np.cos(a), np.sin(a)])
    s = np.r_[0.0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))]
    th = np.linspace(a, 0.0, 9)
    upper = np.r_[np.c_[x, y][s < s[-1] - cut_off], centre + r * np.c_[np.cos(th), np.sin(th)]]
    shape = Airfoil(np.r_[[[x[-1], 0.0]], upper[::-1], upper[1:] * [1.0, -1.0], [[x[-1], 0.0]]])
    return BladeGeometry([Station(z, 1.0, shape, pitch_axis=0.3) for z in (0.0, 6.0)], "2D-F-LC-0R", skin, 8e-3, 2e-3,
                         web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="medial").section_at(3.0)


def test_a_fold_at_an_elements_corner_is_refused_bg249(monkeypatch):
    """Without the bend's own columns, 8 mm elements at a base rounded at 10 mm on 20 mm skins fold two elements at
    a corner only: right at every Gauss point, and once returned with no error."""
    from implicit_geometry_kernel.mesh.solid import section

    monkeypatch.setattr(section, "tight_bends", lambda loop, turn: [])
    with pytest.raises(ValueError, match="2 elements .* inside out at a corner"):
        section_solid_mesh(_rounded_base(0.06, 0.010, 20e-3), element_size=0.008, order=2, regions="walls")


@pytest.mark.parametrize("base,r,skin", [(0.06, 0.010, 20e-3), (0.06, 0.010, 12e-3), (0.03, 0.004, 4e-3), (0.06, 1e-5, 12e-3)],
                         ids=["half the skin", "under the skin", "as the skin", "square"])
def test_a_base_rounded_tighter_than_the_skin_meshes_at_any_element_size_bg249(base, r, skin):
    """No element folds, and every region has the section's area, with elements coarser and finer than the skin."""
    cut = _rounded_base(base, r, skin)
    for h in (0.02, 0.008, 0.004):
        mesh = section_solid_mesh(cut, element_size=h, order=2, regions="walls")      # holds each region's area itself
        assert mesh.min_jacobians().min() > 0.0


def test_the_inner_faces_of_a_tight_bend_meet_where_two_straight_walls_do_bg249():
    """Two straight walls 90 degrees apart joined by an arc of the mid-line: the inner corner is the plain corner's."""
    from implicit_geometry_kernel.blade import inner_corner

    r, g = 0.004, 0.020                                       # mid-line radius under half the gauge
    th = np.linspace(0.0, 0.5 * np.pi, 40)
    arc = np.c_[r * np.sin(th), r * np.cos(th) - r]           # from (0, 0) along x, turning to -y at (r, -r)
    line = np.vstack([[[-0.1, 0.0], [-0.02, 0.0], [-1e-3, 0.0]], arc, [[r, -r - 1e-3], [r, -r - 0.02], [r, -0.1]]])
    before, after = line[:23], line[22:]
    n = np.array([-1.0, -1.0]) / np.sqrt(2.0)
    corner, back, ahead = inner_corner(before, after, n, g, g)
    assert np.allclose(corner, [r - 0.5 * g, -0.5 * g], atol=1e-12)
    assert min(back, ahead) > 0.0
    assert inner_corner(before, after, n, 0.5 * r, 0.5 * r) is None          # a wall thinner than the bend's radius


def _thick_layers(cut, depth, gap=None):
    """Layers ``depth`` deep in all round the base: a skin, and a core over the half of each trailing wall beside the base.

    With ``gap`` the skin stops that far (m) before the base's corners, inside the bends, and is not on the closure.
    """
    from implicit_geometry_kernel.structure import LayerExtent

    out = []
    for run in cut.shell_graph().loop:
        if "trailing_edge" not in run.name:
            continue
        P = np.asarray(run.points, float)
        skin, closure = float(sum(run.layer_thicknesses_m)), "closure" in run.name
        ends = P[-1, 0] > P[0, 0]                              # the run ends at the base
        half = (0.0, 1.0) if closure else (0.5, 1.0) if ends else (0.0, 0.5)
        out.append(LayerExtent("core@" + run.name, run.name, half, depth - skin, position=0, layer="core"))
        if gap is not None and closure:
            continue
        off = 0.0 if gap is None else gap / float(np.hypot(*np.diff(P, axis=0).T).sum())
        out.append(LayerExtent("skin@" + run.name, run.name, (0.0, 1.0 - off) if ends else (off, 1.0), skin, position=1, layer="skin"))
    return tuple(out)


@pytest.mark.parametrize("r,depth,gap", [(0.010, 0.030, None), (1e-5, 0.030, None), (0.010, 0.030, 4e-3), (0.010, 0.015, 4e-3)],
                         ids=["rounded", "square", "a skin that stops in the bend", "a skin that stops at the bend's end"])
def test_layers_deeper_than_a_bases_bend_meet_on_its_inner_corner_bg249(r, depth, gap):
    """A 4 mm skin with a core inside it, 15 or 30 mm deep together, round a base rounded at 10 mm: the mesh was refused,
    as folded or as thinner than two walls in more than one place. The mesher holds each layer's given area itself; here
    the innermost nodes about the base are held to the corner of two straight walls of that depth."""
    cut = _rounded_base(0.08, r, 4e-3)
    for h in (0.05, 0.01):
        mesh = section_solid_mesh(cut, element_size=h, order=2, regions="walls", extents=_thick_layers(cut, depth, gap))
        assert mesh.min_jacobians().min() > 0.0
    upper = next(q for q in cut.shell_graph().loop if q.name == "skin_suction_surface:trailing_edge")
    P = np.asarray(upper.points, float)[:, :2]
    k = int(np.argmin(np.abs(P[:, 0] - (P[:, 0].max() - 0.04))))
    along = (P[k + 1] - P[k]) / np.linalg.norm(P[k + 1] - P[k])
    normal = np.array([-along[1], along[0]])
    # the skin's inner face, moved in from its mid-line 2 mm deep, and the closure's, from the base at x = 0.7
    lines = np.array([normal, [1.0, 0.0]])
    corner = np.linalg.solve(lines, [normal @ P[k] - (depth - 2e-3), 0.7 - depth])
    # the straight line beside the bend stands for a skin that curves: over the 40 mm to it, a sagitta of 0.5 mm
    assert np.linalg.norm(np.asarray(mesh.nodes)[:, :2] - corner, axis=1).min() < 5e-4


def test_a_corner_of_the_outline_takes_nothing_off_the_area_check_bg302():
    """Equations: by (R14.14) an inner layer has less than no area at a corner. Straight-sided elements lose nothing
    there, so that share takes nothing off what the check allows them."""
    foil = _foil(0.3, 0.1, bulge=0.02)
    cut = BladeGeometry([Station(z, 1.0, foil, pitch_axis=0.3) for z in (0.0, 6.0)], "2D-F-LC-0R", 16e-3, 8e-3, 2e-3,
                        web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="pinch").section_at(3.0)
    loop = _Loop(cut.shell_graph())
    given = GivenAreas(loop, 0.01, [[] for _ in loop.runs], lambda k, a: [("in", 0.008), ("out", 0.008)])
    empty = SimpleNamespace(region=[], layer=[], element_areas=lambda: [])
    curved, straight = ({q[:2]: q[4] for q in given.misfits(empty, linear=on)} for on in (False, True))
    trailing = [q for q in curved if "trailing" in q[0]]
    assert len(trailing) == 4
    assert all(straight[q] >= curved[q] for q in trailing)
