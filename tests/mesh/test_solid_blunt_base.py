"""A trailing-edge wedge that ends on a blunt base (R14 Section 3.3; BG-246, BG-195).

The base is the face the outline ends in at a blunt trailing edge. Where it is lower than
two walls are thick the two skins close on each other before it, and the wedge of the
section solid mesh ends on the base's two corners; the section's regions part the two
skins by the medial axis of the outline there.
"""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import solid_regions
from implicit_geometry_kernel.mesh import section_solid_mesh
from implicit_geometry_kernel.mesh.solid.blunt import base_face
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: A mesh's area of a region may differ from the section's by this, m2: the round-off of the
#: regions' overlays and the chord error of a quadratic edge on the outline (1 mm2 of
#: regions of 400 mm2 and more).
AREA = 1.0e-6


def _foil(thickness: float, base: float) -> Airfoil:
    """A NACA four-digit thickness form of unit chord with a blunt base ``base`` high."""
    x = (1.0 - np.cos(np.linspace(0.0, np.pi, 81))) / 2.0
    y = 5.0 * thickness * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    y = y + 0.5 * base * x
    return Airfoil(np.r_[np.c_[x[::-1], y[::-1]], np.c_[x[1:], -y[1:]]])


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
                                                         ("medial", 0.3, 4.5e-3, 3e-3), ("pinch", 0.4, 4.5e-3, 3e-3)])
def test_a_short_wide_wedge_is_found_from_the_base_bg251(kind, thickness, base, skin):
    """The walls of a thick section close only a few millimetres before a base about one skin high, between two
    samples or at an angle past the facing rule. These sections were refused, or a skin was 12 mm2 short. On the
    last two a hollow reaches the base, and there is no wedge."""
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


def test_a_fold_at_an_elements_corner_is_refused_bg249():
    """A base rounded at 10 mm on 20 mm skins: with 8 mm elements two elements were folded at a corner and right at
    every Gauss point, and the mesh was returned with no error. Elements as large as the wall are right."""
    x = (1.0 - np.cos(np.linspace(0.0, np.pi, 81))) / 2.0
    y = 5.0 * 0.3 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4) + 0.03 * x
    d = np.array([x[-1] - x[-2], y[-1] - y[-2]])
    a = float(np.arctan2(d[0], -d[1]))                       # the angle of the outward normal beside the base
    d, r = d / np.linalg.norm(d), 0.010
    cut_off = r * np.tan(0.5 * a)                            # the corner is cut by an arc tangent to both its sides
    centre = np.array([x[-1], y[-1]]) - cut_off * d - r * np.array([np.cos(a), np.sin(a)])
    s = np.r_[0.0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))]
    th = np.linspace(a, 0.0, 9)
    upper = np.r_[np.c_[x, y][s < s[-1] - cut_off], centre + r * np.c_[np.cos(th), np.sin(th)]]
    shape = Airfoil(np.r_[[[x[-1], 0.0]], upper[::-1], upper[1:] * [1.0, -1.0], [[x[-1], 0.0]]])
    cut = BladeGeometry([Station(z, 1.0, shape, pitch_axis=0.3) for z in (0.0, 6.0)], "2D-F-LC-0R", 20e-3, 8e-3, 2e-3,
                        web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="medial").section_at(3.0)
    assert section_solid_mesh(cut, element_size=0.02, order=2, regions="walls").min_jacobians().min() > 0.0
    with pytest.raises(ValueError, match="2 elements .* inside out at a corner"):
        section_solid_mesh(cut, element_size=0.008, order=2, regions="walls")


@pytest.mark.parametrize("kind", ["pinch", "medial"])
@pytest.mark.parametrize("base", [4.676e-3, 4.6808e-3, 4.686e-3, 4.701e-3, 4.721e-3])
def test_a_base_just_as_deep_as_a_skin_has_no_folded_element_bg331(kind, base):
    """Code to code: the last disc on the base is a skin's thickness in radius, from 5 um under to 40 um over.

    The wedge began behind that disc's centre, where the base's own columns begin, and crossed them.
    """
    cut = _cut(kind, 0.21, base, 3e-3)
    mesh = section_solid_mesh(cut, element_size=0.02, order=2, regions="walls")
    got, want = mesh.region_areas(), _walls(cut)
    assert mesh.min_jacobians().min() > 0.0
    assert {name: got.get(name, 0.0) for name in want} == pytest.approx(want, abs=AREA)


@pytest.mark.parametrize("seed", range(4))
def test_blunt_bases_near_one_and_two_skins_high_mesh_bg331(seed):
    """Code to code: random sections, half with a base within 2 % of one or two skins high and half anywhere between."""
    rng = np.random.default_rng([331, seed])
    for near in (True, False, True, False):
        skin, thickness = rng.uniform(2e-3, 5e-3), rng.uniform(0.12, 0.40)
        base = skin * (rng.integers(1, 3) + rng.uniform(-0.02, 0.02) if near else rng.uniform(0.9, 2.1))
        cut = _cut(("pinch", "medial")[int(rng.integers(2))], thickness, base, skin)
        mesh = section_solid_mesh(cut, element_size=0.02, order=2, regions="walls")
        got, want = mesh.region_areas(), _walls(cut)
        assert mesh.min_jacobians().min() > 0.0, (thickness, base, skin)
        assert {name: got.get(name, 0.0) for name in want} == pytest.approx(want, abs=AREA), (thickness, base, skin)
