"""Closure checks for the trailing edge as one set of regions (decision 0040, issue #282).

At every station the trailing edge is treated by exactly one region kind (a closure
on an aft-facing face, a bond behind the point where the stacks meet, or neither on a
sharp edge treated by the pinch), and that region joins the skin loop where the two
trailing-edge skins end, with no gap. The cut's solid regions (``SectionCut.solid_regions``,
plan L10) tile the section's material: no two overlap, together they are all of it,
and the trailing-edge treatment is a region of its own that meets both trailing-edge skins.
"""

import itertools

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.section.boundary import OPS, unary_union
from implicit_geometry_kernel.section.boundary.cores import emit_constructive_polygons
from implicit_geometry_kernel.section.boundary.labels import is_residual_label

CLOSURE, BOND = "trailing_edge_closure", "trailing_edge_bond"
#: a skin's region against the 1 mm band about its mid-line: the band's ends and the mid-line's
#: curvature leave under 1 % (R14 Section 3.4); the fault of BG-213 was 9 %
BAND_RTOL = 1.0e-2
#: points closer than this are one point to OpenCascade, in metres
CAD_COINCIDENT = 1.0e-7
SKINS = ("skin_suction_surface:trailing_edge", "skin_pressure_surface:trailing_edge")


@pytest.fixture(scope="module")
def geo():
    root = Airfoil.naca4("2430").with_te_thickness(0.08, spacing="cosine")
    mid = Airfoil.naca4("2424").with_te_thickness(0.03, spacing="cosine")
    stations = [Station(0.0, 2.0, root, pitch_axis=0.5),
                Station(3.0, 2.4, mid, pitch_axis=0.35, twist=8.0),
                Station(10.0, 1.0, Airfoil.naca4("2418"), pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.012, shear_web_thickness=0.005,
                         web_positions=(0.2, 0.5), pitch_axis=0.35, trailing_edge="medial")


ZS = tuple(float(z) for z in np.linspace(0.0, 10.0, 21))


def _runs(graph):
    return {r.name: r for r in (*graph.loop, *graph.webs, *graph.solids, *graph.branches)}


def test_each_station_has_one_trailing_edge_treatment_and_both_kinds_occur(geo):
    kinds = []
    for z in ZS:
        names = set(_runs(geo.section_at(z).shell_graph()))
        present = [k for k in (CLOSURE, BOND) if k in names]
        assert len(present) <= 1, f"z = {z}: {present}"
        kinds.append(present[0] if present else None)
    assert {CLOSURE, BOND} <= set(kinds)


@pytest.mark.parametrize("z", ZS)
def test_the_treatment_joins_the_loop_where_the_trailing_edge_skins_end(geo, z):
    graph = geo.section_at(z).shell_graph()
    runs = _runs(graph)
    scale = max(float(np.max(np.abs(np.asarray(r.points)[:, :2]))) for r in graph.loop)
    ends = [np.asarray(runs[s].points)[:, :2] for s in SKINS]
    if CLOSURE in runs:
        # the closure is a loop partition between the two skins: its ends are theirs
        c = np.asarray(runs[CLOSURE].points)[:, :2]
        for end in (c[0], c[-1]):
            assert min(float(np.min(np.linalg.norm(e[[0, -1]] - end, axis=1))) for e in ends) <= 1e-12 * scale
    if BOND in runs:
        # the bond starts at the junction where both trailing-edge skins end
        start = np.asarray(runs[BOND].points)[0, :2]
        for e in ends:
            assert float(np.min(np.linalg.norm(e[[0, -1]] - start, axis=1))) <= 1e-12 * scale


@pytest.mark.parametrize("z", ZS[::4])
def test_the_solid_regions_tile_the_section_and_hold_the_treatment(geo, z):
    cut = geo.section_at(z)
    regions = cut.solid_regions()
    by_name = {r.name: r for r in regions}
    assert len(by_name) == len(regions)
    chord_area = cut.chord ** 2
    for a, b in itertools.combinations(regions, 2):
        overlap = float(getattr(OPS.intersection(a.polygon, b.polygon), "area", 0.0))
        assert overlap <= 1e-12 * chord_area, (a.name, b.name, overlap)
    material = unary_union([v for k, v in emit_constructive_polygons(cut.host).items() if not is_residual_label(k)])
    assert sum(r.area for r in regions) == pytest.approx(float(material.area) / cut.scale ** 2, rel=1e-9)
    graph_runs = set(_runs(cut.shell_graph()))
    for kind in (CLOSURE, BOND):
        if kind in graph_runs:
            region = by_name[kind]
            assert region.area > 0.0
            for skin in SKINS:
                assert OPS.distance(region.polygon, by_name[skin].polygon) <= 1e-12 * cut.chord
    for r in regions:
        assert r.polygon.is_valid and r.layers  # layer keys, never a laminate


def _spikes(region):
    """Repeated vertices and zero-width spikes (``p, q, p``) in a region's rings."""
    found = 0
    for part in getattr(region.polygon, "geoms", None) or (region.polygon,):
        for ring in (part.exterior, *part.interiors):
            c = np.asarray(ring.coords, float)[:-1, :2]
            n = len(c)
            found += sum(np.linalg.norm(c[k] - c[k - 1]) <= 1e-9 or np.linalg.norm(c[k - 1] - c[(k + 1) % n]) <= 1e-9
                         for k in range(n))
    return found


@pytest.mark.parametrize("layout", ["2D-F-LC-0R", "5D-F-LE-0R"])
def test_regions_have_no_zero_width_spikes(layout):
    """BG-104: a pinched trailing-edge skin region ran out to a vertex and straight back."""
    stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), pitch_axis=0.3),
                Station(4.0, 0.7, Airfoil.naca4("2412"), pitch_axis=0.3)]
    pinch = BladeGeometry(stations, layout, 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                          pitch_axis=0.3, trailing_edge="pinch")
    for z in (0.5, 2.0):
        cut = pinch.section_at(z)
        regions = cut.solid_regions()
        assert [r.name for r in regions if _spikes(r)] == []
        material = unary_union([v for k, v in emit_constructive_polygons(cut.host, chord_frame=True).items()
                                if not is_residual_label(str(k))])
        assert sum(r.area for r in regions) == pytest.approx(material.area * 1.0, rel=1e-9)


def test_a_sliver_hole_is_dropped_with_the_spikes():
    """BG-108: a zero-area hole ``q, p, q'`` left by the overlay next to a repeated vertex.

    Cleaning the outer ring (dropping the repeated vertex) used to keep the sliver hole,
    which then touched the outer ring: an invalid polygon. Which side of the rounding
    the overlay lands on depends on the CPU's NumPy kernels, so the section test at
    z = 6 failed only on some CI runners; these are its coordinates.
    """
    import importlib

    from implicit_geometry_kernel.geos.geom import Polygon

    despike = importlib.import_module("implicit_geometry_kernel.blade.solid_regions")._despike
    v0 = (-0.2673298561844047, -0.13982123267825886)
    v1, v1b = (-0.2665015411386335, -0.13387868320981106), (-0.2665015411386335, -0.13387868320981103)
    v3 = (-0.270117720330015, -0.13337463429135787)
    q, qb = (-0.26691569866151904, -0.13382095497223442), (-0.26691569866151904, -0.13382095497223445)
    poly = Polygon([v0, v1, v1b, v3, (-0.30, -0.12), (-0.30, -0.145), v0], [[q, v1, qb, q]])
    assert poly.is_valid
    out = despike(poly)
    assert out.is_valid
    assert len(out.interiors) == 0
    assert out.area == pytest.approx(poly.area, rel=1e-12)


def test_a_trailing_edge_skin_that_curves_across_the_tips_column_keeps_its_material_bg213():
    # a NACA 9806's pressure skin hooks up to a sharp tip. Caps thirty skins thick set the reach of
    # the partitions' bands, and a straight column through the tip, that long, cut the hooked
    # skin: 9 % of it was given to the other skin (BG-213)
    foil = Airfoil.naca4("9806")
    blade = BladeGeometry([Station(0.0, 1.4, foil, pitch_axis=0.3), Station(6.0, 1.2, foil, pitch_axis=0.3)],
                          "2D-F-LC-0R", 0.001, spar_cap_thickness=0.03, shear_web_thickness=0.004,
                          pitch_axis=0.3, trailing_edge="medial")
    cut = blade.section_at(2.5)
    runs = _runs(cut.shell_graph())
    regions = {r.name: r for r in cut.solid_regions()}
    for name in SKINS:
        mid_line = np.asarray(runs[name].points, float)[:, :2]
        band = 0.001 * float(np.linalg.norm(np.diff(mid_line, axis=0), axis=1).sum())
        # the skin's region is the band about its own mid-line, 1 mm thick
        assert regions[name].area == pytest.approx(band, rel=BAND_RTOL)


@pytest.mark.parametrize("digits, skin", [("0009", 0.003), ("0012", 0.003), ("0012", 0.006), ("0018", 0.006)])
def test_the_two_skins_of_a_symmetric_sharp_edge_have_the_same_region_bg269(digits, skin):
    """The tail past the joint of the two mid-lines went to one skin: 0.5 % between the two on the first section, and
    on the third the tail is longer than the partitions' bands reach."""
    foil = Airfoil.naca4(digits)
    ends = [Station(z, 1.0, foil, pitch_axis=0.3) for z in (0.0, 2.0)]
    cut = BladeGeometry(ends, "2D-F-LC-0R", skin, 0.004, 0.002, pitch_axis=0.3, trailing_edge="pinch").section_at(1.0)
    regions = {r.name: r for r in cut.solid_regions()}
    upper, lower = (regions[name] for name in SKINS)
    assert upper.area == pytest.approx(lower.area, rel=1e-6)
    assert len(upper.rings()) == len(lower.rings()) == 1
    for region, side in ((upper, 1.0), (lower, -1.0)):
        assert (side * region.rings()[0][:, 1]).min() >= -1e-6      # the chord is the medial axis


@pytest.mark.parametrize("layout, trailing_edge, z", [
    ("0A-LC-0R", "pinch", 1.445068359375), ("0A-LC-0R", "medial", 3.1), ("2D-F-LC-0R", "medial", 2.0),
    ("5D-F-LE-0R", "pinch", 1.445068359375), ("5D-F-LE-0R", "medial", 3.1)])
def test_the_line_between_the_skins_starts_at_the_corner_of_their_inner_faces_bg316(layout, trailing_edge, z):
    """The line missed the corner by up to 0.2 um and left an edge that long. A CAD kernel takes points closer than
    0.1 um as one (OpenCascade's Precision::Confusion), so no region may have a shorter edge."""
    ends = [Station(0.0, 1.2, Airfoil.naca4("0024"), pitch_axis=0.3),
            Station(4.0, 0.7, Airfoil.naca4("2412"), pitch_axis=0.3)]
    cut = BladeGeometry(ends, layout, 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006, pitch_axis=0.3,
                        trailing_edge=trailing_edge).section_at(z)
    for region in cut.solid_regions():
        for ring in region.rings():
            edges = np.linalg.norm(np.diff(np.asarray(ring, float)[:, :2], axis=0), axis=1)
            assert edges.min() > CAD_COINCIDENT, region.name
