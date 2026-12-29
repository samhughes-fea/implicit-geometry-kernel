"""Closure checks for section regions that tile the section (decision 0042).

The material of one station is one set of regions, each an interval in ``(a, n)`` of
its host. They tile the section: their union is the outer mould line and their areas
add to its area, with no overlap. Both property integration methods, boundary
integration by Green's theorem (shoelace on the polygon edges, backend ``"hybrid"``)
and area integration on the SDF (backend ``"quadtree"``), read that one set and agree
label by label (to the quadtree's resolution).
"""

import numpy as np
import pytest

shapely = pytest.importorskip("shapely")
affinity = pytest.importorskip("shapely.affinity")

from implicit_geometry_kernel.catalogue import resolve_system_type  # noqa: E402
from implicit_geometry_kernel.sdf.shapes.airfoil import AirfoilSDF  # noqa: E402
from implicit_geometry_kernel.section.assembly import build_section_view  # noqa: E402
from implicit_geometry_kernel.section.boundary.cores import emit_constructive_polygons  # noqa: E402
from implicit_geometry_kernel.section.boundary.labels import is_constructive_label  # noqa: E402
from implicit_geometry_kernel.section.properties.backend import quadtree_spec_for_airfoil  # noqa: E402
from implicit_geometry_kernel.section.properties.compute import compute_section_properties  # noqa: E402

LAYOUT = "2D-F-LC-0R"
AIRFOIL = AirfoilSDF.from_naca("2412", n_points=200, chord=1.0)


def _section(twist_deg):
    return build_section_view(AIRFOIL, resolve_system_type(LAYOUT), twist_angle_rad=np.radians(twist_deg))


def _regions(twist_deg):
    return {k: shapely.from_wkb(p.wkb) for k, p in emit_constructive_polygons(_section(twist_deg)).items()}


def _oml_area():
    return float(shapely.Polygon(np.asarray(AIRFOIL.vertices, float)).area)


def test_the_regions_cover_the_section():
    union = shapely.union_all(list(_regions(0.0).values()))
    assert union.area == pytest.approx(_oml_area(), rel=1e-9)


@pytest.mark.parametrize("twist_deg", [0.0, 15.0])
def test_region_areas_add_to_the_section(twist_deg):
    regions = _regions(twist_deg)
    assert sum(r.area for r in regions.values()) == pytest.approx(_oml_area(), rel=1e-6)


def test_both_integration_methods_agree_label_by_label():
    section = _section(0.0)
    spec = quadtree_spec_for_airfoil(AIRFOIL, chord=1.0, max_depth=7)
    boundary, _ = compute_section_properties(section, backend="hybrid", quadtree_spec=spec, airfoil_for_spec=AIRFOIL)
    area, _ = compute_section_properties(section, backend="quadtree", quadtree_spec=spec, airfoil_for_spec=AIRFOIL)
    labels = [k for k in boundary if is_constructive_label(k) and k in area and area[k]["area"] > 1e-5]
    assert labels
    for k in labels:
        assert boundary[k]["area"] == pytest.approx(area[k]["area"], rel=5e-3), k  # R7.8: quadtree at depth 7


@pytest.mark.parametrize("twist_deg", [0.0, 15.0])
def test_label_ties_of_the_field_are_the_edges_between_regions(twist_deg):
    # Decision 0056, plan row LV4: the pairs of members whose labels tie in the
    # section's material field are exactly the pairs of regions that share an edge
    # in the boundary method. A missing pair is a gap or a buried member; an extra
    # one is a member the polygons do not show.
    from implicit_geometry_kernel.sdf import label_ties

    section = _section(twist_deg)
    regions = _regions(twist_deg)
    names = {spec.id: spec.name for spec in section.structure.table}
    edges = set()
    keys = sorted(regions)
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            # Shared length, robust to the round-off that twisting leaves between
            # edges that should coincide: the area of a thin band about one region.
            if regions[a].buffer(1e-7).intersection(regions[b]).area / 1e-7 > 1e-4:
                edges.add((a, b))
    # The structure's fields are in the untwisted frame; the polygons are twisted.
    untwisted = [affinity.rotate(r, -twist_deg, origin=(0.0, 0.0)) for r in regions.values()]
    h = 0.001
    x0, y0, x1, y1 = np.asarray(shapely.union_all(untwisted).bounds) + np.array([-0.01, -0.01, 0.01, 0.01])
    X, Y = np.meshgrid(np.arange(x0, x1, h), np.arange(y0, y1, h))
    pts = np.column_stack([X.ravel(), Y.ravel(), np.zeros(X.size)])
    material = section.structure.material
    pts = pts[material.evaluate(pts).phi < 0.0]
    ties = label_ties(material, pts, h)
    pairs = {tuple(sorted((names[a], names[b]))) for a, b in ties.pairs() if a >= 0 and b >= 0}
    assert pairs == edges


@pytest.mark.parametrize("parameter, value, n", [("spar_cap_thickness", 0.02, 1000), ("shear_web_thickness", 0.006, 1500)])
def test_region_rates_of_the_field_equal_those_of_the_boundary_method(parameter, value, n):
    # Decision 0056, plan row LV5 (R4.36): the design rate of each region's area and
    # first moment, read from the material field alone by Hadamard's formula on its
    # zero set and label lines, equals the central difference of the boundary
    # method's polygons, label by label. Regions the parameter does not touch have
    # no rate in either.
    from implicit_geometry_kernel.sdf import label_rates

    h = 1e-4

    def section(p):
        return build_section_view(AIRFOIL, resolve_system_type(LAYOUT), twist_angle_rad=0.0, **{parameter: p})

    def regions(p):
        return {k: shapely.from_wkb(q.wkb) for k, q in emit_constructive_polygons(section(p)).items()}

    base, plus, minus = section(value), section(value + h), section(value - h)
    names = {spec.id: spec.name for spec in base.structure.table}
    rates = label_rates(base.structure.material, plus.structure.material, minus.structure.material, h,
                        (-0.02, 1.02, -0.12, 0.12), n=n)
    above, below = regions(value + h), regions(value - h)
    assert {names[v] for v in rates.labels} == set(above) == set(below)
    moving = 0
    for v in rates.labels:
        name = names[v]
        area = (above[name].area - below[name].area) / (2 * h)
        first = (above[name].area * above[name].centroid.x - below[name].area * below[name].centroid.x) / (2 * h)
        assert rates.of(v)["area"] == pytest.approx(area, abs=1e-3), name  # R4.7: grid error
        assert rates.of(v)["first"][0] == pytest.approx(first, abs=5e-4), name  # R4.7: grid error
        moving += abs(area) > 0.01
    assert moving >= 3
    assert rates.area.sum() == pytest.approx(0.0, abs=1e-3), "the outer mould line does not move"  # R4.7: grid error


@pytest.mark.parametrize("tilt", [(5.0, 5.0), (15.0, 5.0), (5.0, 2.0)])
def test_a_leaning_web_ends_on_the_cap_and_leaves_it_whole_bg272(tilt):
    """A leaning web ends on the cap's inner face: the cap is whole, and no region is in pieces.

    The web went through the cap and parted it, and the regions named a triangle of the cap
    beyond the leaning web after the wrong partition. Decision 0060 leaves nothing to part.
    """
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
    from implicit_geometry_kernel.blade.solid_regions import constructive_polygons

    stations = [Station(z, 1.0, Airfoil.naca4("0024"), pitch_axis=0.3) for z in (0.0, 6.0)]
    cut = BladeGeometry(stations, LAYOUT, 3e-3, 8e-3, 2e-3, web_positions=(0.18, 0.48), pitch_axis=0.3,
                        trailing_edge="pinch", cap_windows=((0.18, 0.48),) * 2, web_tilt_deg=tilt).section_at(3.0)
    polygons = {label: shapely.from_wkb(p.wkb) for label, p in constructive_polygons(cut).items()}
    caps = [p for label, p in polygons.items() if label.startswith("spar_cap_")]
    webs = [p for label, p in polygons.items() if label.startswith("shear_web_")]
    assert len(caps) == len(webs) == 2
    assert all(cap.geom_type == "Polygon" for cap in caps)
    for r in cut.solid_regions():
        if r.name.startswith("spar_cap_"):                    # 1 nm closes the round-off crack between a skin and a cap
            assert shapely.from_wkb(r.polygon.wkb).buffer(1e-9).geom_type == "Polygon", r.name
    for web in webs:
        assert min(web.distance(cap) for cap in caps) < 1e-9          # it stands on a cap
        assert sum(web.intersection(cap).area for cap in caps) == pytest.approx(0.0, abs=1e-15)
