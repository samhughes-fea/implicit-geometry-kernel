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


@pytest.mark.parametrize("twist_deg", [
    pytest.param(0.0, marks=pytest.mark.xfail(strict=True, reason="SG-044 (#285): flapwise end cores overlap the middle bays")),
    pytest.param(15.0, marks=pytest.mark.xfail(strict=True, reason="SG-045 (#286): twisted cap polygons self-intersect at the web")),
])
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
        assert boundary[k]["area"] == pytest.approx(area[k]["area"], rel=5e-3), k
