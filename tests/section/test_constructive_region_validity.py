"""Constructive section polygons are valid and disjoint, twisted or not (SG-045).

With ``is_valid`` always true, ``ensure_polygon`` never repaired a ring, and a twisted
spar cap or core whose Boolean left a bow-tie was passed on as it was. A Boolean with
it was unreliable: GEOS raised, or the kernel reported overlaps larger than the cap.
"""

from __future__ import annotations

import itertools
import math

import pytest

from implicit_geometry_kernel import Airfoil
from implicit_geometry_kernel.section import SectionGeometry, SectionOptions, SectionSpec, resolve_system_type
from implicit_geometry_kernel.section.boundary.cores import emit_constructive_polygons
from implicit_geometry_kernel.section.boundary.polygons import OPS

GAUGES = dict(skin_thickness=0.004, spar_cap_thickness=0.012, shear_web_thickness=0.005)


@pytest.mark.parametrize("key", ["4D-F-LC-0R", "5D-CN-LC-0R", "5C-CN-LC-0R", "2D-F-LC-0R"])
@pytest.mark.parametrize("twist_deg", [0.0, 15.0, 35.0])
def test_regions_are_valid_and_disjoint(key, twist_deg):
    airfoil = Airfoil.naca4("2412").to_sdf(chord=1.0, spacing="uniform")
    result = SectionGeometry(
        SectionSpec.from_kwargs(resolve_system_type(key), airfoil, twist_rad=math.radians(twist_deg), **GAUGES),
        SectionOptions(outputs=("properties",)),
    ).execute().get_results()
    polys = emit_constructive_polygons(result.section)
    for label, poly in polys.items():
        assert poly.is_valid, (label, OPS.explain_validity(poly))
    for a, b in itertools.combinations(polys, 2):
        overlap = float(getattr(OPS.intersection(polys[a], polys[b]), "area", 0.0))
        assert overlap <= 1e-10, (a, b, overlap)
