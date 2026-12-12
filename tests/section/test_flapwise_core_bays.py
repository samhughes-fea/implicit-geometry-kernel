"""Each core of a flapwise-web layout fills its own bay (SG-044).

The flapwise normal points to the leading edge, so the bay fore of the first web is
``n·p > c`` and the bay aft of the last web is ``n·p < c``. With the two half-planes
the wrong way round, the first and last cores also covered every middle bay and the
section properties counted those cores twice.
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


def _cores(key: str, twist_deg: float):
    airfoil = Airfoil.naca4("2412").to_sdf(chord=1.0, spacing="uniform")
    result = SectionGeometry(
        SectionSpec.from_kwargs(resolve_system_type(key), airfoil, twist_rad=math.radians(twist_deg), **GAUGES),
        SectionOptions(outputs=("properties",)),
    ).execute().get_results()
    polys = emit_constructive_polygons(result.section, chord_frame=True)
    cores = sorted((k for k in polys if k.startswith("sandwich_core_")), key=lambda k: int(k.rsplit("_", 1)[1]))
    webs = sorted((k for k in polys if k.startswith("shear_web_")), key=lambda k: int(k.rsplit("_", 1)[1]))
    return polys, cores, webs


@pytest.mark.parametrize("key", ["1A-F-LC-0R", "2D-F-LC-0R", "4D-F-LC-0R", "5D-F-LC-0R"])
@pytest.mark.parametrize("twist_deg", [0.0, 15.0])
def test_cores_are_disjoint_and_ordered_from_the_leading_edge(key, twist_deg):
    polys, cores, webs = _cores(key, twist_deg)
    assert len(cores) == len(webs) + 1
    for a, b in itertools.combinations(cores, 2):
        overlap = float(getattr(OPS.intersection(polys[a], polys[b]), "area", 0.0))
        assert overlap <= 1e-9 * float(polys[a].area), (a, b, overlap)
    # core k lies between web k-1 and web k along the chord
    x = [polys[k].centroid.x for k in cores]
    w = [polys[k].centroid.x for k in webs]
    assert x == sorted(x)
    for k, wx in enumerate(w):
        assert x[k] < wx < x[k + 1]
