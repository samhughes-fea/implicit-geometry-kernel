"""Section integrals taken round the boundary (Green's theorem): one of the two methods.

In: closed curves, as polygons, splines or offset families, and for a thin wall a
mid-line with a thickness. Out: areas, first and second moments and their
sensitivities, exact for the curve given. Nothing here imports
``integration.area``: the two methods of decision 0042 are independent, so one can
check the other.
"""

from __future__ import annotations

from implicit_geometry_kernel.integration.boundary.shoelace import (
    ring_sums_S,
    section_properties_S,
    section_properties_Sprime,
    validate_and_orient_polygon,
)
from implicit_geometry_kernel.integration.boundary.green import (
    ClosedSpline,
    PolygonCurve,
    SecondMomentTensor,
    exact_second_moments,
    moment_sensitivity,
    raw_moments,
    tensor_sensitivity,
)
from implicit_geometry_kernel.integration.boundary.offset_boundary import (
    BoundaryPath,
    BoundaryTagger,
    OffsetFamily,
    polygon_path,
)
from implicit_geometry_kernel.integration.boundary.thin_wall import (
    ThinWallIntegrals,
    as_strips,
    strip_integrals,
    thin_wall_integrals,
)

__all__ = [
    "BoundaryPath",
    "BoundaryTagger",
    "ClosedSpline",
    "OffsetFamily",
    "PolygonCurve",
    "SecondMomentTensor",
    "ThinWallIntegrals",
    "as_strips",
    "exact_second_moments",
    "moment_sensitivity",
    "polygon_path",
    "raw_moments",
    "ring_sums_S",
    "section_properties_S",
    "section_properties_Sprime",
    "strip_integrals",
    "tensor_sensitivity",
    "thin_wall_integrals",
    "validate_and_orient_polygon",
]
