"""Kernel GEOS gateway: ctypes ``libgeos_c``, WKB, numpy-backed 2-D types.

Offset and overlay stay GEOS (JTS C++). Robust predicates (decision 0048) are in
:mod:`~implicit_geometry_kernel.geos.predicates`. This package is the swap surface for a
C++ translation. Set ``GEOS_LIBRARY_PATH`` or install system/conda GEOS.
"""

from implicit_geometry_kernel.geos import lib
from implicit_geometry_kernel.geos.geom import (
    GeometryCollection,
    LineString,
    MultiPolygon,
    Point,
    Polygon,
    loads,
    signed_area,
)
from implicit_geometry_kernel.geos.polygon import INTEGRATION_METHODS, BOUNDARY_POLYGON_SUMS, boundary_polygon_centroid, boundary_polygon_sums
from implicit_geometry_kernel.geos.predicates import (
    incircle,
    orient2d,
    orientation,
    orientations,
    point_in_ring,
    points_in_edges,
    points_in_ring,
    segments_cross,
)
from implicit_geometry_kernel.geos.wkb import dumps

__all__ = [
    "INTEGRATION_METHODS",
    "GeometryCollection",
    "LineString",
    "MultiPolygon",
    "BOUNDARY_POLYGON_SUMS",
    "Point",
    "Polygon",
    "dumps",
    "incircle",
    "lib",
    "loads",
    "orient2d",
    "orientation",
    "orientations",
    "point_in_ring",
    "points_in_edges",
    "points_in_ring",
    "boundary_polygon_centroid",
    "boundary_polygon_sums",
    "segments_cross",
    "signed_area",
]
