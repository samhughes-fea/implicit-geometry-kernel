"""ctypes libgeos_c wrapper: mitre inward offset and overlay on a box."""

from __future__ import annotations

from implicit_geometry_kernel.geos import lib as geos_lib
from implicit_geometry_kernel.geos.geom import Polygon
from implicit_geometry_kernel.geos.wkb import dumps, loads
from implicit_geometry_kernel.section.boundary.polygons import (
    OFFSET_JOIN_STYLE,
    OFFSET_MITRE_LIMIT,
    OFFSET_QUAD_SEGS,
    GeosPolygonOps,
)


def _box():
    return Polygon([(0.0, 0.0), (1.0, 0.0), (1.0, 0.4), (0.0, 0.4)])


def test_ctypes_mitre_inward_box_area():
    poly = _box()
    via_geos = loads(
        geos_lib.buffer(
            dumps(poly),
            -0.05,
            quad_segs=OFFSET_QUAD_SEGS,
            join_style=OFFSET_JOIN_STYLE,
            mitre_limit=OFFSET_MITRE_LIMIT,
        )
    )
    assert abs(via_geos.area - 0.9 * 0.3) < 1e-9


def test_ctypes_overlay_partition_box():
    poly = _box()
    clip = Polygon([(0.2, -0.1), (0.7, -0.1), (0.7, 0.5), (0.2, 0.5)])
    inter = loads(geos_lib.intersection(dumps(poly), dumps(clip)))
    diff = loads(geos_lib.difference(dumps(poly), dumps(clip)))
    assert abs(inter.area + diff.area - poly.area) < 1e-9


def test_geos_polygon_ops_is_the_production_engine():
    inner = GeosPolygonOps().offset_inward(_box(), 0.05)
    assert abs(inner.area - 0.9 * 0.3) < 1e-9


def test_ctypes_polygon_distance():
    a = Polygon([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
    b = Polygon([(2.0, 0.0), (3.0, 0.0), (3.0, 1.0), (2.0, 1.0)])
    assert abs(geos_lib.distance(dumps(a), dumps(b)) - 1.0) < 1e-9
    assert abs(GeosPolygonOps().distance(a, b) - 1.0) < 1e-9


def test_is_valid_reports_an_invalid_ring():
    """``GEOSisValid_r`` returns one byte; ``bool`` of any byte string was True (SG-045)."""
    bow_tie = Polygon([(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)])
    assert not geos_lib.is_valid(dumps(bow_tie))
    assert not bow_tie.is_valid
    assert geos_lib.is_valid(dumps(_box()))
    assert _box().is_valid


def test_wkb_reader_round_trips_rings_bit_for_bit():
    import numpy as np

    rng = np.random.default_rng(3)
    outer = np.c_[np.cos(np.linspace(0, 2 * np.pi, 41)[:-1]), np.sin(np.linspace(0, 2 * np.pi, 41)[:-1])]
    outer = outer + 1e-3 * rng.standard_normal(outer.shape)
    hole = 0.3 * outer[::-1]
    poly = loads(dumps(Polygon(outer, [hole])))
    np.testing.assert_array_equal(np.asarray(poly.exterior.coords)[:-1], outer)
    np.testing.assert_array_equal(np.asarray(poly.interiors[0].coords)[:-1], hole)


def test_wkb_reader_big_endian_and_z():
    import struct

    import numpy as np

    pts = [(0.0, 0.0, 9.0), (1.5, 0.0, 9.0), (1.5, 2.0, 9.0)]
    body = b"".join(struct.pack(">ddd", *p) for p in pts)
    line = loads(bytes([0]) + struct.pack(">II", 2 | 0x80000000, 3) + body)
    np.testing.assert_array_equal(np.asarray(line.coords), [p[:2] for p in pts])
