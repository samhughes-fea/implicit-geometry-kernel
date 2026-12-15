<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.geos`

Kernel GEOS gateway: ctypes `libgeos_c`, WKB, numpy-backed 2-D types.

4 modules, 871 lines, 51 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.geos`

Kernel GEOS gateway: ctypes `libgeos_c`, WKB, numpy-backed 2-D types. Package, 26 lines, [source](../../../src/implicit_geometry_kernel/geos/__init__.py).

## `implicit_geometry_kernel.geos.geom`

Numpy-backed 2-D geometries. Module, 351 lines, [source](../../../src/implicit_geometry_kernel/geos/geom.py).

| Name | Kind | Summary |
|---|---|---|
| `signed_area` | function | Shoelace area of a ring. |
| `CoordinateSequence` | class |  |
| `CoordinateSequence.xy` | property |  |
| `CoordinateSequence.hausdorff_distance` | method |  |
| `LinearRing` | class |  |
| `LinearRing.xy` | property |  |
| `LinearRing.hausdorff_distance` | method |  |
| `Point` | class |  |
| `Point.xy` | property |  |
| `Point.is_empty` | property |  |
| `Point.coords` | property |  |
| `Point.bounds` | property |  |
| `Point.wkb` | property |  |
| `LineString` | class |  |
| `LineString.is_empty` | property |  |
| `LineString.bounds` | property |  |
| `LineString.wkb` | property |  |
| `LineString.distance` | method |  |
| `Polygon` | class |  |
| `Polygon.exterior` | property |  |
| `Polygon.interiors` | property |  |
| `Polygon.is_empty` | property |  |
| `Polygon.area` | property |  |
| `Polygon.bounds` | property |  |
| `Polygon.is_valid` | property |  |
| `Polygon.centroid` | property |  |
| `Polygon.representative_point` | method | A point on the surface (inward of the first exterior edge). |
| `Polygon.wkb` | property |  |
| `Polygon.contains` | method |  |
| `MultiPolygon` | class |  |
| `MultiPolygon.geoms` | property |  |
| `MultiPolygon.is_empty` | property |  |
| `MultiPolygon.area` | property |  |
| `MultiPolygon.bounds` | property |  |
| `MultiPolygon.is_valid` | property |  |
| `MultiPolygon.wkb` | property |  |
| `GeometryCollection` | class |  |
| `GeometryCollection.geoms` | property |  |
| `GeometryCollection.is_empty` | property |  |
| `GeometryCollection.area` | property |  |
| `GeometryCollection.wkb` | property |  |

## `implicit_geometry_kernel.geos.lib`

ctypes binding to `libgeos_c`. Module, 348 lines, [source](../../../src/implicit_geometry_kernel/geos/lib.py).

| Name | Kind | Summary |
|---|---|---|
| `buffer` | function |  |
| `intersection` | function |  |
| `distance` | function |  |
| `difference` | function |  |
| `unary_union` | function |  |
| `make_valid` | function |  |
| `is_valid` | function |  |
| `is_valid_reason` | function |  |

## `implicit_geometry_kernel.geos.wkb`

Little-endian ISO WKB for 2-D kernel geometries. Module, 146 lines, [source](../../../src/implicit_geometry_kernel/geos/wkb.py).

| Name | Kind | Summary |
|---|---|---|
| `dumps` | function |  |
| `loads` | function |  |
