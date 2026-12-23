<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.geos`

Kernel GEOS gateway: ctypes `libgeos_c`, WKB, numpy-backed 2-D types.

6 modules, 1,548 lines, 66 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.geos`

Kernel GEOS gateway: ctypes `libgeos_c`, WKB, numpy-backed 2-D types. Package, 53 lines, [source](../../../src/implicit_geometry_kernel/geos/__init__.py).

## `implicit_geometry_kernel.geos.geom`

Numpy-backed 2-D geometries. Module, 382 lines, [source](../../../src/implicit_geometry_kernel/geos/geom.py).

| Name | Kind | Summary |
|---|---|---|
| `signed_area` | function | Shoelace area of a ring. |
| `CoordinateSequence` | class | An `(n, 2)` coordinate array with the sequence protocol of a GEOS coordinate sequence. |
| `CoordinateSequence.xy` | property |  |
| `CoordinateSequence.hausdorff_distance` | method |  |
| `LinearRing` | class | A closed ring of coordinates (a polygon's shell or hole). |
| `LinearRing.xy` | property |  |
| `LinearRing.hausdorff_distance` | method |  |
| `Point` | class | A two-dimensional point. |
| `Point.xy` | property |  |
| `Point.is_empty` | property |  |
| `Point.coords` | property |  |
| `Point.bounds` | property |  |
| `Point.wkb` | property |  |
| `LineString` | class | An open polyline. |
| `LineString.is_empty` | property |  |
| `LineString.bounds` | property |  |
| `LineString.wkb` | property |  |
| `LineString.distance` | method |  |
| `Polygon` | class | A polygon with one shell and any number of holes, in NumPy arrays. |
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
| `MultiPolygon` | class | A collection of polygons; nested multipolygons are flattened. |
| `MultiPolygon.geoms` | property |  |
| `MultiPolygon.is_empty` | property |  |
| `MultiPolygon.area` | property |  |
| `MultiPolygon.bounds` | property |  |
| `MultiPolygon.is_valid` | property |  |
| `MultiPolygon.wkb` | property |  |
| `GeometryCollection` | class | A collection of geometries of any kind, as GEOS returns from an overlay. |
| `GeometryCollection.geoms` | property |  |
| `GeometryCollection.is_empty` | property |  |
| `GeometryCollection.area` | property |  |
| `GeometryCollection.wkb` | property |  |
| `loads` | function | The kernel geometry of a WKB byte string; empty bytes give an empty polygon. |

## `implicit_geometry_kernel.geos.lib`

ctypes binding to `libgeos_c`. Module, 459 lines, [source](../../../src/implicit_geometry_kernel/geos/lib.py).

| Name | Kind | Summary |
|---|---|---|
| `geos_version` | function | Version of the `libgeos_c` the kernel loaded, as GEOS reports it. |
| `library_path` | function | File path of the loaded `libgeos_c` (`""` when the system loader chose it). |
| `precision_grid` | function | The GEOS precision grid in force, in metres; `0.0` is floating precision. |
| `set_precision_grid` | function | Set the GEOS precision grid for this process; return the previous one. |
| `buffer` | function | WKB of the geometry `wkb` offset by `distance` (negative shrinks), with GEOS cap and join styles. |
| `intersection` | function | WKB of the intersection of two WKB geometries (on the precision grid in force). |
| `distance` | function | Minimum distance between two WKB geometries. |
| `difference` | function | WKB of `a` minus `b` (on the precision grid in force). |
| `unary_union` | function | WKB of the union of one WKB geometry or a list of them. |
| `make_valid` | function | WKB of a valid geometry covering the same points as `wkb` (GEOS `MakeValid`). |
| `is_valid` | function | Whether the WKB geometry is valid by the OGC rules. |
| `is_valid_reason` | function | GEOS's reason a WKB geometry is invalid, or `"Valid Geometry"`. |

## `implicit_geometry_kernel.geos.polygon`

Area and moments of a polygon: the one place the kernel evaluates the shoelace sums. Module, 95 lines, [source](../../../src/implicit_geometry_kernel/geos/polygon.py).

| Name | Kind | Summary |
|---|---|---|
| `boundary_polygon_sums` | function | Area and raw first and second moments of polygons, about the origin. |
| `boundary_polygon_centroid` | function | Centroid of one polygon's region. |

## `implicit_geometry_kernel.geos.predicates`

Robust geometric predicates: the sign of every combinatorial decision is exact. Module, 406 lines, [source](../../../src/implicit_geometry_kernel/geos/predicates.py).

| Name | Kind | Summary |
|---|---|---|
| `orientation` | function | Exact sign of the turn `a -> b -> c` in the plane. |
| `segments_cross` | function | Whether the open segments `a0a1` and `b0b1` cross at one interior point. |
| `orientations` | function | Exact signs of the turns `a -> b -> c` for arrays of points. |
| `points_in_edges` | function | Whether each point is inside the closed curves made of the edges `start -> end`. |
| `points_in_ring` | function | Whether each point is inside a ring (even-odd, exact; see `points_in_edges`). |
| `point_in_ring` | function | Whether one point is inside a ring (`points_in_ring`). |
| `orient2d` | function | Compiled `orientation`: exact sign of the turn `a -> b -> c`. |
| `incircle` | function | Exact sign of the in-circle determinant of `a, b, c` and `p`. |

## `implicit_geometry_kernel.geos.wkb`

ISO WKB bytes for 2-D kernel geometries: the encoder and a decoder that is handed its classes. Module, 153 lines, [source](../../../src/implicit_geometry_kernel/geos/wkb.py).

| Name | Kind | Summary |
|---|---|---|
| `dumps` | function | Little-endian ISO WKB of a kernel geometry (point, line string, polygon or multipolygon). |
| `decode` | function | Read a WKB byte string into the geometry classes given in `types`. |
