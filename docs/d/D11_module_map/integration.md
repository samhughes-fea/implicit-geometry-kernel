<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.integration`

Area and moment integrals of 2-D regions, by two independent methods.

18 modules, 3,470 lines, 75 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.integration`

Area and moment integrals of 2-D regions, by two independent methods. Package, 104 lines, [source](../../../src/implicit_geometry_kernel/integration/__init__.py).

## `implicit_geometry_kernel.integration.area`

Section integrals taken over the area (adaptive quadtree on a signed-distance field): one of the two methods. Package, 75 lines, [source](../../../src/implicit_geometry_kernel/integration/area/__init__.py).

## `implicit_geometry_kernel.integration.area.build`

Build 2-D area meshes from scalar field samplers. Module, 36 lines, [source](../../../src/implicit_geometry_kernel/integration/area/build.py).

| Name | Kind | Summary |
|---|---|---|
| `build_area_mesh_2d` | function | Refine a quadtree on `phi_sampler` and optionally extract the φ=0 contour. |
| `build_area_meshes_2d` | function | Build one quadtree mesh per named scalar field on the same domain spec. |

## `implicit_geometry_kernel.integration.area.contour`

Contour helpers for 2-D area mesh zero-level extraction. Module, 30 lines, [source](../../../src/implicit_geometry_kernel/integration/area/contour.py).

| Name | Kind | Summary |
|---|---|---|
| `ensure_closed` | function | Ensure the polygon is closed (last point == first point). |
| `smooth_contour` | function | 1-4-1 Laplacian smoothing on a closed contour. |

## `implicit_geometry_kernel.integration.area.marching`

Marching-squares zero contour on quadtree leaves, and mesh summaries. Module, 136 lines, [source](../../../src/implicit_geometry_kernel/integration/area/marching.py).

| Name | Kind | Summary |
|---|---|---|
| `contour_from_quadtree_marching_squares` | function | Extract the zero-level contour from quadtree leaf cells. |
| `summarize_quadtree` | function | Summary statistics for a refined quadtree mesh. |

## `implicit_geometry_kernel.integration.area.moments`

Exact area moments of rectangles, polygons and cut leaf cells. Module, 253 lines, [source](../../../src/implicit_geometry_kernel/integration/area/moments.py).

## `implicit_geometry_kernel.integration.area.quadrature`

Section property quadrature on adaptive quadtree leaf cells. Module, 391 lines, [source](../../../src/implicit_geometry_kernel/integration/area/quadrature.py).

| Name | Kind | Summary |
|---|---|---|
| `label_fill_polygons` | function | Filled `φ <= 0` polygons (one per non-exterior leaf) for `label`. |
| `label_boundary_segments` | function | φ=0 marching-squares segments `(m, 2, 2)` for `label` (unstitched). |
| `section_properties_from_quadtree` | function | Integrate section properties for one component over shared quadtree leaves. |
| `section_properties_all_labels` | function | Compute properties for every label on the shared mesh. |

## `implicit_geometry_kernel.integration.area.saye`

High-order quadrature on cut quadtree leaves (decision 0048, plan RB12; R7.15). Module, 203 lines, [source](../../../src/implicit_geometry_kernel/integration/area/saye.py).

| Name | Kind | Summary |
|---|---|---|
| `cut_leaf_moments` | function | `[A, Sx, Sy, Sxx, Syy, Sxy]` of `phi <= 0` inside each leaf, summed (R7.15). |

## `implicit_geometry_kernel.integration.area.soa`

Array-based (structure-of-arrays) quadtree refinement and the shared multi-field quadtree. Module, 199 lines, [source](../../../src/implicit_geometry_kernel/integration/area/soa.py).

## `implicit_geometry_kernel.integration.area.soa_build`

SoA refinement loop and shared multi-field quadtree. Module, 250 lines, [source](../../../src/implicit_geometry_kernel/integration/area/soa_build.py).

| Name | Kind | Summary |
|---|---|---|
| `build_shared_quadtree` | function | Build and refine one quadtree (or square-root forest) for named scalar fields. |

## `implicit_geometry_kernel.integration.area.spec`

Quadtree area-mesh specification. Module, 68 lines, [source](../../../src/implicit_geometry_kernel/integration/area/spec.py).

| Name | Kind | Summary |
|---|---|---|
| `QuadtreeSpec` | class | Configuration for adaptive quadtree area meshing. |
| `QuadtreeSpec.from_points` | method | Bounding box from planar points `(N, 2)` in metres with relative padding. |

## `implicit_geometry_kernel.integration.area.tree`

Quadtree cells and meshes: data types, leaf caches and root construction. Module, 226 lines, [source](../../../src/implicit_geometry_kernel/integration/area/tree.py).

| Name | Kind | Summary |
|---|---|---|
| `QuadCell` | class | One cell of the adaptive quadtree: its box, level, corner field values and children. |
| `QuadCell.is_leaf` | property |  |
| `QuadCell.width` | property |  |
| `QuadCell.height` | property |  |
| `QuadCell.corners` | method |  |
| `QuadTreeMesh` | class | The adaptive quadtree over a section: its spec, root cells and refinement counters. |
| `QuadTreeMesh.leaf_cells` | method |  |
| `leaf_bounds` | function | Cached leaf bounds `(n_leaves, 4)` as x_min, x_max, y_min, y_max. |
| `build_root_quadtree` | function | Create a single-cell root mesh and sample corner phi values. |
| `build_square_root_forest` | function | Tile the domain with equal square root cells (forest of square quadtrees). |

## `implicit_geometry_kernel.integration.area.types`

2-D area mesh result types and sampling protocols. Module, 32 lines, [source](../../../src/implicit_geometry_kernel/integration/area/types.py).

| Name | Kind | Summary |
|---|---|---|
| `PhiSampler` | class | Sample a scalar field at planar points `pts` with shape `(N, 2)`. |
| `FieldMesh2D` | class | Quadtree mesh and optional cached zero contour for one scalar field. |
| `AreaMesh2D` | class | Named 2-D area meshes (one per field label). |

## `implicit_geometry_kernel.integration.boundary`

Section integrals taken round the boundary (Green's theorem): one of the two methods. Package, 60 lines, [source](../../../src/implicit_geometry_kernel/integration/boundary/__init__.py).

## `implicit_geometry_kernel.integration.boundary.green`

Exact area moments of regions bounded by smooth closed curves (Green's theorem). Module, 368 lines, [source](../../../src/implicit_geometry_kernel/integration/boundary/green.py).

| Name | Kind | Summary |
|---|---|---|
| `ClosedCurve` | class | A closed planar curve made of polynomial pieces of degree at most 3. |
| `ClosedCurve.segments` | method | Number of polynomial segments. |
| `ClosedCurve.evaluate` | method | Point (`order` 0) or derivative in `u` (1) on `segment` at local `u` in `[0, 1]`. |
| `ClosedSpline` | class | A closed loop as C2 cubic spline pieces, split at corners, for exact Green's moments. |
| `ClosedSpline.segments` | method |  |
| `ClosedSpline.evaluate` | method | Point (`order` 0) or derivative in `u` (1) on `segment` at `u`; broadcasts, last axis 2. |
| `PolygonCurve` | class | A closed polygon as a curve of straight segments (for comparison and cut lines). |
| `PolygonCurve.segments` | method |  |
| `PolygonCurve.evaluate` | method |  |
| `raw_moments` | function | `(A, int x, int y, int x^2, int y^2, int x y)` over the region the curves bound. |
| `SecondMomentTensor` | class | Centroidal second moments of area as a symmetric tensor, with principal axes. |
| `SecondMomentTensor.from_raw` | method | From `(A, int x, int y, int x^2, int y^2, int x y)`. |
| `SecondMomentTensor.from_properties` | method | From a properties dict with `area`, `cx`, `cy`, `Ixx`, `Iyy`, `Ixy`. |
| `SecondMomentTensor.Ixx` | property |  |
| `SecondMomentTensor.Iyy` | property |  |
| `SecondMomentTensor.Ixy` | property |  |
| `SecondMomentTensor.principal` | property | Principal second moments, ascending, m^4. |
| `SecondMomentTensor.axes` | property | Unit principal axes as columns, matching `principal`, first axis with x >= 0. |
| `SecondMomentTensor.angle` | property | Angle from +x to the axis of the smaller principal value, radians in (-pi/2, pi/2]. |
| `SecondMomentTensor.rotated` | method | The same tensor in axes turned by `theta` radians anticlockwise: `Q^T J Q`. |
| `SecondMomentTensor.as_properties` | method | The kernel's property names: `area`, `cx`, `cy`, `Ixx`, `Iyy`, `Ixy`. |
| `exact_second_moments` | function | Second-moment tensor of the region bounded by `loops` (outer anticlockwise, holes clockwise). |
| `moment_sensitivity` | function | Derivative of `raw_moments` for a boundary moving with outward normal velocity `velocity`. |
| `tensor_sensitivity` | function | Derivatives of area, centroid and the centroidal tensor from raw moments and their derivatives. |
| `ThinWallTensors` | class | Thin-wall measures of a closed mid-line with wall thickness `t(s)`. |
| `thin_wall_tensors` | function | Thin-wall tensors of a closed mid-line (anticlockwise) with thickness `thickness`. |

## `implicit_geometry_kernel.integration.boundary.offset_boundary`

Boundaries of clipped regions as true curves and cut lines, for Green's-theorem moments. Module, 382 lines, [source](../../../src/implicit_geometry_kernel/integration/boundary/offset_boundary.py).

| Name | Kind | Summary |
|---|---|---|
| `OffsetFamily` | class | A closed C2 spline `c(s)` and its inward parallel curves `X(s, d) = c(s) - d n(s)`. |
| `OffsetFamily.point` | method | `X(s, d)` (`order` 0) or `dX/ds` (1) at each `s`; `depth` broadcasts. |
| `OffsetFamily.project` | method | Foot parameter `s` and inward depth `d` (positive inside) of each point. |
| `BoundaryPath` | class | A closed ring as pieces: parallel-curve arcs of an `OffsetFamily` and straight cuts. |
| `BoundaryPath.arcs` | property | Number of curved pieces. |
| `BoundaryPath.segments` | method |  |
| `BoundaryPath.evaluate` | method | Point (`order` 0) or derivative in `u` (1) on piece `segment` at `u` in `[0, 1]`. |
| `BoundaryTagger` | class | Tags the edges of rings clipped from a source polygon and its inward offsets. |
| `BoundaryTagger.path` | method | `ring` (one polygon ring, in the source's frame) as arcs and cuts; turned by `rotation`. |
| `polygon_path` | function | `ring` as straight cuts only (the shoelace polygon), turned by `rotation`. |

## `implicit_geometry_kernel.integration.boundary.shoelace`

Shoelace (polygon) formulae for section properties. Module, 245 lines, [source](../../../src/implicit_geometry_kernel/integration/boundary/shoelace.py).

| Name | Kind | Summary |
|---|---|---|
| `ring_sums_S` | function | Compute raw polygon sums for S frame coordinates (shoelace formula). |
| `validate_and_orient_polygon` | function | Validate and CCW-orient. |
| `section_properties_S` | function | Compute section properties in S frame (pivot-referenced). |
| `section_properties_Sprime` | function | Section properties in S' (centroid frame) via the parallel-axis theorem. |

## `implicit_geometry_kernel.integration.boundary.thin_wall`

Thin-wall integrals of strips: the one place the kernel integrates a wall as a strip. Module, 412 lines, [source](../../../src/implicit_geometry_kernel/integration/boundary/thin_wall.py).

| Name | Kind | Summary |
|---|---|---|
| `ThinWallIntegrals` | class | Area, centroid and second moments of a set of wall strips, in the plane's coordinates. |
| `ThinWallIntegrals.ixx_origin` | property | Second moment `int y^2` about the origin of the coordinates, m^4. |
| `ThinWallIntegrals.iyy_origin` | property | Second moment `int x^2` about the origin of the coordinates, m^4. |
| `ThinWallIntegrals.ixy_origin` | property | Product moment `int x y` about the origin of the coordinates, m^4. |
| `ThinWallIntegrals.tensor` | property | The centroidal second moments as a `SecondMomentTensor` (principal axes, rotation). |
| `strip_integrals` | function | Integrals of straight strips given by their centre-lines and end faces. |
| `thin_wall_integrals` | function | Thin-wall integrals of a mid-line with thickness, a section cut or a section jet. |
| `as_strips` | function | One wall's polyline with one thickness as straight strips. |
