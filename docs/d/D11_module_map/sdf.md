<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.sdf`

Generic 2-D signed distance field (SDF) and constructive solid geometry (CSG) toolbox.

28 modules, 6,225 lines, 222 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.sdf`

Generic 2-D signed distance field (SDF) and constructive solid geometry (CSG) toolbox. Package, 196 lines, [source](../../../src/implicit_geometry_kernel/sdf/__init__.py).

## `implicit_geometry_kernel.sdf.analysis`

What is asked of a field once it is built: its distance class, its gradient, a point where fields meet, and how its zero set moves with a parameter. Package, 65 lines, [source](../../../src/implicit_geometry_kernel/sdf/analysis/__init__.py).

## `implicit_geometry_kernel.sdf.analysis.distance`

What a field's value means: an exact signed distance, or a bound (decision 0048, plan RB4). Module, 375 lines, [source](../../../src/implicit_geometry_kernel/sdf/analysis/distance.py).

| Name | Kind | Summary |
|---|---|---|
| `DistanceRecord` | class | Where a field is an exact signed distance, and its Lipschitz constant. |
| `DistanceRecord.exact_outside` | property | Whether `phi` is the distance wherever `phi > 0`. |
| `DistanceRecord.exact_inside` | property | Whether `-phi` is the distance wherever `phi < 0`. |
| `DistanceRecord.is_bound` | property | Whether `\|phi\|` never exceeds the distance (known Lipschitz constant at most 1). |
| `DistanceRecord.zero_set_is_boundary` | property | Whether `phi = 0` holds on the boundary of the described solid and nowhere else. |
| `declare_distance` | function | Declare what an opaque leaf's field is; return the node. |
| `distance_record` | function | Where `node`'s field is an exact signed distance, and its Lipschitz constant. |
| `ZeroSetError` | class | A field's zero set is not what its reader needs (decision 0056). |
| `erosions_of_supersets` | function | The nodes of a tree that erode a field whose zero set has more than the boundary. |
| `require_zero_set` | function | Refuse a tree that erodes a `"superset"` field; return the root's record (decision 0056). |

## `implicit_geometry_kernel.sdf.analysis.gradient`

Analytic in-plane gradients of SDF trees (decision 0048, plan row RB5). Module, 265 lines, [source](../../../src/implicit_geometry_kernel/sdf/analysis/gradient.py).

| Name | Kind | Summary |
|---|---|---|
| `GradientUnavailable` | class | The tree holds a node whose gradient the kernel cannot form in closed form. |
| `declare_gradient` | function | Give an opaque leaf its analytic gradient; return the node. |
| `field_gradient` | function | `phi` and its analytic in-plane gradient at points. |

## `implicit_geometry_kernel.sdf.analysis.label_rates`

Design rates of labelled regions from the field alone, by Hadamard's formula (decision 0056, R4.36). Module, 202 lines, [source](../../../src/implicit_geometry_kernel/sdf/analysis/label_rates.py).

| Name | Kind | Summary |
|---|---|---|
| `LabelRates` | class | `d/dp` of the area and moments of every labelled region of a field. |
| `LabelRates.of` | method | The rates of one label: `area`, `first`, `second` and `length`. |
| `label_rates` | function | `d/dp` of the area and moments of each labelled region, by Hadamard on the field's own boundaries. |

## `implicit_geometry_kernel.sdf.analysis.labels`

Where a field's labels are contested: label margins, their gradient and ties (decision 0056). Module, 270 lines, [source](../../../src/implicit_geometry_kernel/sdf/analysis/labels.py).

| Name | Kind | Summary |
|---|---|---|
| `margin_gradient` | function | The label margin and its analytic in-plane gradient at points. |
| `LabelTies` | class | Points whose label is decided by no more than a tolerance. |
| `LabelTies.pairs` | method | How many tied points each unordered pair of labels has. |
| `label_ties` | function | The points whose label wins by no more than `tol`, with the label that would win next. |

## `implicit_geometry_kernel.sdf.analysis.sensitivity`

Normal velocity of a moving implicit boundary (shape sensitivity from the field alone). Module, 66 lines, [source](../../../src/implicit_geometry_kernel/sdf/analysis/sensitivity.py).

| Name | Kind | Summary |
|---|---|---|
| `shape_velocity` | function | Outward normal velocity of the boundary of `field_at(p)` at `points` (`(n, 2)`). |

## `implicit_geometry_kernel.sdf.analysis.solve`

In-plane Newton solves on `SDFNode` fields (the kernel as a geometry oracle). Module, 251 lines, [source](../../../src/implicit_geometry_kernel/sdf/analysis/solve.py).

| Name | Kind | Summary |
|---|---|---|
| `SolveResult` | class | Projected points, their residual field values, a per-point convergence flag and the gradient method. |
| `GeometrySolver` | class | Newton projection on a field's zero set. |
| `GeometrySolver.gradient` | method | `grad phi` at points; the `z` part is zero when `plane`. |
| `GeometrySolver.project` | method | Move points onto the zero set of `field` by damped Newton steps along the gradient. |
| `GeometrySolver.intersect` | method | In-plane solve of `phi_a = phi_b = 0`. |
| `GeometrySolver.zero_along` | method | Find the zero of `field` along a ray from each point. |
| `intersect_fields` | function | Newton solve of `phi_a = phi_b = 0` in the plane, with analytic gradients. |

## `implicit_geometry_kernel.sdf.kernels`

Array evaluators: closed-form distance primitives, the Numba polygon kernel, grids, functional CSG on callables and coordinate transforms. Package, 86 lines, [source](../../../src/implicit_geometry_kernel/sdf/kernels/__init__.py).

## `implicit_geometry_kernel.sdf.kernels.csg`

Constructive Solid Geometry (CSG) operations on SDF fields. Module, 279 lines, [source](../../../src/implicit_geometry_kernel/sdf/kernels/csg.py).

| Name | Kind | Summary |
|---|---|---|
| `union` | function | Boolean union: φ = min(φ_a, φ_b). |
| `intersect` | function | Boolean intersection: φ = max(φ_a, φ_b). |
| `subtract` | function | Boolean subtraction: remove f_cutter from f_base. |
| `smooth_union` | function | Smooth union with blending radius k (Quilez polynomial smin). |
| `smooth_intersect` | function | Smooth intersection (smooth-max). |
| `smooth_subtract` | function | Smooth subtraction: smooth intersection of `f_base` with `-f_cutter`. |
| `offset` | function | Offset (dilate if amount > 0, erode if amount < 0): φ − amount. |
| `shell` | function | Extract a shell of given thickness around a surface. |
| `blend` | function | Linear blend: φ = (1-t)*φ_a + t*φ_b. |
| `union_all` | function | Union of an arbitrary list of SDF callables. |
| `intersect_all` | function | Intersection of an arbitrary list of SDF callables. |

## `implicit_geometry_kernel.sdf.kernels.grid`

Structured background grid for SDF evaluation and post-processing. Module, 364 lines, [source](../../../src/implicit_geometry_kernel/sdf/kernels/grid.py).

| Name | Kind | Summary |
|---|---|---|
| `SDFGrid` | class | Structured 2-D grid for SDF operations. |
| `SDFGrid.from_bbox` | method | Create a grid covering a bounding box. |
| `SDFGrid.from_airfoil` | method | Automatically size the grid to wrap an AirfoilSDF with padding. |
| `SDFGrid.eval` | method | Evaluate an SDF callable on the full grid. |
| `SDFGrid.rotated_coords` | method | Return query coordinates inverse-rotated by `angle` around `(cx, cy)`. |
| `SDFGrid.rotated_eval` | method | Evaluate `sdf_callable` on inverse-rotated query coordinates. |
| `SDFGrid.gradient` | method | Central-difference gradient → (gx, gy), shape (ny, nx) each. |
| `SDFGrid.grad_magnitude` | method | Return `\|∇φ\|` on the grid. |
| `SDFGrid.eikonal_error` | method | Pointwise Eikonal residual `abs(\|∇φ\| − 1)`. |
| `SDFGrid.zero_contour` | method | Extract the zero-level-set as a list of (N, 2) polyline arrays. |
| `SDFGrid.level_set` | method | Extract an arbitrary level-set contour. |
| `SDFGrid.interior_mask` | method | Boolean mask: True where phi < 0 (inside the shape). |
| `SDFGrid.boundary_mask` | method | Boolean mask near the zero-level-set. |
| `SDFGrid.area` | method | Enclosed area (phi < 0) by cell-counting quadrature (debug). |
| `SDFGrid.centroid` | method | Centroid of the region phi < 0 → (cx, cy). |
| `SDFGrid.second_moments` | method | Second moments of area (Ixx, Iyy, Ixy) about the centroid. |
| `SDFGrid.section_properties_fused` | method | Return coarse section properties for `phi < 0` in a single pass. |
| `SDFGrid.section_properties` | method | Alias for section_properties_fused. |

## `implicit_geometry_kernel.sdf.kernels.polygon_bvh`

Cached edge arrays and box of a lofted station polygon (same phi as the edge loop). Module, 37 lines, [source](../../../src/implicit_geometry_kernel/sdf/kernels/polygon_bvh.py).

| Name | Kind | Summary |
|---|---|---|
| `sdf_polygon_bvh` | function | Evaluate using cached edges; distances match `sdf_polygon`. |
| `build_polygon_accel` | function | The station polygon's edge arrays and axis-aligned box, cached per station. |

## `implicit_geometry_kernel.sdf.kernels.polygon_numba`

Numba edge-loop SDF for closed polygons (required production path). Module, 140 lines, [source](../../../src/implicit_geometry_kernel/sdf/kernels/polygon_numba.py).

| Name | Kind | Summary |
|---|---|---|
| `sdf_polyline_unsigned_numba` | function | Unsigned distance to an open polyline (1-D point arrays). |
| `sdf_polygon_numba` | function | Evaluate polygon SDF with a Numba edge loop (1-D point arrays). |

## `implicit_geometry_kernel.sdf.kernels.primitives`

Exact signed distance functions for 2-D geometric primitives. Module, 338 lines, [source](../../../src/implicit_geometry_kernel/sdf/kernels/primitives.py).

| Name | Kind | Summary |
|---|---|---|
| `sdf_circle` | function | Exact SDF for a circle. |
| `sdf_box` | function | Exact SDF for an axis-aligned rectangle. |
| `sdf_half_plane` | function | Signed distance to a half-plane  n·p + d ≤ 0. |
| `sdf_segment` | function | Exact SDF to a line segment AB (unsigned distance). |
| `sdf_capsule` | function | Exact SDF for a capsule (Minkowski sum of segment and disk of radius r). |
| `sdf_rounded_box` | function | Exact SDF for a rectangle with uniformly rounded corners. |
| `sdf_ellipse` | function | Exact signed distance to an axis-aligned ellipse (R4.10). |
| `sdf_oriented_box` | function | Exact SDF for a rotated axis-aligned rectangle. |
| `sdf_polygon` | function | Exact SDF for a closed polygon (winding-number sign). |

## `implicit_geometry_kernel.sdf.kernels.protocol`

The callable form of a field: what the functional kernels of this directory take and return. Module, 16 lines, [source](../../../src/implicit_geometry_kernel/sdf/kernels/protocol.py).

| Name | Kind | Summary |
|---|---|---|
| `SDFCallable` | class | Callable signed-distance field interface: (x, y) -> ndarray. |

## `implicit_geometry_kernel.sdf.kernels.transforms`

Rigid-body and affine transforms for SDF callables. Module, 339 lines, [source](../../../src/implicit_geometry_kernel/sdf/kernels/transforms.py).

| Name | Kind | Summary |
|---|---|---|
| `rotate_field` | function | Wrap an SDF callable with a CCW rotation of `angle` radians about (cx, cy). |
| `translate_field` | function | Wrap an SDF callable with a translation by (dx, dy). |
| `scale_field` | function | Wrap an SDF callable with anisotropic scaling about (cx, cy). |
| `mirror_field_x` | function | Mirror the SDF field about the x-axis (y → -y). |
| `mirror_field_y` | function | Mirror the SDF field about the y-axis (x → -x). |
| `SDFFrame` | class | Composable, ordered sequence of 2-D rigid-body transforms. |
| `SDFFrame.rotate` | method | Add a CCW rotation of `angle` radians about (cx, cy). |
| `SDFFrame.translate` | method | Add a translation by (dx, dy). |
| `SDFFrame.scale` | method | Add a scaling by (sx, sy) about (cx, cy). |
| `SDFFrame.mirror_x` | method |  |
| `SDFFrame.mirror_y` | method |  |
| `SDFFrame.apply` | method | Wrap callable f with this transform chain. |
| `SDFFrame.inverse` | method | Return a new SDFFrame representing the inverse transform chain. |
| `SDFFrame.compose` | method | Return a new SDFFrame that applies self then other. |
| `rotate_points` | function | Rotate (x, y) point arrays CCW by `angle` radians about (cx, cy). |
| `flapwise_aligned_web_angle` | function | Return the in-plane rotation to align a web with the flapwise axis. |

## `implicit_geometry_kernel.sdf.nodes`

One node model: every signed-distance field is an `SDFNode`. Package, 123 lines, [source](../../../src/implicit_geometry_kernel/sdf/nodes/__init__.py).

## `implicit_geometry_kernel.sdf.nodes.base`

Batched SDF evaluation with integer feature ids (`meta`). Module, 284 lines, [source](../../../src/implicit_geometry_kernel/sdf/nodes/base.py).

| Name | Kind | Summary |
|---|---|---|
| `FeatureKind` | class | Member kind stamped into `FeatureSpec` (same vocabulary as section labels). |
| `FieldSample` | class | `phi` (signed distance), `meta` (feature id) and `margin`, all shape `(N,)`. |
| `FeatureSpec` | class | One named region; `id` is the integer stamped into `FieldSample.meta`. |
| `FeatureTable` | class | Stable integer ids for wall labels (geometry only; no layup). |
| `FeatureTable.add` | method | Add a label, or return the entry it already has. |
| `FeatureTable.by_name` | method | The entry of a label. |
| `EvalCache` | class | Memoises node results for one batch of points. |
| `EvalCache.lookup` | method |  |
| `EvalCache.store` | method |  |
| `SDFNode` | class | Implicit leaf or combinator: `(N, 3) -> FieldSample`. |
| `SDFNode.evaluate` | method | Evaluate the field at 3-D points. |
| `SDFNode.evaluate_plane` | method | Evaluate the field at in-plane points of one `z` plane. |
| `SDFNode.children` | method | The node's direct children. |
| `SDFNode.as_xy` | method | `f(x, y) -> phi` adapter at fixed `z` (unifies `SDFCallable` and `SDFNode`). |
| `LeafNode` | class | A leaf with a constant metadata id. |

## `implicit_geometry_kernel.sdf.nodes.bbox`

Conservative bounding boxes: the box type, its algebra, and `expr_bbox`. Module, 80 lines, [source](../../../src/implicit_geometry_kernel/sdf/nodes/bbox.py).

| Name | Kind | Summary |
|---|---|---|
| `box_union` | function | The box of a union: the hull of the two; `None` (unbounded) if either is. |
| `box_intersect` | function | The box of an intersection: the overlap, or the bounded one when the other is `None`. |
| `box_expand` | function | `box` grown by `margin` on every side; `None` stays `None`. |
| `box_rotate` | function | The box of `box` turned by `angle` (radians) about `(cx, cy)`; `None` stays `None`. |
| `expr_bbox` | function | Conservative axis-aligned bbox `(x_min, x_max, y_min, y_max)` of the region `expr <= 0` (the component support), or `None` if the region is unbounded (`HalfPlane`) or opaque (`CallableField`). |

## `implicit_geometry_kernel.sdf.nodes.csg`

CSG shapes, part 2: combinators and evaluation helpers. Module, 324 lines, [source](../../../src/implicit_geometry_kernel/sdf/nodes/csg.py).

| Name | Kind | Summary |
|---|---|---|
| `Union` | class | `min`; the feature id of the nearer child. |
| `Union.children` | method |  |
| `Union.bbox` | method | Bounding box of the union: the hull of the children's boxes (see `Expr.bbox`). |
| `Intersect` | class | `max`; the feature id of the farther child. |
| `Intersect.children` | method |  |
| `Intersect.bbox` | method | Bounding box of the intersection: the overlap of the children's boxes (see `Expr.bbox`). |
| `Subtract` | class | `max(base, -cutter)`; the feature id of the base. |
| `Subtract.children` | method |  |
| `Subtract.bbox` | method | Bounding box of the difference: the base's box (see `Expr.bbox`). |
| `Offset` | class | `base - amount` (a positive amount grows the region). |
| `Offset.children` | method |  |
| `Offset.bbox` | method | Bounding box of the offset: the base's box grown by a positive amount (see `Expr.bbox`). |
| `Rotate` | class | `base` turned by `angle` (radians, anticlockwise) about `(cx, cy)`. |
| `Rotate.children` | method |  |
| `Rotate.bbox` | method | Bounding box of the turned base (see `Expr.bbox`). |
| `Shell` | class | Shell band: `\|base\| - thickness / 2`. |
| `Shell.children` | method |  |
| `Shell.bbox` | method | Bounding box of the band: the base's box grown by half the thickness (see `Expr.bbox`). |
| `Slab` | class | Wall slab between base=0 and base=-depth: `max(base, -base - depth)`. |
| `Slab.children` | method |  |
| `Slab.bbox` | method | Bounding box of the slab: the base's box (see `Expr.bbox`). |
| `union_expr` | function | Balanced n-ary union tree. |
| `intersect_expr` | function | Balanced n-ary intersection tree. |
| `subtract_expr` | function | Subtract one or more cutters from a base expression. |
| `eval_expr` | function | Evaluate an expression on arbitrary coordinate arrays (no memoization). |
| `eval_expr_batch` | function | `phi` of `expr` at coordinate arrays `x` and `y` (same shape out). |
| `compile_expr` | function | Evaluate `expr` on a grid with subtree memoization. |

## `implicit_geometry_kernel.sdf.nodes.lofted`

Exact polygon SDF at each point's own `z` (no distance interpolation). Module, 134 lines, [source](../../../src/implicit_geometry_kernel/sdf/nodes/lofted.py).

| Name | Kind | Summary |
|---|---|---|
| `LoftedPolygonSDF` | class | OML as a function of `z`: the exact 2-D polygon SDF of that station. |
| `LoftedPolygonSDF.polygon_at` | method | The station polygon at `z` (cached). |
| `LoftedPolygonSDF.accel_at` | method | Cached edge arrays and box of the station polygon, or `None` if not accelerated. |
| `LoftedPolygonSDF.bvh` | property | Read-only map `round(z, 9) →` accel dict (empty when `accelerate` is off). |

## `implicit_geometry_kernel.sdf.nodes.primitives`

CSG shapes, part 1: the base class and the 2-D primitive leaves. Module, 253 lines, [source](../../../src/implicit_geometry_kernel/sdf/nodes/primitives.py).

| Name | Kind | Summary |
|---|---|---|
| `Expr` | class | Base class of the CSG shapes. |
| `Expr.bbox` | method | Conservative `(x_min, x_max, y_min, y_max)` of the region, or `None`. |
| `Circle` | class | Circle of radius `r` centred at `(cx, cy)`. |
| `Circle.bbox` | method | Bounding box of the circle (see `Expr.bbox`). |
| `Box` | class | Axis-aligned box centred at `(cx, cy)` with half-width `half_w` and half-height `half_h`. |
| `Box.bbox` | method | Bounding box of the box itself (see `Expr.bbox`). |
| `RoundedBox` | class | Axis-aligned box with corners rounded to radius `r`. |
| `RoundedBox.bbox` | method | Bounding box of the box grown by the corner radius (see `Expr.bbox`). |
| `OrientedBox` | class | Box rotated by `angle` radians about its centre. |
| `OrientedBox.bbox` | method | Bounding box of the turned box (see `Expr.bbox`). |
| `Capsule` | class | Segment from `(ax, ay)` to `(bx, by)` thickened to radius `r`. |
| `Capsule.bbox` | method | Bounding box of the segment grown by the radius (see `Expr.bbox`). |
| `HalfPlane` | class | Half-plane `nx x + ny y + d <= 0`; the normal points outward. |
| `Polygon` | class | Closed polygon through `vertices`, with the exact polygon signed distance. |
| `Polygon.bbox` | method | Bounding box of the vertices (see `Expr.bbox`). |
| `CallableField` | class | Opaque callable leaf: a token plus the callable itself. |

## `implicit_geometry_kernel.sdf.nodes.span`

Combinators that structure assembly needs on top of the basic CSG nodes. Module, 122 lines, [source](../../../src/implicit_geometry_kernel/sdf/nodes/span.py).

| Name | Kind | Summary |
|---|---|---|
| `ComplementNode` | class | `-phi`: the outside becomes the inside. |
| `ComplementNode.children` | method |  |
| `MaxNode` | class | Intersection of several fields, `max` over children. |
| `MaxNode.children` | method |  |
| `LawOffsetNode` | class | `phi - scale * law(z)`: a positive amount grows the inside. |
| `LawOffsetNode.children` | method |  |
| `SpanIntervalNode` | class | The child for `z_start <= z <= z_end`; empty (`phi = +inf`) elsewhere. |
| `SpanIntervalNode.children` | method |  |

## `implicit_geometry_kernel.sdf.nodes.tagged`

Tagged SDF combinators: stamp and propagate integer feature ids. Module, 205 lines, [source](../../../src/implicit_geometry_kernel/sdf/nodes/tagged.py).

| Name | Kind | Summary |
|---|---|---|
| `PolylineBandSDF` | class | Unsigned distance to an open polyline, minus `radius` (a wall strip). |
| `as_node` | function | Wrap `f(x, y) -> phi` as an `SDFNode` (z ignored). |
| `CallableSDF` | class | Wrap `f(x, y) -> phi` as an `SDFNode` (z ignored). |
| `TagNode` | class | Stamp a constant feature id; `phi` unchanged. |
| `TagNode.children` | method | The tagged node. |
| `PriorityUnionNode` | class | Union whose metadata is the highest-priority child containing the point. |
| `PriorityUnionNode.children` | method | The child fields. |
| `TrimNode` | class | Hard clip `max(child, clip)`; metadata from the child. |
| `TrimNode.children` | method |  |
| `FieldOffsetNode` | class | `phi = base + scale * f(points)`; meta from `base`. |
| `FieldOffsetNode.children` | method |  |
| `MidSurfaceNode` | class | Medial field `(outer + cavity) / 2`; zero set is the wall mid-surface. |
| `MidSurfaceNode.children` | method |  |
| `MidSurfaceNode.thickness` | method | `cavity - outer` at `points`: the wall thickness at its mid-surface. |

## `implicit_geometry_kernel.sdf.shapes`

Section shapes: the airfoil distance field, NACA generators and smooth curves. Package, 31 lines, [source](../../../src/implicit_geometry_kernel/sdf/shapes/__init__.py).

## `implicit_geometry_kernel.sdf.shapes.airfoil`

Convert a discrete airfoil polyline into a robust SDF callable. Module, 326 lines, [source](../../../src/implicit_geometry_kernel/sdf/shapes/airfoil.py).

| Name | Kind | Summary |
|---|---|---|
| `resolve_spacing` | function | Check `spacing`; None gives `DEFAULT_SPACING` (`where` names the caller in errors). |
| `chord_stations` | function | `n` chord fractions from 0 to 1, uniform or cosine-clustered (both ends exact). |
| `AirfoilSDF` | class | Implicit SDF adapter for an airfoil contour. |
| `AirfoilSDF.from_dat` | method | Load from a Selig-format .dat file. |
| `AirfoilSDF.from_array` | method | Construct from an (N, 2) NumPy array. |
| `AirfoilSDF.from_airfoil` | method | Build from a chord-normalised `Airfoil`. |
| `AirfoilSDF.from_surface_graphs` | method | Build from interpolated upper/lower graphs at chordwise `x` in [0, 1]. |
| `AirfoilSDF.from_side_curves` | method | Build from each side's own samples, leading edge to trailing edge, chord units. |
| `AirfoilSDF.from_naca` | method | Generate a NACA 4-digit airfoil. |
| `AirfoilSDF.from_naca_series` | method | Build from precompute spanwise convention (4-, 5-, or 6-series). |
| `AirfoilSDF.vertices` | property | Airfoil contour vertices, shape (N, 2). |
| `AirfoilSDF.leading_edge` | property | Approximate leading-edge point (min x). |
| `AirfoilSDF.trailing_edge` | property | Approximate trailing-edge point (mean of first and last vertex). |
| `AirfoilSDF.upper_surface` | method |  |
| `AirfoilSDF.lower_surface` | method |  |
| `AirfoilSDF.camber_line` | method | Estimate the camber line as the midpoint between upper/lower surfaces. |
| `AirfoilSDF.thickness_distribution` | method | Chord-normal thickness as a function of chordwise position. |
| `AirfoilSDF.normalise` | method | Return a new AirfoilSDF with chord = 1, LE at origin. |
| `AirfoilSDF.scale` | method | Return a new AirfoilSDF scaled to a different chord length. |
| `AirfoilSDF.translate` | method | Return a translated copy. |
| `AirfoilSDF.rotate` | method | Return a new AirfoilSDF with vertices rotated CCW by angle radians about the origin. |

## `implicit_geometry_kernel.sdf.shapes.naca`

Parametric NACA section generators (4-, 5-, and 6-series). Module, 359 lines, [source](../../../src/implicit_geometry_kernel/sdf/shapes/naca.py).

| Name | Kind | Summary |
|---|---|---|
| `naca_four_digit_thickness` | function | Analytic NACA 4-digit thickness `2 yt(x/c)` (chord-normalised). |
| `naca_four_digit_vertices` | function | Return (N,2) vertices for classic NACA 4-digit section. |
| `naca_five_digit_vertices` | function | NACA five-digit section `L P Q TT` (Abbott & von Doenhoff; R2, Section 3.3). |
| `six_series_camber_thickness` | function | Vertical mid-line and vertical thickness of the reference section at chord fractions `x`. |
| `naca_six_series_vertices` | function | Six-series section from embedded UIUC coordinates (families 63 and 64). |
| `airfoil_vertices_from_spanwise` | function | Dispatch NACA geometry from precompute naca_series + (naca_m, naca_p, naca_xx). |

## `implicit_geometry_kernel.sdf.shapes.smooth_curve`

Smooth plane curves through given points, with an analytic distance field (decision 0017). Module, 695 lines, [source](../../../src/implicit_geometry_kernel/sdf/shapes/smooth_curve.py).

| Name | Kind | Summary |
|---|---|---|
| `distance_hessian` | function | Hessian of a signed distance field from the surface data at the foot point. |
| `CurveDistance` | class | Signed distance from a `SmoothCurve`, with its gradient and Hessian. |
| `CurveSampling` | class | Leave-one-out check of a curve's knots (the section analogue of a span law's check). |
| `CurveSampling.ok` | property | True when every leave-one-out error is within the tolerance. |
| `CurveSampling.worst` | property | `(s, error)` of the worst knot. |
| `SmoothCurve` | class | C2 cubic spline through a polyline's vertices, split at corners. |
| `SmoothCurve.segments` | method | Every cubic segment in order: `s0`, `s1` (`(m,)`), end points `y0`, `y1` and end second derivatives `m0`, `m1` (`(m, 2)`). |
| `SmoothCurve.at_fraction` | method | Point(s) at fraction `u` of the length (the polyline's normalised arc length). |
| `SmoothCurve.derivative` | method | `d^order x / ds^order` at `s` (`order` 0, 1 or 2): `(2,)` or `(n, 2)`. |
| `SmoothCurve.tangent` | method | Unit tangent at `s`: `(2,)` or `(n, 2)`. |
| `SmoothCurve.normal` | method | Unit normal `(t_y, -t_x)` at `s`, reversed on a clockwise closed curve (so it points out). |
| `SmoothCurve.curvature` | method | Signed curvature at `s` (1/m), positive when bending towards the normal; a float or `(n,)`. |
| `SmoothCurve.closest` | method | Parameter `s` of the closest point on the curve to `point` (Newton). |
| `SmoothCurve.distance` | method | Signed distance from `point` with its analytic gradient and Hessian. |
| `SmoothCurve.distances` | method | `distance` at each of `(n, 2)` points: `phi (n,)`, `gradient (n, 2)`, `hessian (n, 2, 2)`. |
| `SmoothCurve.field` | method | `p -> (phi, gradient)`, for `intersect_fields`. |
| `SmoothCurve.sampling` | method | Leave-one-out check of every interior knot of every piece. |
| `SmoothCurve.sample` | method | `(n, 2)` points evenly spaced in `s` (closed curves do not repeat the first). |
| `line_field` | function | `p -> (phi, gradient)` of the infinite line through `a` and `b` (normal `(t_y, -t_x)`). |
