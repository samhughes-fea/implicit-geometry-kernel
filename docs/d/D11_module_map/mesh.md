<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.mesh`

The blade's conforming shell mesh, with its checks, fills and writers.

76 modules, 26,446 lines, 331 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.mesh`

The blade's conforming shell mesh, with its checks, fills and writers. Package, 80 lines, [source](../../../src/implicit_geometry_kernel/mesh/__init__.py).

## `implicit_geometry_kernel.mesh.elements`

Element definitions the meshers share: the five-node transition quadrilateral and its prism. Package, 10 lines, [source](../../../src/implicit_geometry_kernel/mesh/elements/__init__.py).

## `implicit_geometry_kernel.mesh.elements.transition`

The five-node transition quadrilateral and its ten-node prism (R15). Module, 270 lines, [source](../../../src/implicit_geometry_kernel/mesh/elements/transition.py).

| Name | Kind | Summary |
|---|---|---|
| `penta5_order` | function | Places in a mesh element of the reference nodes 0..4, from its five nodes' rows. |
| `penta5_shape` | function | Shape functions `(5,)` and their derivatives `(5, 2)` at `(xi, eta)` (R15.1). |
| `penta5_rule` | function | Points `(8, 2)` and weights `(8,)`: two by two Gauss points in each half (R15.3). |
| `penta5_halves` | function | The element's two halves as four-corner quadrilaterals `(4, d)` each (R15.2). |
| `penta10_shape` | function | Shape functions `(10,)` and derivatives `(10, 3)` of the prism at `(xi, eta, zeta)` (R15.4). |
| `penta10_rule` | function | Points `(16, 3)` and weights: `penta5_rule` times two Gauss points through the row. |
| `penta10_halves` | function | The prism's two halves as eight-corner hexahedra `(8, 3)`: lower face then upper, as `penta5_halves`. |
| `pentaq10_shape` | function | Shape functions `(10,)` and derivatives `(10, 2)` of the quadratic element (R15.5). |
| `pentaq10_rule` | function | Points `(18, 2)` and weights: three by three Gauss points in each half (R15.7). |
| `penta25_shape` | function | Shape functions `(25,)` and derivatives `(25, 3)` of the quadratic prism (R15.6). |
| `penta25_rule` | function | Points `(54, 3)` and weights: `pentaq10_rule` times three Gauss points through the row. |

## `implicit_geometry_kernel.mesh.export`

Mesh export (VTK, VTU and mid-surface OBJ / STL / STEP writers). Package, 7 lines, [source](../../../src/implicit_geometry_kernel/mesh/export/__init__.py).

## `implicit_geometry_kernel.mesh.export.mid_surfaces`

Mid-surface export of a shell mesh: OBJ groups, STL solids or STEP shells, one per mesh region. Module, 160 lines, [source](../../../src/implicit_geometry_kernel/mesh/export/mid_surfaces.py).

| Name | Kind | Summary |
|---|---|---|
| `mid_surface_groups` | function | The mesh's elements grouped by region name, each with its own node block. |
| `write_mid_surfaces` | function | Write a shell mesh's mid-surfaces, one group per region, as OBJ, STL or STEP. |

## `implicit_geometry_kernel.mesh.export.vtk`

Write a `ShellMesh` as legacy ASCII VTK. Module, 225 lines, [source](../../../src/implicit_geometry_kernel/mesh/export/vtk.py).

| Name | Kind | Summary |
|---|---|---|
| `write_vtk` | function | Write `mesh` to `path`; returns the partition names in id order. |

## `implicit_geometry_kernel.mesh.export.vtu`

Write a `ShellMesh` as binary XML VTK (`.vtu`). Module, 318 lines, [source](../../../src/implicit_geometry_kernel/mesh/export/vtu.py).

| Name | Kind | Summary |
|---|---|---|
| `write_solid_vtu` | function | Write a solid mesh to `path` as binary `.vtu`; returns the region names in id order. |
| `write_vtu` | function | Write `mesh` to `path` as binary `.vtu`; returns the partition names in id order. |
| `read_vtu_arrays` | function | Read back a file from `write_vtu`: `{name: array}` plus `"_meta"` (the JSON comment). |

## `implicit_geometry_kernel.mesh.extent_checks`

Whether a set of layer extents can be placed on a mesh. Module, 65 lines, [source](../../../src/implicit_geometry_kernel/mesh/extent_checks.py).

| Name | Kind | Summary |
|---|---|---|
| `extent_problems` | function | Problems with resolved `extents`: a name used twice, or one layer key twice in one stack. |
| `extents_at` | function | The `extents` whose span window holds `z`: the rule of the section cut (`blade.hosts.extents_at`). |

## `implicit_geometry_kernel.mesh.fill`

Planar fills: polygon Voronoi and Steiner Delaunay. Package, 12 lines, [source](../../../src/implicit_geometry_kernel/mesh/fill/__init__.py).

## `implicit_geometry_kernel.mesh.fill.delaunay`

Delaunay fill of a planar n-gon: hex Steiner lattice, or an unstructured interior. Module, 522 lines, [source](../../../src/implicit_geometry_kernel/mesh/fill/delaunay.py).

| Name | Kind | Summary |
|---|---|---|
| `triangulate_ring` | function | Delaunay triangles of a planar ring, one `(n, 3, 3)` array. |
| `triangulate_rings` | function | `triangulate_ring` applied to each ring of `rings`. |
| `fill_rib_cells` | function | Triangle fill of already-extracted cell rings. |
| `mesh_rib_cells_many` | function | Native triangle fill of every authored rib cell on `members`. |
| `mesh_rib_cells` | function | Native triangle fill of each authored rib cell. |

## `implicit_geometry_kernel.mesh.fill.polygon`

Unstructured polygonal fill of a planar n-gon (conforming Voronoi, >4 nodes). Module, 142 lines, [source](../../../src/implicit_geometry_kernel/mesh/fill/polygon.py).

| Name | Kind | Summary |
|---|---|---|
| `points_in_ring` | function | Whether points are inside a planar ring or on it. |
| `point_in_ring` | function | Whether point `p` lies inside or on the closed ring `xy`. |

## `implicit_geometry_kernel.mesh.fill.polygon_voronoi`

Voronoi cells and n-gon fill (Qhull or Bowyer–Watson dual). Module, 342 lines, [source](../../../src/implicit_geometry_kernel/mesh/fill/polygon_voronoi.py).

| Name | Kind | Summary |
|---|---|---|
| `polygon_mesh_ring` | function | Fill a planar 3-D n-gon with unstructured n-gons (more than 4 nodes). |
| `fill_rib_cells` | function | N-gon fill of already-extracted cell rings. |
| `mesh_rib_cells_many` | function | Polygonal meshes of the rib cells of each member in `members`, as `(name, polygon)` pairs. |
| `mesh_rib_cells` | function | Polygonal meshes of one member's rib cells, as `(name, polygon)` pairs. |

## `implicit_geometry_kernel.mesh.gmsh`

Gmsh benchmark wrapper (optional extra `[mesh]`), decision 0019. Package, 38 lines, [source](../../../src/implicit_geometry_kernel/mesh/gmsh/__init__.py).

## `implicit_geometry_kernel.mesh.gmsh.partitions`

Gmsh mesh of the partition mesher's own partitions, for a like-for-like benchmark (plan L9). Module, 407 lines, [source](../../../src/implicit_geometry_kernel/mesh/gmsh/partitions.py).

| Name | Kind | Summary |
|---|---|---|
| `station_rows` | function | The native partition mesh's station rows, split at its skeleton lines. |
| `mesh_partitions` | function | Mesh the partition mesher's partitions with Gmsh (benchmark only, decision 0019). |

## `implicit_geometry_kernel.mesh.gmsh.plane`

Gmsh Frontal-Delaunay fill of a planar n-gon. Module, 218 lines, [source](../../../src/implicit_geometry_kernel/mesh/gmsh/plane.py).

| Name | Kind | Summary |
|---|---|---|
| `triangulate_ring` | function | Frontal-Delaunay triangles of a planar ring; size defaults to median edge. |
| `triangulate_rings` | function | One Gmsh session for many planar rings. |
| `fill_rib_cells` | function | One Gmsh session for already-extracted cell rings. |
| `mesh_rib_cells_many` | function | One Gmsh session for every authored rib cell on `members`. |
| `mesh_rib_cells` | function | Gmsh triangle fill of each authored rib cell (own session). |

## `implicit_geometry_kernel.mesh.gmsh.shell`

Web-foot check on the authored templates (no Gmsh call). Module, 47 lines, [source](../../../src/implicit_geometry_kernel/mesh/gmsh/shell.py).

| Name | Kind | Summary |
|---|---|---|
| `junction_web_errors` | function | Max distance from a web-foot vertex to the sampled web end, / chord. |

## `implicit_geometry_kernel.mesh.gmsh.solid`

Gmsh meshes of the section's solid regions, to benchmark the kernel's solid meshes (plan L10). Module, 488 lines, [source](../../../src/implicit_geometry_kernel/mesh/gmsh/solid.py).

| Name | Kind | Summary |
|---|---|---|
| `SpanSolidMesh` | class | A tetrahedral mesh of a stretch of blade between stations (benchmark only). |
| `SpanSolidMesh.n_nodes` | property | Number of nodes. |
| `SpanSolidMesh.n_elements` | property | Number of elements. |
| `SpanSolidMesh.volumes` | method | `(E,)` each element's volume, m³ (its edges are straight). |
| `SpanSolidMesh.region_volumes` | method | Volume of each region, m³. |
| `section_solid_mesh` | function | Mesh a cut's solid regions with Gmsh triangles (benchmark only, decision 0032). |
| `span_solid_mesh` | function | Mesh the solid regions between stations with Gmsh tetrahedra (benchmark only, decision 0032). |

## `implicit_geometry_kernel.mesh.health`

Mesh health registry: classify and flag for engineer judgement. Package, 23 lines, [source](../../../src/implicit_geometry_kernel/mesh/health/__init__.py).

## `implicit_geometry_kernel.mesh.health.registry`

Mesh health registry: classify and flag issues for engineer judgement. Module, 806 lines, [source](../../../src/implicit_geometry_kernel/mesh/health/registry.py).

| Name | Kind | Summary |
|---|---|---|
| `HealthClass` | class | One registered flag kind. |
| `HealthHit` | class | One classified observation on a mesh entity. |
| `HealthThresholds` | class | Cut-offs used only to classify hits; not a verdict. |
| `health_class` | function | Return the registry entry for `code`. |
| `run_mesh_health` | function | Classify the mesh into registered hits. |
| `detect_ridge_mismatch` | function | Flag stations where te_su and te_pr aft corners do not share a node (no wrap). |
| `detect_mid_surface_fold` | function | Flag skin–skin edges whose absolute dihedral exceeds `fold` degrees. |
| `detect_edge_over_target` | function | Flag edges longer than `ratio` times the recipe edge at that station. |
| `detect_sheet_intersection` | function | Flag quads of two region sheets that cross each other. |
| `health_counts` | function | Count hits by registry code (missing codes omitted). |
| `health_counts_table` | function | Rows for `health_counts.csv`: code, severity, layer, count, inspect. |
| `hits_to_rows` | function | Dict rows for `failures.csv` (joinable ids). |
| `element_health_codes` | function | Per-element registry index (first hit), or `len(HEALTH_CODES)` when clean. |
| `edge_health_codes` | function | Per-edge registry index (first hit), or `len(HEALTH_CODES)` when clean. |
| `top_hits` | function | Worst-first sample: fail, then warn, then by \|measure\| when present. |
| `diff_health_counts` | function | Per-code count deltas between two studies (before → after). |
| `diff_failure_elements` | function | Element ids that appeared or disappeared between two `failures.csv` dumps. |
| `read_health_counts_csv` | function | Health-code counts from a `health_counts.csv` dump; empty when the file is missing or empty. |
| `read_failures_csv` | function | Rows of a `failures.csv` dump; empty when the file is missing or empty. |
| `diff_study_folders` | function | Compare two example-15 style dump folders (health_counts + failures). |
| `format_health_summary` | function | Extra summary lines: counts by code and top-N location pointers. |

## `implicit_geometry_kernel.mesh.quality`

Per-element quality metrics and transparent mesh check rollups. Package, 21 lines, [source](../../../src/implicit_geometry_kernel/mesh/quality/__init__.py).

## `implicit_geometry_kernel.mesh.quality.classes`

Shell elements by what shapes them, and the quality of each class (R9.48). Module, 307 lines, [source](../../../src/implicit_geometry_kernel/mesh/quality/classes.py).

| Name | Kind | Summary |
|---|---|---|
| `ClassLimits` | class | Limits for one class of elements; `None` leaves a measure unjudged. |
| `ClassQuality` | class | The worst measures of the elements of one class, and those past its limits. |
| `element_classes` | function | The class of each element of a shell mesh (`CLASSES`). |
| `lean_beyond_outline` | function | Per element, how far its columns lean beyond its partition's edges, in degrees (R9.49). |
| `outline_step` | function | Per element, the lean its partition's edges have in its bay alone, in degrees (R9.50). |
| `class_quality` | function | The quality of each class of a shell mesh's elements, in the order of `CLASSES`. |
| `class_failures` | function | One line per class with elements past its limits; empty where the mesh is within them all. |

## `implicit_geometry_kernel.mesh.quality.ears`

Ears of a face mesh: triangles at a corner of the boundary, judged against what the corner allows. Module, 92 lines, [source](../../../src/implicit_geometry_kernel/mesh/quality/ears.py).

| Name | Kind | Summary |
|---|---|---|
| `ear_quality` | function | The ears among the `elements` of one face mesh, each beside what its corner allows. |

## `implicit_geometry_kernel.mesh.quality.jacobian`

Element Jacobian quality: scaled Jacobian and condition number (R9.21). Module, 198 lines, [source](../../../src/implicit_geometry_kernel/mesh/quality/jacobian.py).

| Name | Kind | Summary |
|---|---|---|
| `linear_jacobian_quality` | function | Scaled Jacobian and condition number of each linear element. |
| `curved_jacobian_quality` | function | Scaled Jacobian and condition number of each 8-node quad and 6-node triangle. |

## `implicit_geometry_kernel.mesh.quality.metrics`

Aspect ratio and Jacobian of a shell mesh, one row per partition run. Module, 478 lines, [source](../../../src/implicit_geometry_kernel/mesh/quality/metrics.py).

| Name | Kind | Summary |
|---|---|---|
| `MeshRunQuality` | class | Quality of the elements that lie on one partition (a shell-graph run). |
| `volume_ratio_from_edges` | function | Largest neighbour jump of `volume`, read from an edge table. |
| `element_quality` | function | One `QUALITY_DTYPE` row per element. |
| `quality_rollup` | function | One `MeshRunQuality` per partition, read from the element table. |
| `mesh_quality` | function | One `MeshRunQuality` per partition that has elements. |
| `MeshCheck` | class | Transparent rollup a study reads off a finished shell mesh. |
| `mesh_check` | function | Read `MeshCheck` from a shell mesh, quality table, and health hits. |

## `implicit_geometry_kernel.mesh.quality.shape`

Shape-function derivatives of the curved 8-node quad and 6-node triangle. Module, 50 lines, [source](../../../src/implicit_geometry_kernel/mesh/quality/shape.py).

| Name | Kind | Summary |
|---|---|---|
| `quad8_derivatives` | function | `(2, 8)` derivatives of the 8-node serendipity shape functions at `(xi, eta)`. |
| `tri6_derivatives` | function | `(2, 6)` derivatives of the 6-node triangle shape functions at `(xi, eta)`. |

## `implicit_geometry_kernel.mesh.section_probe`

A probe of the shell mesh: the mesh's own section in a plane (decision 0041, plan CR11). Module, 208 lines, [source](../../../src/implicit_geometry_kernel/mesh/section_probe.py).

| Name | Kind | Summary |
|---|---|---|
| `MeshSegment` | class | Where the plane crosses one element. |
| `MeshSegment.interpolate` | method | A nodal field `(n_nodes, ...)` at the segment's two ends. |
| `MeshSection` | class | The section of a shell mesh in a plane. |
| `MeshSection.z` | property |  |
| `MeshSection.points` | method | All segment ends, `(2 n, 3)`. |
| `MeshSection.by_partition` | method |  |
| `probe_mesh` | function | The section of `mesh` in the plane `z` = const, or through `origin` normal to `normal`. |

## `implicit_geometry_kernel.mesh.shell`

Conforming blade shell mesh (quads on skin/webs, triangles on ribs/tip). Package, 71 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/__init__.py).

## `implicit_geometry_kernel.mesh.shell.blocks`

The block graph of a partition shell mesh: its topology, before any node. Module, 258 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/blocks.py).

| Name | Kind | Summary |
|---|---|---|
| `PartitionMeshError` | class | The blade is outside what the partition mesher handles yet. |
| `BlockGraphError` | class | A block graph the mesher cannot fill; the message names the block and the row. |
| `ShellBlock` | class | One block: a member between two neighbouring mesh lines, over one bay. |
| `BlockMember` | class | One member's mesh lines and counts at each of its stations. |
| `BlockGraph` | class | The blocks of a partition shell mesh, their lines and their counts. |
| `BlockGraph.member` | method | The member called `name`. |
| `BlockGraph.blocks` | method | Every block, member by member and bay by bay. |
| `BlockGraph.check` | method | Refuse a graph the mesher cannot fill, before any node is placed. |

## `implicit_geometry_kernel.mesh.shell.close_lines`

Layer edges as mesh lines of the shell, where they come close to another line or cross one (decision 0052). Module, 149 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/close_lines.py).

## `implicit_geometry_kernel.mesh.shell.counts`

Column counts of a shell segment along the span, solved as one problem. Module, 125 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/counts.py).

| Name | Kind | Summary |
|---|---|---|
| `solve_counts` | function | Column count of one segment at each of its stations, of least cost. |

## `implicit_geometry_kernel.mesh.shell.curvature_class`

Element quality of a shell mesh by the curvature class of the surface under it. Module, 134 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/curvature_class.py).

| Name | Kind | Summary |
|---|---|---|
| `curvature_classes` | function | The curvature class of each element of `mesh`. |
| `quality_by_class` | function | Scaled Jacobian of the skin and web quads of `mesh`, by curvature class. |

## `implicit_geometry_kernel.mesh.shell.face_coordinates`

A node inside a rib or the tip closure as a weighted sum of its face's ring (decision 0055). Module, 95 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/face_coordinates.py).

| Name | Kind | Summary |
|---|---|---|
| `face_coordinates` | function | Each face-interior node as a weighted sum of its face's boundary nodes (decision 0055). |

## `implicit_geometry_kernel.mesh.shell.fibre`

Fibre angles of layers on a shell mesh: the fibre rules of decision 0051, evaluated. Module, 107 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/fibre.py).

| Name | Kind | Summary |
|---|---|---|
| `layer_angles` | function | Each element's layer angles from the fibre rules of the extents that cover it. |

## `implicit_geometry_kernel.mesh.shell.fields`

Per-element (t, z) coordinates, thickness fields and per-node thickness on a shell mesh. Module, 1,517 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/fields.py).

| Name | Kind | Summary |
|---|---|---|
| `element_tz` | function | `(t, z)` of each element's centroid on its partition's patch. |
| `sample_thickness` | function | Element thickness with `fields` (`{partition name: ThicknessField}`) applied. |
| `node_thickness` | function | Area-weighted mean thickness of the elements around each node, metres. |
| `node_curvature` | function | Principal curvatures, directions and kind at each node of one partition (decisions 0017, 0029). |
| `element_normals` | function | Unit normal of every element by Newell's method, in the element's node order, `(n_elements, 3)`. |
| `node_frame` | function | Orthonormal surface frame at each node of one partition, from its analytic patch. |
| `element_curvature` | function | Principal curvatures, directions and kind at each element centroid (decisions 0017, 0029). |
| `TensorSamples` | class | `SurfaceTensors` sampled on a shell mesh. |
| `surface_tensors` | function | Fundamental forms, shape operator, H, K and area element on one partition (decision 0017). |
| `geometric_error` | function | Each element's distance from the mid-surface it replaces: estimated (R9.23) or measured (R9.24). |
| `area_report` | function | True surface area of each skin, web and stringer partition against its mesh area. |
| `SubPartitionAssignment` | class | Per-element properties after applying sub-partitions (decision 0016). |
| `assign_sub_partitions` | function | Apply `SubPartition` bands to a shell mesh. |
| `LayerAssignment` | class | Per-element laminate keys after placing layer extents (decisions 0028 and 0031). |
| `assign_layer_extents` | function | Stack `LayerExtent` layers on each element. |
| `apply_layer_extents` | function | `mesh` with each covered element's `layers`, `layer_thicknesses`, `thickness` and `eccentricity` from the extents. |
| `node_parameters` | function | Each node's host and arc position at its station (decision 0038). |
| `layer_intervals` | function | Each element's layers as intervals of `n` through the wall (decision 0036). |

## `implicit_geometry_kernel.mesh.shell.frames`

Geometric frames on a shell mesh: oriented normals, reference frames, directors, seam checks. Module, 407 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/frames.py).

| Name | Kind | Summary |
|---|---|---|
| `ReferenceFrames` | class | Orthonormal frames at sample points of one partition. |
| `axis_directions` | function | The reference axis tangent `d3` at each `z`, `(n, 3)` unit: the default reference axis of E. |
| `chord_directions` | function | The section's chord direction at each `z`, leading edge to trailing edge, as placed. |
| `ElementAxes` | class | One reference frame per element, at its centroid. |
| `ElementAxes.basis` | property | The laminate frame E of each element, `(n_elements, 3, 3)`, rows `e1`, `e3 x e1`, `e3` in `xyz`. |
| `element_axes` | function | The reference axis on every element, and its angle from the element's first edge. |
| `reference_frames` | function | Frames from a global reference axis projected onto the surface, on one partition. |
| `nodal_directors` | function | One unit director per node per partition, from the patch, in the mesh's normal sense. |
| `SeamReport` | class | Normal jump across one partition boundary of the skin. |
| `check_seams` | function | Normal jumps across every skin partition boundary of a partition mesh. |

## `implicit_geometry_kernel.mesh.shell.invariants`

Hard invariants of a shell mesh: the pass/fail gate under the quality report. Module, 575 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/invariants.py).

| Name | Kind | Summary |
|---|---|---|
| `ShellMeshInvariantError` | class | A shell mesh broke one or more hard invariants; `problems` lists them. |
| `check_shell_mesh` | function | Problems with `mesh` as messages; empty when every invariant holds. |
| `check_skeleton` | function | Problems with the mesh's skeleton lines as messages (decision 0015); empty when none. |
| `junction_offsets` | function | `(node, member, z, d_skin, d_member)` for every junction node at a station. |
| `check_junctions` | function | Junction nodes off the skin or member mid-line, as messages (decision 0017). |
| `check_quadratic_shell_mesh` | function | Problems with a curved `QuadraticShellMesh`. |
| `assert_quadratic_shell_mesh` | function | Return the curved `mesh` if `check_quadratic_shell_mesh` finds nothing, else raise. |
| `assert_shell_mesh` | function | Return `mesh` if every invariant holds, else raise `ShellMeshInvariantError`. |

## `implicit_geometry_kernel.mesh.shell.line_order`

The order round the ring of the shell's mesh lines that share a point (R9.9). Module, 68 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/line_order.py).

## `implicit_geometry_kernel.mesh.shell.morph`

Move a partition mesh onto a changed blade with the same connectivity (frozen topology). Module, 161 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/morph.py).

| Name | Kind | Summary |
|---|---|---|
| `morph_mesh` | function | Node coordinates of `mesh` (made on `geo`) placed on `new_geo`, same node ids. |
| `node_jacobian` | function | `dX/dp` of every node of `mesh` (made on `geo_at(p)`), `(n_nodes, 3)`. |

## `implicit_geometry_kernel.mesh.shell.node_records`

Point records of shell mesh nodes (decision 0036, 0038; plan CR8). Module, 130 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/node_records.py).

| Name | Kind | Summary |
|---|---|---|
| `NodeRecords` | class | Per node of a shell mesh: where it is and the geometry a wall model needs there. |
| `NodeRecords.area_ratio` | method | `det(1 - n S) = 1 - 2 H n + K n²`: parallel-surface area at `n` per unit area. |
| `NodeRecords.band_area` | method | `∫ det(1 - n S) dn` from `n0` to `n1`: a layer's volume per unit mid-surface area. |
| `node_records` | function | The point record of every node of `mesh` built from `geo` (plan CR8). |

## `implicit_geometry_kernel.mesh.shell.orient`

Element orientation, crossed-triangle repair and welding for the shell mesh. Module, 326 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/orient.py).

| Name | Kind | Summary |
|---|---|---|
| `orient_shell_elements` | function | Public wrapper: reorder element corners so normals follow the shell rule. |

## `implicit_geometry_kernel.mesh.shell.partition_mesh`

The (t, z) partition mesher: a structured quad grid on every partition (decision 0015). Module, 2,619 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/partition_mesh.py).

| Name | Kind | Summary |
|---|---|---|
| `station_ring_points` | function | The skin loop's vertices of a section's shell graph, in loop order, as one closed ring. |
| `junction_edge` | function | Target edge at a web foot for junction refinement. |
| `partition_mesh` | function | A structured (t, z) quad mesh of the blade's skin and webs, with rib and tip triangles. |

## `implicit_geometry_kernel.mesh.shell.partition_shares`

The share of each partition an element covers, where a mesh line is not on the partitions' edge (R9.42). Module, 222 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/partition_shares.py).

| Name | Kind | Summary |
|---|---|---|
| `partition_shares` | function | Per element, the partitions it covers and the share of its area on each (R9.42). |
| `shared_wall` | function | The wall of an element that covers several partitions: each partition's wall at its share (R9.42). |
| `with_shared_walls` | function | `mesh` with the wall of every element that covers a second partition shared between them (R9.42). |

## `implicit_geometry_kernel.mesh.shell.quadratic`

Optional curved, second-order shell mesh: 8-node quads and 6-node triangles (plan G20). Module, 667 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/quadratic.py).

| Name | Kind | Summary |
|---|---|---|
| `FoldedElementsWarning` | class | `quadratic_shell_mesh` made curved elements that fold (decision 0033, rule 7). |
| `QuadraticShellMesh` | class | A shell mesh with a curved mid-side node on every element edge. |
| `QuadraticShellMesh.n_linear` | property | Number of corner (linear mesh) nodes; mid-side nodes start here. |
| `QuadraticShellMesh.element_type` | property | `quad8` or `tri6` for each element. |
| `QuadraticShellMesh.quads` | property | Indices of the 8-node quads. |
| `QuadraticShellMesh.triangles` | property | Indices of the 6-node triangles. |
| `QuadraticShellMesh.name` | property | Mesh region of each element (as `ShellMesh.name`). |
| `QuadraticShellMesh.surface` | property | `skin`, `web`, `stringer`, `rib` or `tip_closure`. |
| `QuadraticShellMesh.partition` | property | The cut's partition of each element. |
| `QuadraticShellMesh.thickness` | property | Element thickness, metres. |
| `QuadraticShellMesh.eccentricity` | property | Cap eccentricity of each element, metres (see `ShellMesh.eccentricity`). |
| `QuadraticShellMesh.layers` | property | Layer labels of each element. |
| `QuadraticShellMesh.layer_thicknesses` | property | Layer thicknesses of each element, metres. |
| `QuadraticShellMesh.layer_angles` | property | Fibre angle of each element's layers, radians about E's `e1` (see `ShellMesh.layer_angles`). |
| `QuadraticShellMesh.stations` | property | Span stations of the linear mesh. |
| `QuadraticShellMesh.constructor` | property | How each linear element was built. |
| `QuadraticShellMesh.bay` | property | Span bay (or rib station) of each element. |
| `QuadraticShellMesh.skeleton` | property | Skeleton lines of the linear mesh (corner node ids). |
| `QuadraticShellMesh.geometry_digest` | property | Geometry digest of the linear mesh. |
| `QuadraticShellMesh.edge_use` | method | How many elements use each corner edge (as `ShellMesh.edge_use`). |
| `QuadraticShellMesh.digest` | method | SHA-256 of the linear mesh's `ShellMesh.digest` and the mid-side nodes. |
| `QuadraticShellMesh.provenance_record` | method | The linear mesh's `ShellMesh.provenance_record` with `order = 2` and this mesh's counts and digest in `details`. |
| `QuadraticShellMesh.provenance` | method | The linear mesh's `ShellMesh.provenance` with `order = 2` and this mesh's counts and digest. |
| `scaled_jacobians` | function | Smallest scaled Jacobian of each curved element. |
| `quadratic_shell_mesh` | function | The curved 8-node / 6-node version of `mesh` (plan G20). |

## `implicit_geometry_kernel.mesh.shell.random_field`

Spatially correlated random fields on a shell mesh: Karhunen-Loeve expansion (plan RB13, R9.25). Module, 274 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/random_field.py).

| Name | Kind | Summary |
|---|---|---|
| `KarhunenLoeve` | class | A truncated Karhunen-Loeve expansion of a correlated field on points (R9.25). |
| `KarhunenLoeve.variance_fraction` | property | Share of the total variance the kept modes carry, `sum(lambda) / (sigma^2 A)`. |
| `KarhunenLoeve.sample` | method | The field for standard normal coefficients `xi`. |
| `KarhunenLoeve.covariance` | method | `(n, n)` covariance of the truncated field at the points, `Phi Lambda Phi^T`. |
| `KarhunenLoeve.variance` | method | `(n,)` pointwise variance of the truncated field (at most `sigma^2`). |
| `KarhunenLoeve.offset_covariance` | method | `(n, 3, 3)` covariance of each point's position when the field offsets it along `normals`. |
| `karhunen_loeve` | function | Karhunen-Loeve expansion of `sigma^2 rho(\|x - y\| / length)` on weighted points (R9.25). |
| `node_areas` | function | Node numbers on the chosen sheets and the area each stands for (a fan per element, shared equally). |
| `shell_karhunen_loeve` | function | Karhunen-Loeve expansion of a correlated field over a shell mesh's sheets (R9.25). |

## `implicit_geometry_kernel.mesh.shell.reach`

Global reach of a shell mesh's offsets (decision 0048, plan RB9). Module, 87 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/reach.py).

| Name | Kind | Summary |
|---|---|---|
| `shell_medial_radii` | function | Medial radii on both sides of every node of the chosen sheets of `mesh` (R11.22). |

## `implicit_geometry_kernel.mesh.shell.share_rates`

How fast each element's layer shares change with the edges of the layers (R9.47). Module, 198 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/share_rates.py).

| Name | Kind | Summary |
|---|---|---|
| `layer_share_rates` | function | The rate of each element's layer shares with each layer edge, per metre along the host (R9.47). |

## `implicit_geometry_kernel.mesh.shell.shell_mesh`

The blade's conforming shell mesh: quads on the skin and webs, polygons on ribs and the tip. Module, 188 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/shell_mesh.py).

| Name | Kind | Summary |
|---|---|---|
| `shell_mesh` | function | The blade's conforming shell mesh, sized by the edge length `h` (metres). |
| `column_shell_mesh` | function | `shell_mesh` with the choice of how column counts run along the span. |

## `implicit_geometry_kernel.mesh.shell.sizing`

Curvature metric tensor for shell-mesh sizing, and element quality measured in it. Module, 142 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/sizing.py).

| Name | Kind | Summary |
|---|---|---|
| `CurvatureMetric` | class | Metric tensors at sample points: eigenvalues `lam` (`(n, 2)`, 1/m^2) along `d1`, `d2` (`(n, 3)`). |
| `CurvatureMetric.lengths` | property | Target edge length along `d1` and `d2`, `(n, 2)`, metres. |
| `CurvatureMetric.matrix` | property | The metric as a 3x3 tensor on the tangent plane, `(n, 3, 3)`. |
| `CurvatureMetric.edge_length` | method | Metric length `sqrt(e^T M e)` of edge vectors `(n, 3)` (one per sample) or `(n, m, 3)`. |
| `curvature_metric` | function | The chordal-error metric of `SurfaceTensors`. |
| `MetricQuality` | class | Each element's edges measured in the curvature metric at its centroid. |
| `metric_quality` | function | Measure every skin, web and stringer element of `mesh` in the curvature metric. |

## `implicit_geometry_kernel.mesh.shell.smooth_section`

Smooth section curves for the partition mesher (decision 0017, plan item L4b). Module, 65 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/smooth_section.py).

| Name | Kind | Summary |
|---|---|---|
| `UnderSampledSection` | class | A section loop's points are too sparse to spline (leave-one-out check failed). |
| `check_curve` | function | Leave-one-out check of `curve`: raise or warn when a knot is off by more than the tolerance. |

## `implicit_geometry_kernel.mesh.shell.span_fairing`

A strip's columns faired along the span. Module, 153 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/span_fairing.py).

| Name | Kind | Summary |
|---|---|---|
| `same_columns` | function | The joins of a bay whose two rows share their `n + 1` columns. |
| `fair_strip` | function | A strip's node places faired along the span, through the bays where its count changes. |

## `implicit_geometry_kernel.mesh.shell.span_walls`

The wall of an element that a span window's end lies inside (R9.46). Module, 111 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/span_walls.py).

| Name | Kind | Summary |
|---|---|---|
| `with_span_shared_walls` | function | `mesh` with the wall of every element a window's end lies inside taken at the covered share (R9.46). |

## `implicit_geometry_kernel.mesh.shell.spanwise`

Leading- and trailing-edge span lines and the sagitta checks that refine stations. Module, 223 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/spanwise.py).

## `implicit_geometry_kernel.mesh.shell.stations`

Span stations of the shell mesh: target edge length, anchor and drop stations, grading. Module, 365 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/stations.py).

| Name | Kind | Summary |
|---|---|---|
| `mesh_stations` | function | Span stations of the mesh. |

## `implicit_geometry_kernel.mesh.shell.tolerance`

Tolerance propagation: covariance of shell-mesh node positions from covariance of blade inputs. Module, 283 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/tolerance.py).

| Name | Kind | Summary |
|---|---|---|
| `NodePositionJacobian` | class | Derivatives of every node position of a mesh with respect to named blade inputs. |
| `NodePositionJacobian.n_nodes` | property | Number of nodes. |
| `NodePositionJacobian.column` | method | `(n_nodes, 3)` derivative of every node in one parameter. |
| `NodePositionJacobian.flat` | method | `(3 n_nodes, n)` Jacobian, rows `x0, y0, z0, x1, ...`. |
| `NodePositionJacobian.linearised` | method | First-order prediction of the node positions at another parameter vector. |
| `node_position_jacobian` | function | Jacobian of every node position of `mesh` in named inputs of `geo`. |
| `NodePositionCovariance` | class | First-order covariance of node positions (R9.22). |
| `NodePositionCovariance.parameters` | property | Parameter names, in column order. |
| `NodePositionCovariance.cov` | method | `(3, 3)` covariance of node `k` (with itself, or with node `l`). |
| `NodePositionCovariance.covariances` | method | `(n_nodes, 3, 3)` covariance of every node with itself. |
| `NodePositionCovariance.std` | method | `(n_nodes, 3)` standard deviation of each coordinate. |
| `NodePositionCovariance.radial_std` | method | `(n_nodes,)` root-mean-square displacement, `sqrt(trace(cov_k))`. |
| `NodePositionCovariance.std_along` | method | `(n_nodes,)` standard deviation of the displacement along one direction per node. |
| `NodePositionCovariance.correlation` | method | Correlation of the displacements of nodes `k` and `l` along given directions. |
| `NodePositionCovariance.full` | method | Covariance of the stacked coordinates of `nodes` (all by default), `(3m, 3m)`. |
| `NodePositionCovariance.variance_shares` | method | Share of node `k`'s variance along `direction` owed to each parameter. |
| `node_position_covariance` | function | First-order covariance of the node positions of `mesh` from tolerances on inputs of `geo` (R9.22). |

## `implicit_geometry_kernel.mesh.shell.types`

The shell mesh record types: `ShellMesh` and `MeshRecipe`. Module, 418 lines, [source](../../../src/implicit_geometry_kernel/mesh/shell/types.py).

| Name | Kind | Summary |
|---|---|---|
| `MeshRecipe` | class | The controls that built a shell mesh, and the edge they resolved. |
| `SkeletonLine` | class | One tagged skeleton line of a shell mesh, with its node at each station (decision 0015). |
| `SkeletonLine.terminates` | property | True when the feature starts or stops inside the meshed span (held or absent at some station). |
| `ShellMesh` | class | Nodes and elements of the blade shell, with per-element shell data. |
| `ShellMesh.quads` | property |  |
| `ShellMesh.triangles` | property |  |
| `ShellMesh.polygons` | property |  |
| `ShellMesh.pentagon_rows` | method | The two rows of a five-sided skin or web element: `(wide, narrow)` node ids. |
| `ShellMesh.station_nodes` | method | Sorted ids of the nodes on station `stations[index]` (`0` is the root, `-1` the tip). |
| `ShellMesh.edge_use` | method | How many elements use each edge (2 on a smooth sheet, more at a junction). |
| `ShellMesh.digest` | method | SHA-256 of the mesh content: nodes, connectivity, surfaces, partitions, thickness, eccentricity. |
| `ShellMesh.mesher` | property | The mesher that built the skin and web elements. |
| `ShellMesh.provenance_record` | method | The `Provenance` of this mesh. |
| `ShellMesh.provenance` | method | What built this mesh, as one JSON-ready dict (decision 0047). |

## `implicit_geometry_kernel.mesh.solid`

The kernel's partition-conformal solid meshes (decision 0049, BG-106). Package, 14 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/__init__.py).

## `implicit_geometry_kernel.mesh.solid.bends`

The columns of the skin loop at bends tighter than the wall is thick (R14 Section 3.2, BG-249). Module, 53 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/bends.py).

| Name | Kind | Summary |
|---|---|---|
| `TightBend` | class | A run end in a bend whose normals cross before they reach the wall's inner face. |
| `tight_bends` | function | The tight bends at the loop's run ends, but not the corner of a sharp wedge. |

## `implicit_geometry_kernel.mesh.solid.blunt`

The blunt base a trailing-edge wedge ends on (R14 Section 3.3, BG-246). Module, 245 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/blunt.py).

| Name | Kind | Summary |
|---|---|---|
| `BaseFace` | class | A blunt base of the outline: its two corners, the last disc's centre and where it touches the base. |
| `base_face` | function | The base the outline `ring` ends in near the point `near`, or `None` at a sharp edge. |
| `base_corners` | function | The points inside the loop's run `k` that are corners of a blunt base. |
| `wedge_on_base` | function | `(start, tip, end)` on the loop of the wedge that ends on `base`, or `None` where a side has a whole wall there. |

## `implicit_geometry_kernel.mesh.solid.chords`

The area between a region's outline and the element edges laid on it (R14 Section 3.4, BG-252). Module, 156 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/chords.py).

| Name | Kind | Summary |
|---|---|---|
| `mean_thickness` | function | Twice the area of a thin region over its perimeter [m]. |
| `chord_area` | function | One region's area in its elements less the area under its outline, from the slivers [m²]. |

## `implicit_geometry_kernel.mesh.solid.closure`

Closing a trailing-edge wedge layer by layer (R14 Section 3.3). Module, 234 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/closure.py).

| Name | Kind | Summary |
|---|---|---|
| `cut_to` | function | A column's row-line `depths` stopped at `stop`; a line within `merge` of it ends on it. |
| `true_depth` | function | The distance from `X` to the segments `(A, B)` and the nearest point on them. |
| `own_segments` | function | Which segments `(A, B)` of one closed ring are on the side of `o`, not of `foot`: nearer to it along the ring. |
| `leaving_depth` | function | The depth at which the wall at `o` leaves its own ground, less than or equal to its own stack `own`. |
| `FacingColumns` | class | Two columns of a wedge that meet on the medial axis, as one line from outline to outline. |
| `FacingColumns.place` | method | The place of `depth` of wall `w` (0 the first, 1 the second). |
| `FacingColumns.depth` | method | Wall `w`'s depth at a `place`. |
| `interface_columns` | function | The loop positions from `lo` to `hi` where an interface of the wall meets the place its column stops at. |
| `tail_events` | function | The places `0 <= s < hi` past the loop's corner where the half depth of the tail equals one of `lines`. |
| `rows_between` | function | A segment's elements `(l0, l1, r0, r1, rl0, rl1, rr0, rr1, row)`, row by row: none crosses a layer interface. |

## `implicit_geometry_kernel.mesh.solid.face_feet`

A web row line's foot on a spar cap's end face (R14 Section 3.5, BG-303). Module, 101 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/face_feet.py).

| Name | Kind | Summary |
|---|---|---|
| `FaceFoot` | class | The arc coordinate of an end face's column, with how far down the face the foot is. |
| `share_of` | function | How far down its end face a foot is, or none for a foot that is on no face. |
| `foot_point` | function | The point `share` stands for on `face`; `into` is the wall's unit tangent towards the cap. |
| `foot_on_face` | function | The foot of the web line at `offset` along `m` on `face`, or none where it does not end there. |
| `corner_lines` | function | `(offset, foot)` of the row lines a web needs where some of its `feet` are on an end face. |
| `split_inner` | function | A strip's innermost element parted at the feet on its inner edge. |

## `implicit_geometry_kernel.mesh.solid.fans`

Columns that meet at the wall's inner corner in a bend tighter than the given layers are deep (R14 Section 3.7, BG-249). Module, 166 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/fans.py).

| Name | Kind | Summary |
|---|---|---|
| `Fan` | class | The columns from `lo` to `hi` on the loop, which all end on `corner`. |
| `Fan.holds` | method | Whether the column at `a` is one of these. |
| `Fan.column` | method | The loop's column `(mid, ray, c)` turned to run from its own point of the outline to the corner. |
| `fans` | function | The rounded bends of the loop that are tighter than the wall's `depth` at them, one stack deep on both sides. |

## `implicit_geometry_kernel.mesh.solid.layer_areas`

Refuse a layered section solid whose layers do not have the areas they were given (R14 Section 4, BG-302). Module, 160 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/layer_areas.py).

| Name | Kind | Summary |
|---|---|---|
| `GivenAreas` | class | The area each layer was given on each run of the loop, read before any layer's edge is moved. |
| `GivenAreas.misfits` | method | `(run, layer key, given area, meshed area, allowance)` of every layer that is off by more than its allowance. |
| `GivenAreas.lost` | method | `(run, layer key, given area, meshed area)` of the layers that reach into the `closing` ranges. |
| `GivenAreas.check` | method | Raise `ValueError` when a layer's meshed area is not the area it was given (`misfits`). |

## `implicit_geometry_kernel.mesh.solid.layer_cover`

Every layer given on a wall is in the section solid mesh without a hole (R14 Section 3.7, BG-276). Module, 45 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/layer_cover.py).

| Name | Kind | Summary |
|---|---|---|
| `holes` | function | `(layer, run, start, end)` of each hole wider than `slack`, in metres along the loop. |

## `implicit_geometry_kernel.mesh.solid.layered`

The layered solid of a blade: the shell mesh's layout pushed through the wall's layers (decision 0049). Module, 2,512 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/layered.py).

| Name | Kind | Summary |
|---|---|---|
| `SpanLayer` | class | One sub-layer of a layer of the geometry, over a span window (decision 0050 rule 7). |
| `SpanLayer.at` | method | The sub-layer is at `z` (its window's ends included). |
| `TopologyChangeError` | class | Two neighbouring stations of the layered solid have different section topologies. |
| `LayeredSolidMesh` | class | A blade's layered solid mesh (decision 0049; provisional, U5). |
| `LayeredSolidMesh.provenance_record` | method | The `Provenance` of this mesh (decision 0047). |
| `LayeredSolidMesh.provenance` | method | `provenance_record` as a plain dict, its details merged in. |
| `LayeredSolidMesh.n_nodes` | property | Number of nodes. |
| `LayeredSolidMesh.n_elements` | property | Number of elements. |
| `LayeredSolidMesh.basis` | property | Each element's wall frame E, `(E, 3, 3)`, rows `e1`, `e3 x e1`, `e3` in `xyz`; NaN where unset. |
| `LayeredSolidMesh.volumes` | method | `(E,)` each element's volume through its own shape functions (all its nodes), m^3. |
| `LayeredSolidMesh.min_jacobian` | method | `(E,)` the least Jacobian determinant of each element's corner map at its Gauss points. |
| `LayeredSolidMesh.shell_closure` | method | Distance from each shell node to the solid column under it, metres (decision 0050 rule 12). |
| `LayeredSolidMesh.node_positions` | method | `(N, 3)` the nodes carried onto `blade_field` by their records (decision 0050 rules 1 and 10). |
| `LayeredSolidMesh.node_velocities` | method | `(N, 3)` `dX/dp` of every node for a blade parameter (decisions 0045 and 0050 rule 10). |
| `LayeredSolidMesh.span_rates` | method | `(dX/dz, d2X/dz2)`, each `(N, 3)`: every node's first and second span rates at its record. |
| `LayeredSolidMesh.region_volumes` | method | Volume of each region, m^3. |
| `layered_solid_mesh` | function | The blade's layered solid mesh on the stations and columns of its shell mesh (decision 0049; provisional, U5). |

## `implicit_geometry_kernel.mesh.solid.overlaps`

Refuse a section solid mesh whose elements cover the same material twice (R14 Section 4, BG-293). Module, 87 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/overlaps.py).

| Name | Kind | Summary |
|---|---|---|
| `overlap_area` | function | `(area covered more than once, round-off of that area)`, in square metres. |
| `check_overlaps` | function | Raise `ValueError` when elements of a section solid mesh lie over each other. |

## `implicit_geometry_kernel.mesh.solid.section`

The section-plane solid mesh of a cut or jet (decision 0049, BG-106). Module, 4,136 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/section.py).

| Name | Kind | Summary |
|---|---|---|
| `SectionSolidMesh` | class | A conforming 2D mesh of one section's solid material (decision 0049). |
| `SectionSolidMesh.basis` | property | Each element's wall frame E, `(E, 3, 3)`, rows `e1`, `e3 × e1`, `e3` in `xyz`; NaN where unset. |
| `SectionSolidMesh.fibre_directions` | method | `(E, 3)` unit fibre directions in `xyz` at ply `angle` radians from `e1` about `e3`. |
| `SectionSolidMesh.provenance_record` | method | The `Provenance` of this mesh (decision 0047). |
| `SectionSolidMesh.provenance` | method | `provenance_record` as a plain dict, its details merged in. |
| `SectionSolidMesh.n_nodes` | property | Number of nodes. |
| `SectionSolidMesh.n_elements` | property | Number of elements. |
| `SectionSolidMesh.node_positions` | method | `(N, 2)` each wall node placed on `blade_field` at `z` by its record; NaN at a fill node. |
| `SectionSolidMesh.node_velocities` | method | `(N, 2)` `dX/dp` of every node for a blade parameter (decision 0045, 0050 rule 10). |
| `SectionSolidMesh.span_rates` | method | `(dX/dz, d2X/dz2)`, each `(N, 2)`: the nodes' first and second span rates (BG-105). |
| `SectionSolidMesh.thickness_velocities` | method | `(N, 2)` `dX/dt` of every node for the thickness `t` of layer `key` (decision 0036). |
| `SectionSolidMesh.element_areas` | method | `(E,)` each element's area in m², by Gauss quadrature on its isoparametric map. |
| `SectionSolidMesh.min_jacobians` | method | `(E,)` each element's smallest Jacobian determinant over its corners and Gauss points. |
| `SectionSolidMesh.region_areas` | method | Area of each region's elements, m². |
| `SectionSolidMesh.properties` | method | Area, centroid `(cx, cy)` and centroidal `Ixx, Iyy, Ixy` of the mesh, by quadrature. |
| `section_solid_mesh` | function | The conforming solid mesh of a section's material (decision 0049; provisional, U5). |

## `implicit_geometry_kernel.mesh.solid.wall_extents`

Layers that end inside a wall, in the section solid mesh (R14 Section 3.7, decision 0050 rules 3 and 7). Module, 769 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/wall_extents.py).

| Name | Kind | Summary |
|---|---|---|
| `on_partitions` | function | `on(partition)`: the extents on one partition at `z`, each with `(a, b)`. |
| `window_on` | function | `extent`'s window at `z` in the `t` of a partition it is on, within the partition. |
| `extent_thickness` | function | `thickness(host, layer key, t, default)` of `extents` at `z`. |

## `implicit_geometry_kernel.mesh.solid.web_ends`

How the layered solid follows a web's foot and a cap's end along the span (R14, decision 0060). Module, 160 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/web_ends.py).

| Name | Kind | Summary |
|---|---|---|
| `crossed_columns` | function | The shell's loop columns that are beside a web's foot at one station, and in it or past it at another. |
| `end_beyond` | function | The run end next past a stepped face `key`'s wide place, one run end at every station. |
| `parts_past_webs` | function | Where a partial layer's part goes on past a web that it ends at at another station. |
| `columns_under_webs` | function | Per layer key cut at a web's foot (`cuts`), the foot's other columns: `{column: (web, row line, cut's column)}`. |
| `elements_under_webs` | function | Per element of a cut layer under a web (`columns_under_webs`), the web's element that stands on it. |
| `face_snap` | function | The distance within which a run end or a shell column is on the end face `key` of mesher `me`. |

## `implicit_geometry_kernel.mesh.solid.web_extents`

Webs whose layers end along them, in the section solid mesh (R14 Section 3.7). Module, 580 lines, [source](../../../src/implicit_geometry_kernel/mesh/solid/web_extents.py).

## `implicit_geometry_kernel.mesh.tables`

Mesh tables: edges, corners, seams, failure adapters, CSV dump. Package, 17 lines, [source](../../../src/implicit_geometry_kernel/mesh/tables/__init__.py).

## `implicit_geometry_kernel.mesh.tables.checks`

Mesh failure queries: open loops, valence, near misses, T-junctions and the face checks. Module, 366 lines, [source](../../../src/implicit_geometry_kernel/mesh/tables/checks.py).

| Name | Kind | Summary |
|---|---|---|
| `valence_per_node` | function | Skin-edge valence when the node is on the skin, otherwise the valence on its own surface. |
| `near_misses` | function | Distinct node ids closer than `tol`. |
| `t_junctions` | function | A node lying in an edge without being one of its ends. |
| `trailing_face_failures` | function | Trailing-wrap quads that are shallow, inverted, or collapsed across a real edge. |
| `transition_band_failures` | function | Skin and web quads that kink, or jump in area, inside one region and bay. |
| `mesh_failures` | function | Elements past a threshold, grouped by constructor and bay. |

## `implicit_geometry_kernel.mesh.tables.dump`

CSV dump of the mesh tables and the summary written with it. Module, 281 lines, [source](../../../src/implicit_geometry_kernel/mesh/tables/dump.py).

| Name | Kind | Summary |
|---|---|---|
| `off_root_open_edges` | function | Open edges whose nodes are not both on the root station, grouped by region and kind. |
| `write_mesh_tables` | function | Write one CSV per mesh table, plus `summary.txt`. |

## `implicit_geometry_kernel.mesh.tables.geometry`

Edge and corner tables: dihedrals, chain turns, element normals and corner angles. Module, 442 lines, [source](../../../src/implicit_geometry_kernel/mesh/tables/geometry.py).

| Name | Kind | Summary |
|---|---|---|
| `diagonal_mins` | function | One `diagonal_min` per element. |
| `build_edges` | function | One row per undirected node pair, from the element loops. |
| `build_corners` | function | One row per corner of every element. |

## `implicit_geometry_kernel.mesh.tables.records`

Mesh table records: the vocabularies, the edge and corner dtypes, and the decision and seam dataclasses. Module, 174 lines, [source](../../../src/implicit_geometry_kernel/mesh/tables/records.py).

| Name | Kind | Summary |
|---|---|---|
| `StationDecision` | class | Why a span station is in the mesh, or why a grade refused to add one. |
| `StripDecision` | class | What one lofted strip did in one bay, including which strip made the bay an event. |
| `MeshEdge` | class | One undirected pair of node ids. |
| `OpenLoop` | class | A chain of edges used by one element. |
| `Corner` | class | One interior angle of one element, named by the node it sits on. |
| `Seam` | class | Two node ids that did not merge, or a node lying in the interior of an edge. |

## `implicit_geometry_kernel.mesh.tables.tables`

Mesh tables on a shell mesh: edges, open loops, the failure query, and the CSV dump. Module, 76 lines, [source](../../../src/implicit_geometry_kernel/mesh/tables/tables.py).

| Name | Kind | Summary |
|---|---|---|
| `assemble` | function | Edges, loops, corners, valence, near-misses, and T-junctions for a mesh whose elements are already set. |
