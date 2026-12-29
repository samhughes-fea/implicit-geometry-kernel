# Mesh

↑ [docs](../../README.md) · [src](../../../src/implicit_geometry_kernel/mesh/README.md) ·
[examples](../../../examples/blade/15_shell_mesh/) ·
[tests](../../../tests/mesh/)

The blade's conforming shell mesh and everything a caller does with it: build it,
make it curved, put layers on it, read frames and point records off it, cut it with a
plane, check it and write it out. Every node and element is placed on the kernel's own
geometry; the mesh adds no geometry of its own ([decision 0005](../../decisions/0005-kernel-shell-mesh.md)).

**Import:** `implicit_geometry_kernel.mesh` (the names below), or a subpackage for the
rest; names outside `mesh.__all__` are internal and may change in any release
([API stability](../U5_stability.md)). The theory is [R9 · Shell mesh](../../r/R9_shell_mesh.md), the evidence
[V3 · Mesh convergence](../../v/V3_mesh_convergence.md), and every module and name is
listed in the [module map](../../d/D11_module_map/mesh.md).

## From a blade to a mesh

```python
from implicit_geometry_kernel.mesh import shell_mesh, quadratic_shell_mesh, write_vtu

mesh = shell_mesh(geo, h=0.05)            # ShellMesh: quads on skin and webs, polygons on ribs and tip
curved = quadratic_shell_mesh(mesh, geo)  # QuadraticShellMesh: 8-node quads, 6-node triangles
write_vtu(curved, "blade.vtu")
```

| Step | Call | Returns |
|---|---|---|
| Stations | `mesh_stations(geo, h=...)` | the span stations `shell_mesh` would use: anchors at members and drops, refined until the edge sagitta check passes |
| Mesh | `shell_mesh(geo, h=..., zs=None, sub_partitions=(), strict=False)` | `ShellMesh`; how it was sized is on `mesh.recipe` (`MeshRecipe`). `PartitionMeshError` when a blade breaks R9, Limit 1 |
| Curved elements | `quadratic_shell_mesh(mesh, geo)` | `QuadraticShellMesh`; `FoldedElementsWarning` (or an error with `strict=True`) when a curved element folds ([decision 0021](../../decisions/0021-curved-second-order-shell-mesh.md)) |
| Layers | `assign_layer_extents(mesh, geo, extents)` → `LayerAssignment`; `apply_layer_extents` returns the mesh with the layers set; `layer_intervals(mesh)` gives each layer's `n` interval ([decisions 0028, 0031, 0036](../../decisions/0028-layer-extents.md)); `layer_share_rates(mesh, geo, extents)` gives how fast each share changes with each layer edge, per metre along the host (R9.47) | [structure/05](../../../examples/structure/05_layer_extents/) |
| Stepped properties | `assign_sub_partitions(mesh, geo, subs)` → `SubPartitionAssignment` (thickness and eccentricity per band, nodes unmoved; [decision 0016](../../decisions/0016-property-only-sub-partitions.md)) | [structure/05](../../../examples/structure/05_layer_extents/) |
| Point records | `node_records(mesh, geo)` → `NodeRecords`: host, arc position, span, frame and curvatures per node; `node_parameters(mesh, geo)` for host and arc only ([decision 0038](../../decisions/0038-mesh-nodes-carry-their-parameters.md)) | [blade/34](../../../examples/blade/34_shell_mesh_outputs/) |
| Section of the mesh | `probe(mesh, z)` or `probe(mesh, origin=..., normal=...)` → `MeshSection` of `MeshSegment`s ([decision 0041](../../decisions/0041-a-section-is-a-probe-of-one-blade-field.md)) | |
| Design changes | `morph_mesh(mesh, geo, new_geo)` moves the nodes onto a changed blade with the same connectivity (frozen topology, R9.19); `node_jacobian(mesh, geo_at, p)` gives `d(nodes)/dp` for one parameter | node array `(n, 3)` |
| Tolerances | `node_position_jacobian(mesh, geo, parameters)` → `NodePositionJacobian`; `node_position_covariance(...)` → `NodePositionCovariance`: node covariance from an input covariance (R9.22). `BladeField.jet_covariance` is the section-level sibling | [blade/34](../../../examples/blade/34_shell_mesh_outputs/) |

The one mesher is the (t, z) partition mesher of
[decision 0015](../../decisions/0015-partition-mesher.md); [choose a mesher](../U3_how_to/choose_a_mesher.md)
says what it accepts and what each argument does. Region names follow the cut's
partitions ([decision 0020](../../decisions/0020-one-region-naming-scheme.md)).

## Checking a mesh

Three layers, from a hard gate to engineer judgement:

| Layer | Call | Use |
|---|---|---|
| Invariants | `mesh.shell.invariants.check_shell_mesh(mesh)` (messages, empty when every invariant holds), `assert_shell_mesh`, `check_skeleton`, `check_junctions(mesh, geo)`, `check_quadratic_shell_mesh` | pass/fail: coincident nodes, zero-area and folded elements, the skeleton, web-skin junctions. A failure is a kernel bug |
| Quality | `mesh_quality(nodes, elements, partition)` → `MeshRunQuality` per partition; `mesh_check(mesh)` → `MeshCheck`; `mesh.quality.element_quality` (aspect, skew and Jacobian per element) and `linear_jacobian_quality` / `curved_jacobian_quality` for the scaled Jacobian (R9.21) | numbers a study reports; for a badly shaped mesh start at [this guide](../U3_how_to/bad_shell_mesh.md) |
| Health | `run_mesh_health(mesh, HealthThresholds(...))` → `HealthHit`s, classified by `HEALTH_CLASSES` / `HEALTH_CODES` | flags for a person to look at; thresholds classify, they do not judge |

The failure queries `mesh_failures`, `trailing_face_failures`,
`transition_band_failures` and `off_root_open_edges` group elements past a threshold
by region and bay. `write_mesh_tables(mesh, folder)` dumps the edge, corner and
failure tables as CSV with a summary, and `diff_study_folders(before, after)` compares
two dumps. [Example 20](../../../examples/blade/20_shell_mesh_checks/) runs all of them.

## Writing a mesh out

| Call | Format |
|---|---|
| `write_vtu(mesh, path, cell_data=None)` | binary XML VTK, linear or quadratic |
| `write_solid_vtu(mesh, path, cell_data=None)` | the same file for a `SectionSolidMesh` or a `LayeredSolidMesh`, with region, layer and frame per cell (provisional) |
| `write_vtk(mesh, path)` | legacy ASCII VTK |
| `write_mid_surfaces(mesh, path)` | OBJ groups, STL solids or STEP shells, one per region (STEP needs `cadquery`) |

## Subpackages

| Subpackage | Holds |
|---|---|
| `mesh.shell` | the mesher (`partition_mesh`, `stations`, `spanwise`, `smooth_section`), the record types (`types`), curved elements (`quadratic`), fields on the mesh (`fields`: `(t, z)` per element, thickness, curvature, layers), frames (`frames`), point records (`node_records`), orientation (`orient`), invariants, the frozen-topology morph (`morph`), the curvature metric (`sizing`) and node covariance (`tolerance`) |
| `mesh.quality` | element metrics (`metrics`, `jacobian`, `shape`) and `MeshCheck` |
| `mesh.health` | the flag registry |
| `mesh.tables` | edge and corner tables, failure queries and the CSV dump |
| `mesh.export` | the VTK, VTU and mid-surface writers |
| `mesh.fill` | planar fills of a polygon: conforming Voronoi (`polygon_mesh_ring`) and Delaunay with Steiner points (`triangulate_ring`), used for rib and tip faces |
| `mesh.gmsh` | the optional Gmsh benchmark wrapper, extra `[mesh]` ([decision 0019](../../decisions/0019-gmsh-benchmark-wrapper.md)): `mesh_partitions` for the shell mesh, `section_solid_mesh` and `span_solid_mesh` for the solid meshes ([decision 0032](../../decisions/0032-solid-geometry-for-benchmarks.md)); never the production mesh |

## See also

- [blade](blade.md): the `BladeGeometry` every call above takes as `geo`
- [structure](structure.md): `LayerExtent` and `SubPartition`
- [frames](frames.md): the frames on mesh nodes and elements
- [geometry to mesh](../U3_how_to/geometry_to_mesh.md): the path from a cut to a mesh
