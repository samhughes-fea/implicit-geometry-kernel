# Choose a shell mesher

The kernel has one shell mesher, the (t, z) partition mesher of
[decision 0015](../../decisions/0015-partition-mesher.md). It gives one
conforming mesh of the whole blade: quads on the skin and web mid-surfaces, rib
and tip-closure faces as polygons, every element with its partition, thickness
and cap eccentricity. The ruled-strip mesher it replaced was deprecated in 0.9.7
and removed in 0.9.9; this page used to compare the two.

↑ [U · Use](../index.md) · derived in [R9](../../r/R9_shell_mesh.md) · measured in [V3](../../v/V3_mesh_convergence.md)

## What you get

| Call | Result |
|---|---|
| `shell_mesh(geo, h=0.05)` | the partition mesh, or `PartitionMeshError` |
| `shell_mesh(geo, h=0.05, zs=[...])` | the same on your own span stations |
| `shell_mesh(geo)`, `n_span=...`, `h_over_c=...`, `region_h=...`, `refine=...` | `TypeError` since 0.9.9: size the mesh by `h` |
| `shell_mesh(geo, h=0.05, method="ruled")` | `ValueError` since 0.9.9 |

| | Partition mesher |
|---|---|
| Nodes | On the skin and web mid-surfaces of each cut, to round-off |
| Chord-to-arc height | At most $\varepsilon = 0.0015c$, falling with $h$ |
| Sizing | One edge length `h` in metres |
| Region names | The cut's partitions: `skin_suction_surface:leading_edge`, `spar_cap_suction_surface`, `shear_web_0`, … ([decision 0020](../../decisions/0020-one-region-naming-scheme.md)) |
| Accepts | A closed skin loop whose partitions keep their order along the span (R9, Limit 1); webs, caps and partitions that start and stop on held lines. Every feasible catalogue layout on the test blades |
| Stringers | Meshed, as quad strips from the foot to a free edge |
| Skeleton | `mesh.skeleton`: a tagged line per web foot, partition boundary and band edge, with its node id at every station |

## Curved second-order elements

`mesh.quadratic_shell_mesh(mesh, geo)` ([decision 0021](../../decisions/0021-curved-second-order-shell-mesh.md))
turns a shell mesh into a curved one: every skin and web quad becomes an
8-node quad and every rib and tip triangle a 6-node triangle. The corners, their
ids, the element order, the skeleton and every per-element field stay the linear
mesh's; one mid-side node per edge is appended, shared by every element on the
edge. On the skin and webs it lies on the partition's smooth patch (decision
0017), so the elements follow the section's curvature; rib and tip edges stay
straight in their plane.

```python
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh, write_vtu
from implicit_geometry_kernel.mesh.shell import scaled_jacobians

linear = shell_mesh(geo, h=0.05)
curved = quadratic_shell_mesh(linear, geo)
assert (scaled_jacobians(curved) > 0.0).all()
write_vtu(curved, "blade_quadratic.vtu")   # VTK quadratic cells 23 and 22
```

On a prismatic NACA 0018 blade at $h$ = 0.25 m the skin area is within
$6.6\times10^{-6}$ of the mid-surface's against $6.9\times10^{-4}$ for the
4-node mesh. It takes longer than the linear mesh (a smooth patch per
partition): about 10 s on the benchmark blade at $h$ = 0.2 m. Node order per
element is the S8R / Gmsh / VTK order: corners, then the mid-sides of edges
0-1, 1-2, 2-3 (and 3-0). Nine-node quads are not offered.

## Benchmark against Gmsh

`mesh.gmsh.mesh_partitions(geo, h=...)` (extra `[mesh]`,
[decision 0019](../../decisions/0019-gmsh-benchmark-wrapper.md)) meshes the
partition mesher's own partitions with Gmsh: the same station rings, split at
the same skeleton lines (web feet, partition boundaries, band edges), the same
rib and tip faces, the same target edge `h`. Each partition piece between two
rib stations is one smooth loft through its station curves, so Gmsh places its
own nodes along the span (`per_bay=True` keeps the native stations as node
rows). The result is a `ShellMesh` with `constructor == "gmsh"`, so
`mesh_check`, `check_shell_mesh` and the writers run on it as on the native
mesh. `scripts/bench_shell_mesh.py` adds a `gmsh` row when Gmsh is installed.
It is a benchmark only: never pass a Gmsh mesh to an analysis in place of
`shell_mesh` (decision 0005).

The solid meshes have their own pair. `mesh.gmsh.section_solid_mesh(cut, h)` meshes a
section's exact solid regions with triangles and returns a `SectionSolidMesh`, as
`mesh.section_solid_mesh` does; `mesh.gmsh.span_solid_mesh(geo, zs, h)` meshes the
stretch of blade between stations with tetrahedra, to hold against
`mesh.layered_solid_mesh`. Elements carry the same region names and layer keys, so the
two compare region by region. `wall_size=` refines the walls alone.

```python
from implicit_geometry_kernel.mesh import section_solid_mesh
from implicit_geometry_kernel.mesh import gmsh as benchmark

cut = geo.section_at(2.0)
ours = section_solid_mesh(cut, element_size=0.02).region_areas()
theirs = benchmark.section_solid_mesh(cut, 0.02, wall_size=0.004).region_areas()
worst = max(abs(ours[name] / area - 1.0) for name, area in theirs.items())
```

`scripts/bench_solid_mesh.py` adds the torsion constant, which shows a mesh that is not
joined where areas do not. Results:
[V7, Section 3](../../v/V7_manufactured_and_independent.md).

## Recommendation

- Look at the shapes before you use the mesh: [Find out why a shell mesh looks wrong](bad_shell_mesh.md).
- Pass `h`. A blade the partition mesher refuses raises `PartitionMeshError`
  rather than falling back to another mesher.
- Look elements up by partition name (`mesh.partition`).

```python
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.invariants import check_shell_mesh

mesh = shell_mesh(geo, h=0.05)
assert set(mesh.constructor) >= {"partition"}
assert not check_shell_mesh(mesh)
```
