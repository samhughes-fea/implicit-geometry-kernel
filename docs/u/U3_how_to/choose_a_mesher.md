# Choose a shell mesher

The kernel has two shell meshers. Both give one conforming mesh of the whole
blade: quads on the skin and web mid-surfaces, rib and tip-closure faces in
triangles, every element with its partition, thickness and cap
eccentricity. They differ in how they place nodes and in what they accept.

↑ [U · Use](../index.md) · derived in [R9](../../r/R9_shell_mesh.md) · measured in [V3](../../v/V3_mesh_convergence.md)

## Which one you get

`shell_mesh(geo, ...)` picks with `method="auto"`:

| Call | Mesher |
|---|---|
| `shell_mesh(geo, h=0.05)` | partition, if the blade suits it; ruled otherwise |
| `shell_mesh(geo)` (no size: $0.05c$ at the tip) | ruled |
| `shell_mesh(geo, h_over_c=0.04)`, `n_span=...`, `region_h=...`, `refine=...` | ruled |
| `shell_mesh(geo, h=0.05, method="partition")` | partition, or `PartitionMeshError` |
| `shell_mesh(geo, h=0.05, method="ruled")` | ruled |

`mesh.constructor` says which one ran: `"partition"` or `"ruled"` on the skin and
web elements.

## How they differ

| | Partition | Ruled-strip |
|---|---|---|
| Nodes | On the skin and web mid-surfaces of each cut, to round-off | Station nodes on the skin mid ring of the cut, to round-off ([BG-065](../../d/D7_bug_log/blade.md#bg-065), fixed) |
| Chord-to-arc height | At most $\varepsilon = 0.0015c$, falling with $h$ | At most $\varepsilon$; $0.84\varepsilon$ on the V3 blade, where the nose is sized by the sagitta edge |
| Sizing | One edge length `h` in metres | `h`, `h_over_c`, `n_span`, region sizes, span refinement windows |
| Region names | The cut's partitions: `skin_suction_surface:leading_edge`, `spar_cap_suction_surface`, `shear_web_0`, … | The region graph's: `le_su`, `cap_su`, `te_su`, `web_0`, … |
| Accepts | A closed skin loop whose partitions keep their order along the span (R9, Limit 1); webs, caps and partitions that start and stop on held lines. Every feasible catalogue layout on the test blades | Any blade the loft builds |
| Stringers | Meshed, as quad strips from the foot to a free edge | Not meshed |
| Skeleton | `mesh.skeleton`: a tagged line per web foot, partition boundary and band edge, with its node id at every station | None |
| Speed (6 m blade, $h$ = 0.08 m) | 12 s | 1 s |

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

## Recommendation

- For analysis, where the mesh should converge to the geometry: pass `h` and let
  `auto` choose the partition mesher. Check `mesh.constructor`.
- For a quick look, a figure, or a blade the partition mesher refuses: the ruled
  mesher, by default or with `method="ruled"`.
- Code that looks elements up by region name must use the names of the mesher it
  asked for. Asking with `h` alone changed meshers in 0.9.6, and with it the names
  (see [V6](../../v/V6_consumer_compatibility.md)).

```python
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.invariants import check_shell_mesh

mesh = shell_mesh(geo, h=0.05)
assert set(mesh.constructor) >= {"partition"}
assert not check_shell_mesh(mesh)
```
