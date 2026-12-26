# 25 · The layered solid of a span chunk

`mesh.layered_solid_mesh(geo, shell)` builds the blade's wall as solid elements on
the shell mesh of the same blade (decisions
[0049](../../../docs/decisions/0049-kernel-ships-the-solid-mesh.md) and
[0050](../../../docs/decisions/0050-solids-follow-the-generalisation-rules.md)). It
meshes the section at every station of the shell mesh ([example 24](../24_section_solid_mesh/)),
with the section's columns on the shell's nodes, and joins neighbouring stations node
for node: a `Q8` sweeps into a `Hex20`, a `T6` into a `Wedge15`. Stations are joined by
node names (column and depth index), never by coordinates.

![Layered solid of a box-spar chunk and of a chunk across a web end](figures/layered_solid_mesh.png)

```python
from implicit_geometry_kernel.mesh import layered_solid_mesh, shell_mesh

shell = shell_mesh(geo, h=0.05, zs=[2.0, 2.25, 2.5, 2.75])   # any span chunk
solid = layered_solid_mesh(geo, shell, order=2)

solid.nodes, solid.elements, solid.kinds      # Hex20 and Wedge15 (Hex8, Wedge6 with order=1)
solid.bay, solid.region, solid.layer          # keys per element
solid.node_station, solid.node_shell          # each node's station, and the shell node above it
solid.shell_closure(shell)                    # distance from each shell node to its column
```

```bash
python examples/blade/25_layered_solid_mesh/layered_solid_mesh.py
```

About 70 seconds.

## The three cases

**A. Constant topology.** A box-spar chunk (2D-F-LC, NACA 2418, medial trailing edge)
from z = 2.0 to 2.75 m: 594 elements on four stations.

**B. Across a web end.** A three-web chunk (3A-CN-LE, NACA 0018) from z = 2.8 to
3.4 m. `shear_web_2` is at 2.8 and 3.0 m and gone at 3.2 m. Every station is meshed
in one topology: the web's foot columns stay where it is gone, held with the shell's
foot line (decision 0018), and its elements belong to the core there.

**C. A refusal.** A 5D-F-LE chunk from z = 1.85 to 3.0 m runs past the end of the aft
web into the part of the span where the trailing-edge wedge reaches the web's place.
The web's end itself is joined, but this change of the wedge is not yet, so the mesher
raises `TopologyChangeError` and names the two stations. It does not patch the gap.

## Checks

| # | Result | Asserted | A | B |
|---|---|---|---|---|
| 1 | Every element has a positive Jacobian and volume | > 0 | 594 elements | 306 elements |
| 2 | Each bay's volume equals Simpson's rule on the region areas | $2\times10^{-4}$ | $5.8\times10^{-5}$ | $3.0\times10^{-5}$ |
| 3 | Every face is shared by at most two elements | exact | 1344 interior faces | 669 |
| 4 | Each shell node lies on its solid column (median, largest) | printed | $1\times10^{-9}$ m, 0.22 mm | $9\times10^{-10}$ m, $1\times10^{-7}$ m |

The largest distance in A is at a web node: the shell's web surface and the section's
web mid-line differ by 0.2 mm there at h = 50 mm. The trailing-edge bond's own shell
node is the only one with no column.

![The first station of A at the suction-side cap and web, with the shell nodes](figures/layered_solid_mesh_layers.png)
