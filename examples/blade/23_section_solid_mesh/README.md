# 23 · The solid mesh of a section

`mesh.section_solid_mesh(cut_or_jet)` meshes the material of one section (decision
[0049](../../../docs/decisions/0049-kernel-ships-the-solid-mesh.md)). The loop is
meshed as columns through each layer stack, a web as a straight band whose row lines
end on loop columns, the trailing-edge wedge as two skins paired on its medial axis,
and the cores with triangles. Every layer interface and region boundary is a mesh
line, so the mesh conforms with no ties. The kernel places layers in metres and tags
each element with keys; materials and ply angles are bound downstream.

![Solid mesh of a box-spar section, with the web foot and trailing edge enlarged](figures/section_solid_mesh.png)

```python
from implicit_geometry_kernel.mesh import section_solid_mesh

mesh = section_solid_mesh(geo.section_at(2.5), element_size=0.02, order=2, field=geo)
mesh.nodes, mesh.elements, mesh.kinds          # Q8 and T6 (Q4 and T3 with order=1)
mesh.region, mesh.layer, mesh.stack_position   # keys per element, never a laminate
mesh.basis                                     # the wall frame E per element, in xyz
mesh.node_a, mesh.node_n                       # each node's place round and through the wall
```

```bash
python examples/blade/23_section_solid_mesh/section_solid_mesh.py
```

About 20 seconds. The section is a 2D-F-LC layout on a twisted, tapered NACA 2418
blade with the medial trailing edge, cut at z = 2.5 m.

## Checks

| # | Result | Asserted | Measured |
|---|---|---|---|
| 1 | Every element has a positive Jacobian | > 0 | 626 elements |
| 2 | Mesh area equals the area of the section's regions (`blade.solid_regions`) | $2\times10^{-4}$ | $6.4\times10^{-5}$ |
| 3 | Every interior edge is shared by exactly two elements | exact | 987 shared, 126 on the boundary |
| 4 | Area and second moments converge as the element size halves | falls | $I_{yy}$: $4.5\times10^{-4}$, $4.4\times10^{-5}$, $1.7\times10^{-6}$ |
| 5 | Each wall element's frame E is orthonormal | $10^{-9}$ | $7\times10^{-16}$ |

The regions are chord polylines and the mesh puts its mid-side nodes on the true
curves, so check 2 is the difference between the two, not a mesh error.

![Area and second moments of the mesh against element size](figures/section_solid_mesh_convergence.png)

The differences are from the mesh at h = 0.01 m.
