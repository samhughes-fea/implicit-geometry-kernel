# 27 · The layered solid on the blade field: velocities, span rates and a VTU file

A layered solid ([example 25](../25_layered_solid_mesh/)) keeps, for every wall
node, the record that places it on the blade field: its run, its position along the
run and its depth in the stack
([decision 0050](../../../docs/decisions/0050-solids-follow-the-generalisation-rules.md),
rules 1, 10 and 11). With the field of the same blade the mesh gives its design
velocities and span rates, and it writes to one VTU file with its regions, layers,
wall frames and provenance.

![Design velocity of the outboard chord on one station, and the span rates](figures/solid_mesh_on_the_field.png)

```python
from implicit_geometry_kernel.blade import BladeField
from implicit_geometry_kernel.mesh import layered_solid_mesh, shell_mesh, write_solid_vtu

shell = shell_mesh(geo, h=0.05, zs=[2.0, 2.25, 2.5])
solid = layered_solid_mesh(geo, shell, order=2)
field = BladeField(geo, zs=[0.0, 2.0, 2.125, 2.25, 2.375, 2.5, 6.0])

solid.node_positions(field)                           # the nodes carried onto the field
solid.node_velocities(field.derivative("chord[1]"))   # dX/dp of every node, fixed topology
solid.span_rates(field)                               # dX/dz and d2X/dz2 of every node
write_solid_vtu(solid, "solid.vtu", cell_data={"volume": solid.volumes()})
```

```bash
python examples/blade/27_solid_mesh_on_the_field/solid_mesh_on_the_field.py
```

About 60 seconds.

## What it shows

The blade is the box-spar blade of example 25 (2D-F-LC, NACA 2418, pinched trailing
edge), meshed from z = 2.0 to 2.5 m: 384 `Hex20` and `Wedge15` elements on three
stations.

**Positions.** The field has the mesh's stations and each bay's middle as stations
of its own, so it is exact there. Nodes on a station stay where they are. The
spanwise mid-side nodes, which the mesher puts at the middle of the chord between
two stations, move onto the twisted surface.

**Design velocity.** The parameter is the chord of the outboard station. The
section at z scales about the pitch axis by z / L, so the trailing edge, 0.7 chords
from the axis, moves most. Velocities are at fixed topology and fixed node records:
the mesh is not rebuilt.

**Span rates.** `dX/dz` and `d2X/dz2` of each node at its record. Simpson's rule on
`dX/dz` along a node line recovers the step between two stations.

**File.** `write_solid_vtu` writes cell data `region`, `region_kind`, `layer`
(integer codes, with the names in the file's JSON comment), the wall frame `e1`,
`e3`, `bay` and `section_element`, point data `station` and `shell_node`, and the
mesh's provenance record. Extra cell arrays go in `cell_data`. ParaView opens the
file directly. The wedges have the usual finite element winding, which is VTK's from
VTK 9.7 on; a reader built on VTK 9.6 or older reports them inside out.

## Checks

| # | Result | Asserted | Value |
|---|---|---|---|
| 1 | Station nodes do not move on the blade's own field; mid-side nodes move onto the surface | exact; under 0.1 mm | 0; 17 µm |
| 2 | The velocity is in the section plane and its largest value at each station is $(1 - 0.3)\,z/L$ | 3 % | 0.2333, 0.2625, 0.2917 against the same to four figures |
| 3 | Simpson's rule on `dX/dz` gives the step between two stations (median of 175 node lines) | $10^{-4}\,\Delta z$ = 25 µm | 11 µm |
| 4 | The file reads back node for node, with region names and the provenance digest | exact | 0.2 MB, 11 regions |
