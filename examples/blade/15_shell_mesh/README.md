# 15 · The shell mesh

`mesh.shell.shell_mesh(geo, h=...)` (also on the `mesh` barrel) is the kernel's
mesh product: one conforming sheet for a whole blade, built by the (t, z)
partition mesher (decision 0015). The skin and web quads are the node source.
Every interior rib and the tip closure indexes those nodes, and the polygon
fill adds interior nodes only.

* Skin and web mid-surfaces are **all quads** on the partitions of the cut.
  Webs and caps that start or end along the span ride persistent mesh lines
  (decision 0018), so the loop keeps one node count at every station.
* The 3D views draw the **stored mesh**: skin and web quads, and rib and tip
  polygons. Perimeter nodes are the skin and web nodes of that station. The
  stored quality describes those elements.
* Every element carries its surface (`skin`, `web`, `rib`, `tip_closure`), the
  cut partition it lies on, and that partition's thickness, layers and cap
  eccentricity. The mesh also carries the recipe that built it and one quality
  row per element (aspect, skew, corner angles, Jacobian, area, shell volume,
  neighbour volume ratio, warp). Nodes stay on the skin mid-surface; a consumer
  applies the eccentricity in its constitutive law.

```python
from implicit_geometry_kernel.mesh import shell_mesh, write_mesh_tables, write_vtk

m = shell_mesh(geo, h=0.08)       # target edge in metres (required)
m = shell_mesh(geo, h=0.08, zs=[0.0, 1.0, 2.5, 4.0])   # your own span stations
write_mesh_tables(m, "figures/nrel_5mw")
write_vtk(m, "figures/nrel_5mw/nrel5mw.vtk")
```

The root, the tip, the ribs, ply drops, stringer ends, web and cap ends and key
crossings are the stations that stay put; regular stations fill the gaps. The
ruled-strip mesher, with its `n_span`, `h_over_c`, `region_h` and `refine`
sizing and the 5% chord default, was removed in 0.9.9.

The published meshes use h = 5% of the tip chord. `figures/nrel_5mw/` is the
NREL 5 MW blade. `figures/rm1/` is the DOE RM1 tidal rotor, 8.85 m. Each folder
holds the same files. The stem is `nrel5mw` or `rm1`.

* `{stem}_span.png` and `{stem}_tip.png` at 300 dpi. The span file is the
  leading edge above the trailing edge, root to the left, at equal metres.
  The tip file is the outer 4 m with the suction skin left out.
* `summary.txt` and the check tables: `nodes.csv`, `elements.csv`,
  `edges.csv`, `counts.csv`, `stations.csv`, `strips.csv`, `corners.csv`,
  `loops.csv`, `junctions.csv`, plus joinable `failures.csv` and
  `health_counts.csv` from the mesh health registry (classify/flag only).
  `timings.csv` is one row per mesh step (span stations, each station pass,
  the loft, the ribs, the quality, the edge assembly), with wall seconds and
  CPU seconds.
* `{stem}.vtk` for the stored faces, `{stem}.edges.vtk` for one line per mesh
  edge, `{stem}.corners.vtk` for one vertex per corner, and `{stem}.legend.txt`
  for the integer ids those files use (including `health_code` /
  `health_severity`). The pictures and the tables are already in the folders.
  The VTK files are written beside them when the script runs.
* To compare two study folders after a mesh change:

```bash
python examples/blade/15_shell_mesh/compare_studies.py figures/nrel_5mw figures/nrel_5mw_after
```

![NREL 5 MW span, h = 5% of the tip chord](figures/nrel_5mw/nrel5mw_span.png)

![NREL 5 MW tip, h = 5% of the tip chord](figures/nrel_5mw/nrel5mw_tip.png)

![DOE RM1 span, h = 5% of the tip chord](figures/rm1/rm1_span.png)

![DOE RM1 tip, h = 5% of the tip chord](figures/rm1/rm1_tip.png)

```bash
python examples/blade/15_shell_mesh/shell_mesh.py
```

The pictures need the private blade data (see
[`_shared/private_data.py`](../../_shared/private_data.py)); without it the script prints a line and
writes nothing. The span view draws faces with no edge stroke; the tip
close-up keeps a thin stroke. Colours come from
`implicit_geometry_kernel.plotting.panel_colour`, the same retro role palette
as example 09. Each view is an orthographic projection sized to the mesh at
300 dpi, with the span along the page, so the pixels fall on the quads. Each
figure's note gives the edge use: 2 on a smooth sheet, 3 where a web meets the
skin or a rib meets the skin, 4 where a rib crosses a web; open edges should lie
on the root only.

A bay between two close events stays short.

Known limits are in the [blade bug log](../../../docs/d/D7_bug_log/blade.md): a
region that runs out at a point (a cap end at the tip) is a thin wedge and so
is its fan; the IEA 15 blunt trailing edge near 16 % span folds in the section
geometry (BG-035, SG-030). `mesh.gmsh.mesh_partitions` meshes the same
partitions with Gmsh, as a benchmark only (decision 0019).
