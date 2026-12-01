# D1 · A traced call: from `Station` to the shell mesh

[Architecture](../architecture.md) describes the packages and the rules between
them. This page follows one call through them: the five steps of the
[tutorial](../tutorial.md), with the functions each step reaches, in the order
they run, and the R document that derives each one. The function lists were taken
by tracing the tutorial blade (two NACA stations, `2D-F-LC-0R`, a 10 m span) with
`sys.setprofile` at this version; internal names may move between releases, the
public calls will not ([API stability](../conventions/api/STABILITY.md)).

Module paths are relative to `implicit_geometry_kernel`.

## 1. `BladeGeometry(stations, "2D-F-LC-0R", ...)`

Construction is cheap: it builds laws and a region graph, and cuts nothing.

| Step | Function | Derived in |
|---|---|---|
| Read the layout code into a catalogue entry | `catalogue.system_layout.resolve_system_type` | [R5](../r/R5_section_layout.md), Section 3.1 |
| Turn web fractions, pivot fraction, gauges and station tables into span laws (PCHIP or linear by `span_interp`) | `blade.loft.loft_tables`: `_with_web_fractions`, `_as_pivot_fraction`, `_metres_law`, `_gauge_law`, `_as_span_table`; `blade.loft.loft._pchip_factory` | [R3](../r/R3_span_laws.md) |
| Separate the tip closure from the ribs | `blade.loft.loft._split_tip_closure` | [decision 0006](../decisions/0006-tip-closure-not-a-rib.md) |
| Compile the layout into the region graph | `blade.topology.layout_compile.graph_from_section_layout` | R5 |
| Anchor web laws on the pitch axis or the cap edges | `blade.loft.loft_layout._with_anchored_web_laws` | [R8](../r/R8_loft_members.md), Section 3.4 |

## 2. `geo.section_at(z)`

A cut builds one complete section at $z$: the aerofoil there, the layout there, the
walls, their mid-lines, the cells, all placed in the blade frame.

| Step | Function | Derived in |
|---|---|---|
| Morph the aerofoil between the two neighbouring stations; evaluate chord, twist and offsets | `blade.loft.loft_cut.interpolate` (`loft_tables._morph_surfaces`, `loft_cut._span_scalar`) | R3, (R3.14) |
| Evaluate the layout at $z$: webs live here, their feet and tilts, cap windows, pitch in metres | `blade.loft.loft_layout`: `_layout_at`, `_web_feet_at`, `_web_tilts_at`, `_pitch_metres_at` | R8 |
| Scale the walls when the section is smaller than the thinnest wall allows | `blade.loft.loft_cut`: `_min_thickness_scale`, `_scale_layout_metres`, `_scale_gauge` | R8, Section 3.2 |
| Build the aerofoil's signed distance field | `sdf.shapes.airfoil.from_surface_graphs` | [R2](../r/R2_aerofoils.md), [R4](../r/R4_sdf_csg.md) |
| Bind the section specification (gauges, twist) | `section.spec.section_spec.SectionSpec.from_kwargs` | |
| **Resolve** the station layout: floor the skin, place the webs, probe for the inner skin, step down when a web cannot land | `section.spec.layout_resolution.resolve_station_layout` (`clamp_skin_thickness_m`, `section.assembly.web_layout.resolve_web_anchors`, `_step_down_section_layout`) | [R10](../r/R10_feasibility.md) |
| **Build** the wall solids from the resolved layout | `section.assembly.from_layout.multicell_from_layout` | R5, R4 |
| Mid-lines of each wall, in the blade frame | `section.midlines.export.build_shell_midline_strips`, `section.walls.walls.to_midline` | [R6](../r/R6_midsurfaces_cells.md) |
| Split the skin at the web junctions | `section.junctions.prepare.prepare_shell_midline_junctions` | R6, (R6.13) |
| Cells: chain the skin ring, attach the webs, close each cell | `section.cells.builders.build_cell_wall_loops` | R6, (R6.15) |
| Transform station coordinates to the twisted blade frame | `frames.geometry.naca_to_twisted_pitch_axis_blade_frame` | [R1](../r/R1_frames.md) |
| Cap strips, bonded to the skin; skin split at each cap footprint | `section.midlines.export.build_solid_cap_strips`, `section.junctions.cap_skin_bonds.bond_caps_to_skin`, `section.midlines.skin_split_footprints.split_skin_at_cap_footprints` | R6, (R6.12) |
| Place the cut at $z$ with its pitch-axis and reference-axis offsets | `blade.loft.loft_cut.place` | R8, (R8.1) |
| Attach the spanwise members live at $z$ | `blade.loft.loft_layout`: `_transverse_at`, `_stringers_at`, `_tip_closure_at` | R8 |

Section properties are not computed by the cut: `cut.walls[i]` carries the solid,
and its properties are integrated when asked for, by the backend of
[R7](../r/R7_section_properties.md).

## 3. `cut.shell_graph()`

The shell graph is the section as a shell model needs it: the skin mid ring split
into partitions, the web mid-lines with their feet on the ring, each run with its
thickness.

| Step | Function | Derived in |
|---|---|---|
| The skin mid-surface ring | `blade.shell_graph_build._mid_surface` | R6, (R6.2) |
| Runs (partitions) of the ring and of each web | `blade.shell_graph_build._runs_of`, `_solid_runs` | R6 |
| Web feet inserted into the ring as shared vertices | `blade.shell_graph.ShellGraph.with_web_feet_on_loop` | R6, (R6.13) |
| Rib faces and stringer branches at this $z$ | `blade.shell_graph_build._rib_faces`, `_stringer_branches` | R8 |

## 4. `shell_mesh(geo, h=...)`

Sized by `h` alone, `method="auto"` takes the partition mesher
([choose a shell mesher](../section/guides/choose_a_mesher.md)).

| Step | Function | Derived in |
|---|---|---|
| Span stations: ends, forced stations, then graded fill | `mesh.shell.stations.mesh_stations`, `partition_mesh._grade_span` | [R9](../r/R9_shell_mesh.md), (R9.1)–(R9.3), (R9.10) |
| Cut and shell-graph every station (step 2 and 3 above, once each) | `blade.loft.loft_cut.section_at`, `blade.cut.SectionCut.shell_graph` | |
| Check the topology is the same along the span; flip a station whose ring runs the other way | `partition_mesh._graph_signature`, `_flipped` | R9, Limit 1 |
| The skeleton: tagged lines for web feet, partition boundaries and band edges | `blade.shell_graph.ShellGraph.skeleton` | R9, Section 3.10 |
| Start each ring at the trailing edge; find the web feet | `partition_mesh._start_at_te`, `_station_loop`, `_web_feet` | R9 |
| Hold absent lines between their neighbours; follow boundaries along the span | `partition_mesh._hold_absent`, `_track_boundaries` | R9, (R9.9); [decision 0018](../decisions/0018-terminations-on-persistent-mesh-lines.md) |
| Chordwise node counts from the edge measure | `partition_mesh._breakpoints`, `_edge_measure`, `_ts_between` | R9, (R9.4)–(R9.8) |
| Place nodes on each run at their $t$; number them | `blade.skeleton.run_point_at`, `partition_mesh.new_node` | R8, (R8.12) |
| Tip closure and rib cells, filled with triangles | `blade.loft.loft.BladeGeometry.tip_closure_z`, `partition_mesh._cells`, `mesh.fill.delaunay.triangulate_ring` | R9, (R9.12) |
| Orient every element | `mesh.shell.orient._oriented` | R9, (R9.13) |
| Quality per element and the tables | `mesh.quality.metrics`, `mesh.tables.tables.assemble` | |

## 5. Where the time goes

On the tutorial blade the constructor takes milliseconds, a cut about half a second
(the first cut in a process adds the Numba compile), and the shell mesh is
dominated by cutting every mesh station: one `section_at` and one `shell_graph` per
station. [Blade 16](../../examples/blade/16_bottleneck_splits/README.md) and
`scripts/bench_shell_mesh.py` split the time of a full run.
