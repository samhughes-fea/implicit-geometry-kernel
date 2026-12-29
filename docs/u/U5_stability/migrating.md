# Migrating from 0.2.x to 0.9

Code written against 0.2.x stops at the first of these changes. Each row gives
the 0.2.x call and its 0.9 form. Geometry is unchanged by the migration: on a
NACA 0024 two-web blade, web lengths, cap length and cell areas agree with
0.2.0 to 2e-4 relative (`tests/test_compat_0_2.py`).

## Install

| 0.2.x | 0.9 |
|---|---|
| Shapely 2 pulled in by pip | Install GEOS first: `apt install libgeos-dev`, `brew install geos` or `conda install geos`. The kernel loads `libgeos_c` through ctypes; set `GEOS_LIBRARY_PATH` if it is not on the loader path |

## Layout codes

A layout code names the section family, the web anchoring and the rib count.
The short form is rejected with `KeyError`.

| 0.2.x | 0.9 |
|---|---|
| `"2D-F"` | `"2D-F-LC-0R"` |
| `"0A"`, `"3B-CN"`, ... | `"0A-LC-0R"`, `"3B-CN-LC-0R"`, ... |

Anchoring is `LC` (local chord fraction), `LE` (distance from the leading
edge) or `PA` (blade-x from the pitch axis). Web positions given as chord
fractions match 0.2.x with `LC`. `0R` means no ribs; `10R` adds ten interior
ribs. Every blade also has a tip closure, which is not a rib (0.9.2).

## BladeGeometry

| 0.2.x | 0.9 |
|---|---|
| `BladeGeometry(stations, "2D-F", t_skin, t_cap, t_web, ...)` | `BladeGeometry(stations, "2D-F-LC-0R", t_skin, t_cap, t_web, ..., pitch_axis=0.333)` |
| no `pivot_fraction` (fell back to 0.333) | `pitch_axis` is required (`pivot_fraction` before 0.9.7): a chord fraction or a span table. Use the stations' pitch axis where you set one |
| `geo.station_at(z)` | `geo.interpolate(z)`: `(chord, twist, pitch_axis, offset, (x, upper, lower))` |

## Imports

| 0.2.x | 0.9 |
|---|---|
| `implicit_geometry_kernel.section_geometry.layout.system_layout.SYSTEM_TYPE_KEYS` | `implicit_geometry_kernel.SYSTEM_TYPE_KEYS` |
| `implicit_geometry_kernel.blade_geometry` | `implicit_geometry_kernel.blade` |

## Section level

| 0.2.x | 0.9 |
|---|---|
| `SectionGeometry(layout=..., airfoil=..., ...)` | `SectionGeometry(SectionSpec.from_kwargs(...), SectionOptions.from_kwargs(...))` |
| `apply_shapely` | `apply_clip` |
| `cut.mid_surface()` put a cap + skin run on the stack's mid-surface | The run stays on the skin mid-surface. Give the stacked laminate an offset of half the cap thickness, inward (`cut.shell_graph().offset_regions()`) |

Changes made after 0.2 and removed again before 0.9 (`span_kind`, `SpanWeb`,
`ExprSDF`, `WallRegionGraph.cap_mode`) are listed in the changelog.

## 0.9.1 to 0.9.2: the tip closure

Every `BladeGeometry` now closes its skin at the tip with a `TipClosure`. It is
part of the skin, not a rib.

| 0.9.1 | 0.9.2 |
|---|---|
| `-10R` gave 9 ribs plus a `tip_closure` rib at the tip | 10 interior ribs at `z0 + k (z1 - z0) / 11`, plus the tip closure |
| `TransverseMember("tip_closure", z_tip, t)` | `BladeGeometry(..., tip_closure=TipClosure(thickness=t))`. The old member still works at the tip, with a `DeprecationWarning` |
| tip closure thickness 0.012 m (catalogue) or the windIO skin/TE gauge | the skin thickness law at the tip, unless `TipClosure(thickness=...)` sets it |
| `transverse_members_from_windio` returned a `tip_closure` member first | it returns the YAML ribs/bulkheads only |
| tip face in `shell_graph().faces` with `surface="rib"` | `surface="skin"`, `kind="tip_closure"`, `layers=("skin",)` |
| `rib_face_polygons(geo)` included the tip | ribs only; `tip_closure_polygons(geo)` gives the tip closure |

## 0.9.1 to 0.9.2: the shell mesh

| 0.9.1 | 0.9.2 |
|---|---|
| `mesh.gmsh.mesh_shell` / `write_shell_msh` (quads plus triangles, own nodes per strip) | `mesh.shell_mesh(geo, n_span \| h=)`: one conforming sheet, all-quad skin and webs, polygon ribs and tip; `mesh.write_vtk` to write it. The Gmsh calls warn `DeprecationWarning` |
| `mesh.gmsh.triangulate_ring`, `fill_rib_cells`, `mesh_rib_cells` (triangles) | `mesh.polygon_mesh_ring` (cells of 5 or more nodes), or the rib elements of `shell_mesh` |
| `sample_region_polylines` gave `n_chord` nodes per region | the next odd count: `n_chord + 1` when `n_chord` is even (TE regions and the wrap round up likewise) |
| mesh `cap_*` regions bounded by one chord window on both sides | bounded by each side's cap edges in the cut; on a twisted blade the region keys move by up to ~0.1 chord |
| a cap whose skin is concave under it could be missing from `shell_graph().loop` | it is always there (SG-029) |

## 0.9.7 to 0.9.8

Code that ran on 0.9.7 without a `DeprecationWarning` runs on 0.9.8, except for
the `node_frame` default below. These old forms are gone:

| Removed | Use instead |
|---|---|
| `BladeGeometry(..., pivot_fraction=0.3)` (a `TypeError` now) | `BladeGeometry(..., pitch_axis=0.3)` |
| `apply_spar_cap_runout(..., pitch_fraction=0.35)` | `apply_spar_cap_runout(..., pitch_axis=0.35)` |
| `apply_spar_cap_runout` with no `pitch_axis` for a band anchored on the pitch axis (was tested at 0.5c) | pass `pitch_axis`; without it the gate raises `ValueError` (SG-041) |
| `TransverseMember("tip_closure", z_tip, t)` | `BladeGeometry(..., tip_closure=TipClosure(thickness=t))` |
| The 17 topology helpers and 7 strip names imported from the package root (`TopologyDiff`, `ShellRun`, `loft_mapped_strips`, ...) | `from implicit_geometry_kernel.blade import ...` |
| `node_frame(mesh, geo, partition=...)` returned the patch sense | It now returns the element sense (`orient="mesh"`); pass `orient="patch"` for the old frames |
| `shell_mesh(geo)` (5% chord default), `shell_mesh(geo, n_span)`, `h_over_c=`, `n_chord=`, `region_h=`, `refine=` (a `TypeError` now) | `shell_mesh(geo, h=...)`, with `zs=` for your own stations |
| `shell_mesh(..., method="ruled")` (a `ValueError` now), and the `"auto"` fallback to it where the partition mesher refuses (now `PartitionMeshError`) | the partition mesher; region names are the partition names ([decision 0020](../../decisions/0020-one-region-naming-scheme.md)) |
| `mesh.gmsh.mesh_shell`, `mesh.gmsh.write_shell_msh` | `mesh.gmsh.mesh_partitions` |

### Aerofoil sampling: the default changes in 0.9.9

An aerofoil outline sampled without `spacing=` warned with a `DeprecationWarning`
and was uniform in x in 0.9.7 and 0.9.8; since 0.9.9 the default is `spacing="cosine"`, which
clusters points at the leading and trailing edges ([R2, Section
3.7](../../r/R2_aerofoils.md)). Section properties of a section built from a cosine
outline move by up to about 1e-3 relative at 161 points (closer to the true
section), so golden numbers and stored results move with the flip.

| Call | To keep the 0.9.8 points | Cosine (the default now) |
|---|---|---|
| `Airfoil.to_sdf(chord=...)`, `AirfoilSDF.from_airfoil(foil, ...)`, `foil.contour_points(n)` | add `spacing="uniform"` | add `spacing="cosine"` |
| `foil.with_thickness(...)`, `with_te_thickness(...)`, `Airfoil.blend(...)`, `cylinder_to_airfoil(...)`, `interpolate_by_thickness(...)` | add `spacing="uniform"` | add `spacing="cosine"` |

Blade lofts are not affected: their station outlines are already cosine-spaced.

### Deprecated in 0.9.8, gone in 0.9.9

`pitch_axis` is now the only name for the pitch axis
([NAMING](../../d/D2_contributing/naming.md)). Each old name below worked in 0.9.8
with a `DeprecationWarning` and gave the same value; in 0.9.9 it is gone (a
`TypeError` for an argument or mapping key, an `AttributeError` for an
attribute or the old constant).

| Deprecated | Use instead |
|---|---|
| `SectionSpec(..., pivot_fraction=0.3)`, `SectionSpec.from_kwargs(..., pivot_fraction=0.3)`, reading `spec.pivot_fraction` | `pitch_axis=0.3`, `spec.pitch_axis` |
| `SectionSample(..., pivot_fraction=0.3)`, reading `sample.pivot_fraction`, a `section(z)` mapping with a `"pivot_fraction"` key | `pitch_axis=0.3`, `sample.pitch_axis`, the `"pitch_axis"` key |
| `pivot_fraction=` in the `frames` NACA/S/B transforms, `build_shell_midline_strips`, `build_solid_cap_strips` and `rotated_naca_grid_to_section_plot_axes` | `pitch_axis=` (the fourth positional argument of the transforms is unchanged) |
| `frames.PIVOT_FRACTION_DEFAULT` | `frames.PITCH_AXIS_DEFAULT` |
| `MultiCellSection(..., pitch_fraction_of_chord_from_le=0.3)` | `MultiCellSection(..., pitch_axis=0.3)` (same position) |

### Reference-axis frames: the default changes in 0.9.9

`blade.reference_axis_frames(geo, zs)` without `frame=` warned with a
`DeprecationWarning` in 0.9.8 and returned the projected frame (the placed chord
projected normal to the axis). Since 0.9.9 the default is `frame="rmf"`, with no warning: the
rotation-minimising frame turned by the placed twist, with an analytic Darboux
vector ([decision 0024](../../decisions/0024-sections-normal-to-a-curved-axis.md),
[R8](../../r/R8_loft_members.md) (R8.26), (R8.27)). On a straight axis the two are the
same; on a bent one `e1` differs by a fraction of a degree (0.008° at most on the
IEA 15 MW blade, 0.11° on IEA 22 MW). Pass `frame="projected"` to keep the
0.9.8 frames.

### Reference-axis frames take the section twist (0.9.12)

`ReferenceAxis.frames` and `reference_axis_frames(geo, zs)` (`frame="rmf"`) turn the
rotation-minimising frame by the section twist, the chord line's angle in the plane
normal to the axis, and `kappa[:, 2]` is minus its rate along the arc
([decision 0035](../../decisions/0035-one-twist-and-one-exchange-frame.md),
[R8](../../r/R8_loft_members.md) (R8.29)). Before, they used the authored twist about
`z`. On a straight axis nothing changes. On a bent axis `e1` now lies on the chord line
of `section_normal_at`, and the twist rate includes the turning a bent or swept axis
gives the chord. The authored twist is still `ReferenceAxis.placed_twist`; the new
`section_twist` and `section_twist_rate` give the section's.

### Trailing edge: the default changes in 0.9.15

`BladeGeometry(..., trailing_edge="medial")` opts in to [decision
0030](../../decisions/0030-trailing-edge-treatment.md): each cut carries its trailing-edge
measures ([R6](../../r/R6_midsurfaces_cells.md) (R6.18)–(R6.21)), and `shell_graph()`
gets a `trailing_edge_closure` partition on an aft-facing face, or a
`trailing_edge_bond` branch (`ShellRun.node_thickness_m`) from the ring's
trailing-edge vertex to the outer mould line, and `available_depth_m` on the two
trailing-edge skin runs. `trailing_edge_depth=` sets the stack depths the measures
use (default: the skin gauges). The partition mesher meshes such a blade (plan
TE3, [R9](../../r/R9_shell_mesh.md) Section 3.18): the closure as skin elements with a
row of triangles where it ends, the bond as elements of the new surface
`trailing_edge_bond`, each with its own thickness.

From 0.9.15 `"medial"` is the default: `BladeGeometry(...)` without
`trailing_edge=` (or with `None`) is medial and no longer warns. In 0.9.14 it warned
with a `DeprecationWarning` and used `"pinch"`. The pinch folds curved (8-node)
trailing-edge skin elements on blunt and flatback sections, which
`quadratic_shell_mesh` reports with a `FoldedElementsWarning`; the medial trailing
edge does not. The golden numbers did not move: they are section properties and
lofted surfaces, which the trailing edge's shell topology does not change.

What a caller sees change with the default:

- a shell mesh has the surface `trailing_edge_bond` where a section's mid ring
  pinches (quads, each with its own thickness and the two skins' layers), and the
  partition `trailing_edge_closure` on an aft-facing face;
- the bond's aft edge is a free edge of the mesh, like a stringer's;
- the skeleton has a `junction` line at the bond's root (member
  `trailing_edge_bond`), with no foot angle: `blade.joint_angles` and the foot
  bands leave it out;
- `shell_graph().branches` holds the bond beside any stringers.

| Call | To keep the 0.9.14 mesh | The default |
|---|---|---|
| `BladeGeometry(...)`, `BladeGeometry.from_windio(...)`, `BladeGeometry.from_concept(...)` | add `trailing_edge="pinch"` | nothing to add |

### windIO output: 2.0 is the default from 0.9.15

`write_windio(geo)` without `version=` used to warn with a `DeprecationWarning` and
return the old `{"outer_shape_bem": ...}` block (promised to change in 0.9.10, done in
0.9.15). From 0.9.15 the default is `version="2.0"`, a whole windIO 2.0 document (`windIO_version`, `airfoils` with
coordinates, `components.blade.reference_axis` and `outer_shape`) that
`read_windio_outer_shape` and `BladeGeometry.from_windio` read back
([decision 0027](../../decisions/0027-windio-reader-in-the-library.md)), and `version="1"`
raises a `ValueError`. Code that read `doc["outer_shape_bem"]` reads
`doc["components"]["blade"]["outer_shape"]` instead. A blade read from windIO used to be built by
example 08's `load_windio` with its twist mirrored (BG-071); build it with
`BladeGeometry.from_windio` instead.

## 0.9.20 to 0.9.21: a web ends on the spar cap it stands under

Where a web stands inside a spar cap's width, the cap is whole and the web ends on the cap's
inner face (decision [0060](../../decisions/0060-a-web-ends-on-the-cap-it-stands-under.md),
[R5](../../r/R5_section_layout.md), Section 3.4). Before, the web ran through to the skin and cut
the cap in two. There is no setting for the old rule. A box cap between two webs is as it was.

| What you hold | What to do |
|---|---|
| Section properties, polygons or fields of a layout of family C, of `3D`, `4D`, `5D` or `5B`, or of any section with a web inside a cap's window | Compute them again: caps gain and webs lose the web's thickness times the cap's height at each crossing. The section's total area does not change |
| Stiffness, mass or stress from those areas or from `section_solid_mesh` | Compute them again: the cap's laminate now fills the crossing, where the web's did |
| A shell mesh, a wall graph or a thin-walled section | Nothing: their caps ran on past the web already |
| A web as wide as its cap | It raises `InfeasibleSectionGeometry`. Widen the cap, make the web thinner, or use a layout without caps |

## 0.9.18 to 0.9.19: the old names of the thin-wall integrals are gone

| Old | Use instead |
|---|---|
| `geometric_integrals(cut)`, `blade.geometric_integrals(cut)` | `SectionCut.integrals()` or `integration.thin_wall_integrals(cut)` |
| `GeometricIntegrals`, `blade.JetIntegrals`, `integration.ThinWallTensors` | `integration.ThinWallIntegrals` |
| `integration.thin_wall_tensors(...)` | `integration.thin_wall_integrals(midline, thickness)` |

`thin_wall_integrals` keeps each wall's own bending (the `t^3/12` terms) that the old
centre-line sums of `geometric_integrals` left out, so its second moments of a thick skin
are a little larger (R7.24). The module `blade.geometric` is gone too.

## 0.9.17 to 0.9.18: the names deprecated in 0.9.15 are gone

The old names in the two "0.9.14 to 0.9.15" tables below no longer import, and the
`SECTION_GEOMETRY_*` environment variables are ignored. Run a program on 0.9.17 with
`python -W error::DeprecationWarning` to find what it still uses.

The five old names of the thin-wall integrals warned until 0.9.19, which removes them:

| Old | Use instead |
|---|---|
| `geometric_integrals(cut)`, `blade.geometric_integrals(cut)` | `SectionCut.integrals()` or `integration.thin_wall_integrals(cut)` |
| `GeometricIntegrals`, `blade.JetIntegrals`, `integration.ThinWallTensors` | `integration.ThinWallIntegrals` |
| `integration.thin_wall_tensors(...)` | `integration.thin_wall_integrals(midline, thickness)` |

## 0.9.17 to 0.9.18: the shell mesh's element size

Expect about half the elements at the same `h` as in 0.9.17. `h` is now the target
edge (decision 0052): 0.9.17 halved most span bays and gave every strip between two
mesh lines the largest column count any station needed, so its typical edge was near
`h / 2`. Halve `h` to get the old density.

Column counts now follow each strip's width along the span, and where a count changes
the bay holds a pattern of skewed quads. For one count per strip along the whole span,
as before, call `column_shell_mesh(geo, h=h, counts="span")`: no bay has a count
change, and the columns thin where a strip narrows.

## 0.9.17 to 0.9.18: reading spar caps from windIO

| 0.9.17 | 0.9.18 |
|---|---|
| `blade_from_windio(path, cap_id="between_webs")` took any one-sided layer lying between the outermost web feet at some station as a spar cap, over its whole span, and added the thicknesses of all of them | Only for a file that names no layer as a cap: the caps are the unidirectional layers (orthotropic, `E1 >= 2 E2`, from the file's `materials`) of the web box that holds the most unidirectional thickness on both sides, at every station; a layer is no longer taken by its position alone, and a triaxial ply or core over the cap is skin. A file that names its caps is read as before (BG-208) |
| `cap_id="between_webs"` read any file | It raises `ValueError` where the file cannot say: no `materials`, the two sides' caps in different web boxes, or a layer that is the cap at one station and in another box at another. The message lists what was found per side; name the caps with `cap_id=["<suction cap layer>", "<pressure cap layer>"]` |
| the default reading (`cap_id=None`) of a file with webs and no layer named as a cap gave 5 mm placeholder caps silently | It gives the same placeholders and a `UserWarning` (BG-208); pass `cap_id` to read the file's caps. A test suite run with warnings as errors sees it as an error |
| `structure` mappings given to the `windio_arc` cap functions with `cap_id="between_webs"` | They need the file's materials under `structure["materials"]`; `blade_from_windio` adds them |

## 0.9.16 to 0.9.17: the mesh's laminate frame on a bent axis

The laminate frame E of the shell mesh takes `e1` from the blade's reference axis
tangent, projected onto the element (decision 0044). Up to 0.9.16 it projected global
`+z`. On a straight axis the two are the same and nothing changes.

On a prebent or swept blade, `element_axes(mesh, geo).e1`, its `edge_angle`,
`reference_frames(...)` and the fibre-rule angles in `ShellMesh.layer_angles` turn by
the lean of the axis: about `atan` of the axis slope on walls that face across the
bend, and nothing on walls that face along it. A ply at 0 degrees now follows the
axis. Code that wants the old direction passes `axis=(0, 0, 1)`. A consumer that
projects its own `+z` for the material axis (shell-fem's kernel blade builder does)
should read `element_axes(mesh, geo)` instead, so that its 0-degree direction is the
one the kernel's layer angles are measured from.

## 0.9.14 to 0.9.15: helpers leaving the public API, gone in 0.9.18

The shrink of the public API review (plan AF4): names in the internal tier of
`tiers.toml` left `__all__`. Each still imported from 0.9.15 to 0.9.17 with a
`DeprecationWarning` and left the public API in 0.9.18; the module it lives
in is internal and can change in any release. `classify_trailing_edge` is
gone altogether.

| Left the public API | Use instead |
|---|---|
| `implicit_geometry_kernel.FeatureTable` | `sdf.FeatureTable` |
| `implicit_geometry_kernel.FieldSample` | `sdf.FieldSample` |
| `implicit_geometry_kernel.GeometrySolver` | `sdf.GeometrySolver` |
| `implicit_geometry_kernel.LoftedPolygonSDF` | `sdf.LoftedPolygonSDF` |
| `implicit_geometry_kernel.NO_FEATURE` | `sdf.NO_FEATURE` |
| `implicit_geometry_kernel.PriorityUnionNode` | `sdf.PriorityUnionNode` |
| `implicit_geometry_kernel.TagNode` | `sdf.TagNode` |
| `implicit_geometry_kernel.wall_meta_from_cut` | `blade.wall_meta_from_cut` |
| `blade.cap_chord_windows_from_windio_structure` | `BladeGeometry.from_windio` |
| `blade.cap_window_table_from_windio_structure` | `BladeGeometry.from_windio` |
| `blade.nd_arc_to_chord_frac` | `BladeGeometry.from_windio` |
| `blade.place_station_keys` | nothing public (an internal helper) |
| `blade.refine_section_samples` | nothing public (an internal helper) |
| `blade.rib_cell_polygons_from_samples` | nothing public (an internal helper) |
| `blade.sample_region_polylines` | nothing public (an internal helper) |
| `blade.shared_loft_names` | nothing public (an internal helper) |
| `blade.web_position_table_from_windio_structure` | `BladeGeometry.from_windio` |
| `blade.web_positions_fn_from_windio_structure` | `BladeGeometry.from_windio` |
| `blade.web_positions_from_windio_structure` | `BladeGeometry.from_windio` |
| `blade.web_span_windows_from_windio_structure` | `BladeGeometry.from_windio` |
| `integration.build_root_quadtree` | `QuadtreeSpec with section_properties_S` |
| `integration.build_square_root_forest` | `QuadtreeSpec with section_properties_S` |
| `integration.contour_from_quadtree_marching_squares` | `QuadtreeSpec with section_properties_S` |
| `integration.summarize_quadtree` | `QuadtreeSpec with section_properties_S` |
| `mesh.mesh_failures` | `write_mesh_tables` |
| `mesh.off_root_open_edges` | `write_mesh_tables` |
| `mesh.trailing_face_failures` | `write_mesh_tables` |
| `mesh.transition_band_failures` | `write_mesh_tables` |
| `plotting.LOOP_STYLES` | `plot_section_with_cell_wall_loops` |
| `plotting.draw_cell_wall_loops_dashed` | `plot_section_with_cell_wall_loops` |
| `plotting.draw_cell_wall_loops_filled` | `plot_section_with_cell_wall_loops` |
| `plotting.draw_component_midlines` | `plot_section_with_cell_wall_loops` |
| `sdf.compile_expr` | `Expr with union_expr` |
| `sdf.flapwise_aligned_web_angle` | nothing public (an internal helper) |
| `sdf.intersect_expr` | `Expr with union_expr` |
| `extract.classify_trailing_edge` | `blade.trailing_edge_measures(geo, z).structure_shape` (cylindrical, blunt or truncated; its old "blunt" is "truncated") |
| `blade.topology.te_blunt_eps`, `te_is_blunt`, `te_blunt_of_cut`, `te_blunt_flags_for_cuts`, `hold_te_blunt` | `blade.trailing_edge_measures(geo, z).structure_shape` and `.regime` (the pinch still uses the flag inside) |

## 0.9.14 to 0.9.15: renamed public names, old names gone in 0.9.18

The renames of the public API review (plan AF3). Each old name still worked from
0.9.15 to 0.9.17 with a `DeprecationWarning` and is gone in 0.9.18. An old
environment variable is ignored without a warning.

| Old | Use instead |
|---|---|
| `frames.naca_to_zero_twist_pitch_axis_station_frame`, `frames.zero_twist_pitch_axis_station_frame_to_naca` | `frames.naca_to_S`, `frames.S_to_naca` |
| `frames.rotate_zero_twist_pitch_axis_station_frame_to_twisted_pitch_axis_blade_frame` (and `..._swapped_order`), `frames.rotate_twisted_pitch_axis_blade_frame_to_zero_twist_pitch_axis_station_frame` | `frames.rotate_S_to_B` (`rotate_S_to_B_swapped_order`), `frames.rotate_B_to_S` |
| `frames.naca_to_twisted_pitch_axis_blade_frame`, `frames.twisted_pitch_axis_blade_frame_to_naca` | `frames.chord_to_blade`, `frames.blade_to_chord` |
| `frames.ZERO_TWIST_PITCH_AXIS_STATION_FRAME`, `ZERO_TWIST_CENTROID_AXIS_STATION_FRAME`, `TWISTED_PITCH_AXIS_BLADE_FRAME` | `frames.FRAME_ID_BY_LETTER[frames.FRAME_S]`, `[frames.FRAME_SPRIME]`, `[frames.FRAME_B]` |
| `frames.rR_from_zL_scalars` | `frames.r_over_R_from_z_over_L` |
| `integration.QuadTreeSpec` | `integration.QuadtreeSpec` |
| `mesh.probe` | `mesh.probe_mesh` (`blade.probe` is the blade field's probe) |
| `blade.KINDS` | `blade.CURVATURE_KINDS` |
| `blade.FOOT_KINDS` | `blade.FOOT_BAND_KINDS` |
| environment variables `SECTION_GEOMETRY_PROFILE`, `_PROPS_BACKEND`, `_QT_DEPTH`, `_QT_MAX_CELLS`, `_QT_BAND_SCALE`, `_REDISTANCE` | `IGK_PROFILE`, `IGK_PROPS_BACKEND`, `IGK_QT_DEPTH`, `IGK_QT_MAX_CELLS`, `IGK_QT_BAND_SCALE`, `IGK_REDISTANCE` |
| `blade.windio_layer_extents(structure, geo, z_of_s, ...)` | `blade.layer_extents_from_windio(document, geo, arc_convention=..., outer_first=...)` |

## 0.9.12 to 0.9.13: builder section paths, gone in 0.9.14

In 0.9.14 the two names below are gone (an `ImportError` or `AttributeError`, plan
CR17). In 0.9.13 they warned with a `DeprecationWarning`. Both re-resolve the builder
instead of reading the blade field ([decision
0041](../../decisions/0041-a-section-is-a-probe-of-one-blade-field.md)): between
stations the normal cut re-resolves the walls from constant-`z` chord fractions, so it
drifts from the field and the shell mesh; the probe reads the field.

| Removed in 0.9.14 | Use instead |
|---|---|
| `blade.section_normal_at(geo, z)`, `BladeGeometry.section_normal_at(z)` | `blade.probe(field, s, plane="normal")` with `field = blade.BladeField(geo)` and `s` the axis arc length (`reference_axis(geo).arc_length(z)`): a `SectionJet` (runs, cells, placement, rates) |
| `blade.cut_layer_assignment(geo.section_at(z), geo, extents)` | `blade.probe(field, s).layer_assignment(extents)`: the same report, segments in the jet's order |

`section_at(z)` stays: it is the builder cut the field is built through.

## 0.9.9 to 0.9.10: the strip loft, gone in 0.9.12

Nothing broke in 0.9.10. The strip-loft machinery that served the ruled-strip
mesher (removed in 0.9.9) warned with a `DeprecationWarning` in 0.9.10 and 0.9.11,
and is gone in 0.9.12 (#236): each name below is an `ImportError` or an
`AttributeError`, and examples 11 and 12 went with it. The shell mesh replaces it: its elements are the mid-surfaces, rib cells
and tip closure a solver meshes.

| Removed in 0.9.12 | Use instead |
|---|---|
| `geo.write_mid_surfaces(path, n_span=, n_chord=, members=)` | `mesh.write_mid_surfaces(mesh.shell_mesh(geo, h=...), path, members=)`: one OBJ group, STL solid or STEP shell per mesh region; `members` matches a region, its prefix before `:`, a partition or a surface |
| `rib_face_polygons`, `rib_face_triangles`, `tip_closure_polygons`, `rib_cell_triangles_from_samples`, `ear_clip_ring` | the `rib` and `tip_closure` elements of `mesh.shell_mesh(geo, h=...)` (`ShellMesh.surface`, `ShellMesh.name`); `mesh.fill.triangulate_ring` for a ring |
| `loft_mapped_strips`, `align_event_polylines`, `LockedLoftPlan`, `resample_locked`, `shell_loft_zones`, `locked_mid_surface_patches`, `loft_signature`, `loftable_runs` | `mesh.shell_mesh(geo, h=...)`; web feet and partition ends sit on persistent mesh lines ([decision 0018](../../decisions/0018-terminations-on-persistent-mesh-lines.md)) |
| `station_network`, `station_network_from_meta`, `StationNetwork`, `feature_table_from_walls` | `ShellMesh.skeleton` and the partition names; `cut.shell_graph()` at one station |
| `ZonedShellTopology`, `zone_region_graphs` | `mesh.shell_mesh(geo, h=...)` |
| `spanwise_airfoil_label`, `emit_core_polygons`, `resolve_geometry_mode`, `WallRegionGraph.signature_at` | nothing: no caller in the kernel or its consumers (#248) |
| `plotting.frames.plot_section_polyline`, `section_normal_2d` | `ax.plot(*section_plot_axes(pts_B))`; `section.curves.normal_2d_ccw` (#248) |

## 0.9.6 to 0.9.7: deprecations that go in 0.9.8

Nothing breaks in 0.9.7; each old form below warns with a `DeprecationWarning`
and stops working in 0.9.8, except the ruled-strip mesher and the Gmsh strip mesh
(the second and third rows), which stay until 0.9.9 so that a blade with a
partial-span web can move to the partition mesher first (BG-066, fixed in 0.9.8).

| Deprecated | Use instead |
|---|---|
| `BladeGeometry(..., pivot_fraction=0.3)` | `BladeGeometry(..., pitch_axis=0.3)` (accepted since 0.9.0) |
| `shell_mesh(geo)`, `shell_mesh(geo, n_span=...)`, `h_over_c=`, `region_h=`, `refine=`, `method="ruled"` | `shell_mesh(geo, h=...)`; region names are the partition names ([decision 0020](../../decisions/0020-one-region-naming-scheme.md)) |
| `mesh.gmsh.mesh_shell`, `write_shell_msh` | `mesh.gmsh.mesh_partitions` |
| `from implicit_geometry_kernel import loft_mapped_strips` (and `LockedLoftPlan`, `StationNetwork`, `WallRegionGraph`, `resample_locked`, `shell_loft_zones`, `station_network`) | `from implicit_geometry_kernel.blade import ...` |
| `from implicit_geometry_kernel.mesh.shell.fields import assign_sub_partitions` | `from implicit_geometry_kernel.mesh import assign_sub_partitions` (both work) |

## 0.9.5 to 0.9.6

Pin `v0.9.6`. Code that ran on 0.9.5 without a `DeprecationWarning` runs on 0.9.6;
these changes can move its results:

| Change | What to do |
|---|---|
| Flat mesh module paths (`mesh.shell_mesh` as a module, `mesh.vtk`, `mesh.polygon`, `mesh.polygon_voronoi`, `mesh.delaunay`) removed | Import from `mesh`, `mesh.shell`, `mesh.export` or `mesh.fill` (table below) |
| `BladeGeometry(span_interp=...)` defaults to `"auto"` (PCHIP where the stations support it) | Pass `span_interp="linear"` for the 0.9.5 loft and for tabulated inputs |
| `shell_mesh(geo, h=...)` defaults to `method="auto"` (the partition mesher) | Pass `method="ruled"` for the 0.9.5 mesh |
| Shell mesh regions use the partition names only (decision 0020) | Read regions by their partition names (`spar_cap_suction_surface`, `shear_web_0`, ...) |
| `transform_moments_S_to_B` / `_B_to_S` rotate moments like points (CF-004) | Stop negating the twist if you did so to compensate |

## 0.9.2 to 0.9.3: flat mesh modules removed (K5)

Import the conforming shell mesh and writers from the package or subpackages.
0.9.3 removed the old flat module paths; 0.9.5 brought them back with a
`DeprecationWarning` on each name read, and 0.9.6 removed them for good: importing
one raises `ModuleNotFoundError`. (The v0.9.4 tag points at the 0.9.3 commit, so
0.9.5 is the only release with the shims.) `mesh.shell_mesh` read as an attribute of
`implicit_geometry_kernel.mesh` is the shell mesh function and is unchanged.

| Removed module path | Use instead |
|---|---|
| `implicit_geometry_kernel.mesh.shell_mesh` | `from implicit_geometry_kernel.mesh import shell_mesh` or `mesh.shell` |
| `implicit_geometry_kernel.mesh.vtk` | `from implicit_geometry_kernel.mesh import write_vtk` or `mesh.export` |
| `implicit_geometry_kernel.mesh.polygon` / `polygon_voronoi` / `delaunay` | `mesh.fill` (`polygon_mesh_ring`, `triangulate_ring`, …) |
| `mesh.mesh_rib_cells`, `mesh.mesh_shell`, `mesh.write_shell_msh` at the package root | `mesh.gmsh` (comparison only) |
| `ShellMesh` per-element fields as lists | tuples; convert with `list(...)` where a list is needed |
| rib and tip-closure cells: one polygon of 5 or more nodes each | triangles (`len(element) == 3`); a consumer that fanned polygons takes them as they are |

Maintainer reports live under `docs/internal/`. The stub pages at the old paths were removed in 0.9.4.

## 0.9.2 to 0.9.3: top-level barrel trim (K5)

Rare topology helpers left the top-level `__all__`. Import them from
`implicit_geometry_kernel.blade` (or `blade.topology`). A root import still
works in 0.9.x with a `DeprecationWarning`.

| Left the barrel | Import from |
|---|---|
| `TopologyDiff`, `TopologyEvent`, `topology_diff` | `blade` |
| `ShellTopologyTemplate`, `Region` | `blade` / `blade.topology` |
| `PartitionEdge`, `partition_edge_curve`, `ShellRun`, `MidSurface` | `blade` |
| `CellPolygon`, `SectionWall` | `blade` |
| `shared_loft_names`, `signatures_compatible`, `zone_region_graphs` | `blade` |
| `shell_strips_from_graph`, `station_network_from_meta`, `refine_section_samples` | `blade` |

Loft, station, SDF and catalogue names the consumer already imports at the
root stay on `__all__`.

## Checking a consumer

Run the consumer's tests against a kernel checkout:

```bash
python scripts/check_consumer.py PATH/TO/CONSUMER
```
