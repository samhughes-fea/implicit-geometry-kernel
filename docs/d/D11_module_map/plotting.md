<!-- Written by scripts/module_map.py from the source tree. Do not edit by hand:
     change the docstrings, then run `python scripts/module_map.py`. -->

# D11 · `implicit_geometry_kernel.plotting`

Matplotlib helpers behind extra `[plots]`.

13 modules, 3,319 lines, 51 public names. ↑ [Module map](../D11_module_map.md)

## `implicit_geometry_kernel.plotting`

Matplotlib helpers behind extra `[plots]`. Package, 36 lines, [source](../../../src/implicit_geometry_kernel/plotting/__init__.py).

## `implicit_geometry_kernel.plotting.blade`

Published-blade figures: span cut grids, CSG and mesh panels, planforms. Module, 1,192 lines, [source](../../../src/implicit_geometry_kernel/plotting/blade.py).

| Name | Kind | Summary |
|---|---|---|
| `draw_cap_solids` | function | Draw a cut's spar-cap walls as bands of their thickness, with their mid-lines. |
| `draw_shell` | function | Draw a cut's shell graph: the skin mid loop, offset regions as caps, and webs. |
| `note` | function | Write a grey note under a figure: the model and what the figure checks against. |
| `is_rib_role` | function | Return True for a rib or tip-plate region role. |
| `is_suction_role` | function | Return True for a suction-side loop region; False for ribs, tip plates, webs and pressure side. |
| `live_web_fracs` | function | Chord fraction of each live web at a cut, in the twisted chord frame. |
| `span_section_zs` | function | Equally spaced span positions from root to tip, both included. |
| `figure_section_grid` | function | Draw a blade's span cuts: a 4 by 4 grid, one page per cut, and the CSG and mesh panels. |
| `constructive_polygons_blade_xy` | function | Return the constructive polygons of a cut's host section, mapped into the blade frame. |
| `figure_csg_mesh` | function | Draw the CSG, occupancy, property-quadtree, bay and mesh-node panels for each cut. |
| `landmarks` | function | Return the blade's five landmark stations. |
| `save_fig` | function | Write a figure to `<root>/<stem>/<category>/<name>.png` and close it. |
| `sample_planform` | function | Sample a blade's planform: edges, pitch axis, thin-wall centroid, web loci and ribs. |
| `figure_planforms` | function | Draw both planform figures, `planform/axes.png` and `planform/structure.png`. |
| `figure_planform_axes` | function | Draw `planform/axes.png`: leading and trailing edges, pitch axis and centroid. |
| `figure_planform_structure` | function | Draw `planform/structure.png`: edges with the web loci and ribs. |

## `implicit_geometry_kernel.plotting.figure_io`

Shared figure I/O for section_geometry visualisation demos. Module, 228 lines, [source](../../../src/implicit_geometry_kernel/plotting/figure_io.py).

| Name | Kind | Summary |
|---|---|---|
| `demo_output_dir` | function | Return `<root>/figures/<demo_stem>/` (created on save, not here). |
| `apply_doc_style` | function | Quiet chrome and deck ink for README / docs figures (not slide scale). |
| `apply_presentation_style` | function | Apply slide chrome when `presentation` is true, otherwise doc style. |
| `png_changed` | function | Whether `new_png` differs from the PNG at `old_path` by more than font jitter. |
| `write_png` | function | Save `fig` as PNG at `path` only when it changed (`png_changed`). |
| `save_figure` | function | Save `fig` with white face and tight bbox; create parent dirs. |
| `add_output_and_presentation_args` | function | Add `--out-dir` and `--presentation`; the default is `<root>/figures/<default_stem>/`. |
| `resolve_save_dpi` | function | Pick DPI from explicit override, presentation flag, or default. |

## `implicit_geometry_kernel.plotting.frames`

Section-plane plot contract (B/S/S′ axes, labels, +x3 normal). Module, 90 lines, [source](../../../src/implicit_geometry_kernel/plotting/frames.py).

| Name | Kind | Summary |
|---|---|---|
| `section_plot_axes` | function | Canonical B section points → `(horizontal, vertical)` plot arrays. |
| `setup_section_axes` | function | Apply the canonical section-plot axis convention to `ax`. |
| `fit_square_section_axes` | function | Expand current data limits to a square window (for aerofoil section views). |

## `implicit_geometry_kernel.plotting.palette`

Shared colour tokens and field-drawing helpers for section_geometry figures. Module, 329 lines, [source](../../../src/implicit_geometry_kernel/plotting/palette.py).

| Name | Kind | Summary |
|---|---|---|
| `panel_colour` | function | Stable retro colour for a region, web, or rib-cell name. |
| `region_color` | function | Resolve a region label to its palette colour. |
| `distance_field_scales` | function | Return `(inner_scale, outer_scale)` for a signed-distance colour ramp. |
| `distance_field_norm` | function | Colour norm centred on the zero level set and clipped to the feature scale. |
| `draw_distance_field` | function | Paint `phi` as a distance field with iso-distance banding. |
| `tighten_to_section` | function | Set equal aspect and crop to the drawn geometry. |
| `strip_axes_chrome` | function | Remove ticks, tick labels and (by default) spines. |

## `implicit_geometry_kernel.plotting.plot`

visualisation.plot ================== Matplotlib-based visualisation helpers for section geometry. Module, 37 lines, [source](../../../src/implicit_geometry_kernel/plotting/plot.py).

## `implicit_geometry_kernel.plotting.plot_cell_wall_loops`

Cell-wall loop overlays for section geometry plots. Module, 160 lines, [source](../../../src/implicit_geometry_kernel/plotting/plot_cell_wall_loops.py).

| Name | Kind | Summary |
|---|---|---|
| `draw_component_midlines` | function | Faint skin/web midlines over a section plot. |
| `draw_cell_wall_loops_dashed` | function | Draw each cell wall loop as a thin dashed centreline. |
| `draw_cell_wall_loops_filled` | function | Filled cell loops over midlines (standalone midline view). |
| `plot_section_with_cell_wall_loops` | function | `plot_section` plus midlines and dashed cell-wall loops. |

## `implicit_geometry_kernel.plotting.plot_sdf`

SDF field visualisation helpers. Module, 143 lines, [source](../../../src/implicit_geometry_kernel/plotting/plot_sdf.py).

| Name | Kind | Summary |
|---|---|---|
| `plot_sdf_field` | function | Plot a raw SDF field as a filled contour / imshow. |

## `implicit_geometry_kernel.plotting.plot_section`

Fill plot of section SDFs on a sampling grid. Module, 383 lines, [source](../../../src/implicit_geometry_kernel/plotting/plot_section.py).

| Name | Kind | Summary |
|---|---|---|
| `plot_section` | function | Plot all subcomponents as filled colour patches on one axis. |
| `plot_section_with_quadtree` | function | Two-panel figure: built geometry (left) and union-refined quadtree mesh (right). |

## `implicit_geometry_kernel.plotting.plot_section_axes`

Shared axes, colour, and NACA-to-B helpers for section plots. Module, 239 lines, [source](../../../src/implicit_geometry_kernel/plotting/plot_section_axes.py).

| Name | Kind | Summary |
|---|---|---|
| `fit_square_section_axes` | function | Expand current data limits to a square window (for twisted B-frame views). |
| `apply_structural_section_axes` | function | Finish a section plot in the canonical structural frame. |
| `rotated_naca_grid_to_section_plot_axes` | function | Map SDF-grid `(x_chord, y_thickness)` → plot `(Y_B, X_B)`. |
| `section_query_from_blade` | function | Map canonical B `(X_B, Y_B)` → MultiCellSection SDF query coords. |
| `blade_plot_sampling_grid` | function | Build a rectilinear B-frame sample mesh for SDF contour / pcolor plots. |

## `implicit_geometry_kernel.plotting.plot_section_hybrid`

Mesh, hybrid polygon, and quadtree-panel section plotters. Module, 278 lines, [source](../../../src/implicit_geometry_kernel/plotting/plot_section_hybrid.py).

| Name | Kind | Summary |
|---|---|---|
| `plot_section_from_mesh` | function | Plot section components from a shared quadtree mesh. |
| `plot_section_hybrid` | function | Wall solids from constructive polygons; residuals from the quadtree mesh. |

## `implicit_geometry_kernel.plotting.plot_subcomponents`

SDF subcomponent panel + taxonomy caption helpers (geometry-owned). Module, 138 lines, [source](../../../src/implicit_geometry_kernel/plotting/plot_subcomponents.py).

| Name | Kind | Summary |
|---|---|---|
| `taxonomy_plot_caption` | function | Human-readable X/Y/Z caption for a registry layout (`layout_key` for display). |
| `draw_section_sdf_panel` | function | Fill/contour each section label's SDF in **canonical B**, for midline overlay. |

## `implicit_geometry_kernel.plotting.plot_topology`

Plot helpers for shell midline strip topology overlays. Module, 66 lines, [source](../../../src/implicit_geometry_kernel/plotting/plot_topology.py).

| Name | Kind | Summary |
|---|---|---|
| `plot_shell_midline_strip_topology` | function | Overlay `ShellMidlineStrip` polylines coloured by strip kind. |
