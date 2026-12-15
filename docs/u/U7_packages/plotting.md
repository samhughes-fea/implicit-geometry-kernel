# Plotting

↑ [docs](../../README.md) · [src](../../../src/implicit_geometry_kernel/plotting/README.md) ·
[examples](../../../examples/demos/README.md)

Matplotlib figures of sections, fields and blades, behind the optional extra
`[plots]`. Geometry modules never import this package, so the kernel runs without
Matplotlib; every function here reads kernel products and draws them.

**Import:** `implicit_geometry_kernel.plotting` for the section plots below,
`implicit_geometry_kernel.plotting.blade` for blade figures. Every module and name
is in the [module map](../../d/D11_module_map/plotting.md).

## Sections and fields

| Call | Draws |
|---|---|
| `plot_section(section, ax=...)` | every subcomponent as a filled patch |
| `plot_section_hybrid`, `plot_section_from_mesh`, `plot_section_with_quadtree` | wall solids from the constructive polygons, the quadtree residuals, or both side by side |
| `plot_section_with_cell_wall_loops`, `draw_cell_wall_loops_dashed`, `draw_cell_wall_loops_filled`, `draw_component_midlines` | mid-lines and the cell-wall loops of [R6](../../r/R6_midsurfaces_cells.md) (`LOOP_STYLES`) |
| `plot_shell_midline_strip_topology` | `ShellMidlineStrip` polylines coloured by kind |
| `plot_sdf_field`, `draw_section_sdf_panel` | a signed-distance field, or each label's field, with its zero set |
| `taxonomy_plot_caption` | the caption of a layout token |

Every section plot uses the frame convention of [R1](../../r/R1_frames.md):
`plotting.frames.setup_section_axes` and `section_plot_axes` put the B frame's axes on
the page, `apply_structural_section_axes` finishes a plot in the structural frame,
and `fit_square_section_axes` squares the window. Region colours come from
`panel_colour` (`RETRO_PANELS`, in `plotting.palette`).

## Blades

`plotting.blade` draws a blade's figure tree, the one the blade examples and the
published-blade gallery commit: span-cut grids (`figure_section_grid`), CSG, occupancy,
quadtree and mesh panels (`figure_csg_mesh`), the planforms (`figure_planforms`),
and the five landmark stations (`landmarks`). `save_fig` writes each figure under
`<root>/<stem>/<category>/`.

## Writing figures

`plotting.figure_io` holds the shared output rules: `save_figure` and `write_png`
(which leaves a PNG alone when only font jitter changed, so a rerun does not churn
committed figures), `apply_doc_style` and `apply_presentation_style`, and
`add_output_and_presentation_args` for an example's command line.

## See also

- [Examples](../../../examples/README.md): every figure in the manual is drawn by one
- [section](section.md), [blade](blade.md): what the plots read
