# plotting

Matplotlib helpers behind extra `[plots]`. Geometry modules must not import this.

**Import:** `implicit_geometry_kernel.plotting`

↑ [package](../README.md) · [docs](../../../docs/u/U7_packages/section.md) ·
[demos](../../../examples/demos/)

`plot_section`, `plot_sdf_field`, cell-loop drawers. Loft and shell figures
take role colours from `panel_colour` (`RETRO_PANELS` in `palette`).

`plotting.blade` draws a blade's figure tree (span cut grids, CSG and mesh panels,
planforms; `figure_section_grid`, `figure_csg_mesh`, `figure_planforms`) and its
five landmark stations (`landmarks`). The kernel's blade examples and the published
blades gallery in the private data repository use it.
