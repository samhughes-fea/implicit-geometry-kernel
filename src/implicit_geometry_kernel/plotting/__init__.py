"""Matplotlib helpers behind extra ``[plots]``. Geometry modules must not import this."""

from implicit_geometry_kernel._deprecation import deprecated_exports
from .palette import RETRO_PANELS, panel_colour
from implicit_geometry_kernel.plotting.plot import (
    apply_structural_section_axes,
    draw_section_sdf_panel,
    fit_square_section_axes,
    plot_sdf_field,
    plot_section,
    plot_section_from_mesh,
    plot_section_hybrid,
    plot_section_with_quadtree,
    plot_shell_midline_strip_topology,
    taxonomy_plot_caption,
)
from .plot_cell_wall_loops import plot_section_with_cell_wall_loops

__all__ = [
    "plot_sdf_field",
    "apply_structural_section_axes",
    "fit_square_section_axes",
    "plot_section",
    "plot_section_from_mesh",
    "plot_section_hybrid",
    "plot_section_with_quadtree",
    "plot_shell_midline_strip_topology",
    "draw_section_sdf_panel",
    "taxonomy_plot_caption",
    "plot_section_with_cell_wall_loops",
    "RETRO_PANELS",
    "panel_colour",
]

__deprecated__ = {
    # old public name: (where it lives now, what to use instead); warns until 0.9.18
    "LOOP_STYLES": ("implicit_geometry_kernel.plotting.plot_cell_wall_loops:LOOP_STYLES", "plot_section_with_cell_wall_loops"),
    "draw_cell_wall_loops_dashed": ("implicit_geometry_kernel.plotting.plot_cell_wall_loops:draw_cell_wall_loops_dashed", "plot_section_with_cell_wall_loops"),
    "draw_cell_wall_loops_filled": ("implicit_geometry_kernel.plotting.plot_cell_wall_loops:draw_cell_wall_loops_filled", "plot_section_with_cell_wall_loops"),
    "draw_component_midlines": ("implicit_geometry_kernel.plotting.plot_cell_wall_loops:draw_component_midlines", "plot_section_with_cell_wall_loops"),
}
__getattr__ = deprecated_exports(__name__, __deprecated__, removed_in="0.9.18")
