"""Authored wall-region graph and mapped loft: named regions keep their identity along the span."""

from implicit_geometry_kernel._deprecation import deprecated_exports
from implicit_geometry_kernel.blade.topology.fields import CutWallMetaSDF, StackThickness, span_thickness
from implicit_geometry_kernel.blade.topology.graph import (
    Anchor,
    Region,
    WallRegionGraph,
    WebMember,
)
from implicit_geometry_kernel.blade.topology.signatures import (
    role_atom,
    signatures_compatible,
)
from implicit_geometry_kernel.blade.topology.template import (
    LoopBranch,
    ShellTopologyTemplate,
    WebBranch,
)
from implicit_geometry_kernel.blade.topology.map import (
    place_station_keys,
    sample_region_polylines,
    station_key_points,
)
from implicit_geometry_kernel.blade.topology.sizing import (
    resample_open_h,
    size_field_h,
    station_live_thickness,
)
from implicit_geometry_kernel.blade.topology.map_walk import (
    te_opening,
    te_ridge_point,
)
from implicit_geometry_kernel.blade.topology.ribs import (
    rib_cell_polygons_from_samples,
    section_cut_near,
    templates_along,
)

from implicit_geometry_kernel.blade.topology.network import (
    WallBranch,
    wall_meta_from_cut,
)
from implicit_geometry_kernel.blade.topology.crossings import ShellEvent, anchor_stations, shell_events

__all__ = [
    "Anchor",
    "CutWallMetaSDF",
    "StackThickness",
    "WallBranch",
    "LoopBranch",
    "Region",
    "ShellEvent",
    "ShellTopologyTemplate",
    "WallRegionGraph",
    "WebBranch",
    "WebMember",
    "anchor_stations",
    "rib_cell_polygons_from_samples",
    "place_station_keys",
    "station_key_points",
    "resample_open_h",
    "role_atom",
    "sample_region_polylines",
    "size_field_h",
    "span_thickness",
    "station_live_thickness",
    "section_cut_near",
    "shell_events",
    "signatures_compatible",
    "wall_meta_from_cut",
    "te_opening",
    "te_ridge_point",
    "templates_along",
]

# The pinch trailing edge's blunt flag (decision 0030, plan TE5): the measures and
# TrailingEdgeMeasures.structure_shape replace it; the opt-in pinch still uses it internally.
__deprecated__ = {
    name: (f"implicit_geometry_kernel.blade.topology.map_walk:{name}",
           "blade.trailing_edge_measures(geo, z).structure_shape and .regime")
    for name in ("hold_te_blunt", "te_blunt_eps", "te_blunt_flags_for_cuts", "te_blunt_of_cut", "te_is_blunt")
}
__getattr__ = deprecated_exports(__name__, __deprecated__, removed_in="0.9.18")
