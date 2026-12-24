"""Area and moment integrals of 2-D regions, by two independent methods.

``integration.boundary`` integrates round the boundary (Green's theorem: shoelace
sums for polygons, exact formulas for splines, offset families and thin walls).
``integration.area`` integrates over the area (an adaptive quadtree on a
signed-distance field, with quadrature). Neither imports the other (decision
0042), so each can check the other; this door offers both.
"""

from implicit_geometry_kernel._deprecation import deprecated_exports
from implicit_geometry_kernel.geos import INTEGRATION_METHODS, BOUNDARY_POLYGON_SUMS, boundary_polygon_centroid, boundary_polygon_sums
from implicit_geometry_kernel.integration.area import (
    AreaMesh2D,
    FieldMesh2D,
    PhiSampler,
    QuadCell,
    QuadTreeMesh,
    QuadtreeSpec,
    SupportBox,
    build_area_mesh_2d,
    build_area_meshes_2d,
    build_shared_quadtree,
    ensure_closed,
    label_boundary_segments,
    label_fill_polygons,
    leaf_bounds,
    section_properties_all_labels,
    section_properties_from_quadtree,
    smooth_contour,
)
from implicit_geometry_kernel.integration.boundary import (
    BoundaryPath,
    BoundaryTagger,
    ClosedSpline,
    OffsetFamily,
    SecondMomentTensor,
    ThinWallIntegrals,
    as_strips,
    exact_second_moments,
    moment_sensitivity,
    polygon_path,
    raw_moments,
    ring_sums_S,
    section_properties_S,
    section_properties_Sprime,
    strip_integrals,
    tensor_sensitivity,
    thin_wall_integrals,
    validate_and_orient_polygon,
)

__all__ = [
    "SupportBox",
    "tensor_sensitivity",
    "raw_moments",
    "polygon_path",
    "moment_sensitivity",
    "leaf_bounds",
    "label_fill_polygons",
    "label_boundary_segments",
    "INTEGRATION_METHODS",
    "AreaMesh2D",
    "BoundaryPath",
    "BoundaryTagger",
    "ClosedSpline",
    "FieldMesh2D",
    "OffsetFamily",
    "BOUNDARY_POLYGON_SUMS",
    "PhiSampler",
    "QuadCell",
    "QuadTreeMesh",
    "QuadtreeSpec",
    "SecondMomentTensor",
    "ThinWallIntegrals",
    "as_strips",
    "build_area_mesh_2d",
    "build_area_meshes_2d",
    "build_shared_quadtree",
    "ensure_closed",
    "exact_second_moments",
    "boundary_polygon_centroid",
    "boundary_polygon_sums",
    "ring_sums_S",
    "section_properties_S",
    "section_properties_Sprime",
    "section_properties_all_labels",
    "section_properties_from_quadtree",
    "smooth_contour",
    "strip_integrals",
    "thin_wall_integrals",
    "validate_and_orient_polygon",
]

__deprecated__ = {
    # old public name: (where it lives now, what to use instead); warns until 0.9.18
    "build_root_quadtree": ("implicit_geometry_kernel.integration.area.tree:build_root_quadtree", "QuadtreeSpec with section_properties_S"),
    "build_square_root_forest": ("implicit_geometry_kernel.integration.area.tree:build_square_root_forest", "QuadtreeSpec with section_properties_S"),
    "contour_from_quadtree_marching_squares": ("implicit_geometry_kernel.integration.area.marching:contour_from_quadtree_marching_squares", "QuadtreeSpec with section_properties_S"),
    "summarize_quadtree": ("implicit_geometry_kernel.integration.area.marching:summarize_quadtree", "QuadtreeSpec with section_properties_S"),
    "ThinWallTensors": ("implicit_geometry_kernel.integration.boundary.green:ThinWallTensors", "integration.ThinWallIntegrals", "0.9.19"),
    "thin_wall_tensors": ("implicit_geometry_kernel.integration.boundary.green:thin_wall_tensors", "integration.thin_wall_integrals(midline, thickness)", "0.9.19"),
    "QuadTreeSpec": ("implicit_geometry_kernel.integration.area.spec:QuadtreeSpec", "integration.QuadtreeSpec"),
}
__getattr__ = deprecated_exports(__name__, __deprecated__, removed_in="0.9.18")
