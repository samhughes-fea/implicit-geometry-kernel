"""Area and moment integrals of 2-D regions.

Adaptive quadtree meshes over signed-distance fields with quadrature, and shoelace
(Green's theorem) formulas for polygons.
"""

from implicit_geometry_kernel._deprecation import deprecated_exports
from implicit_geometry_kernel.integration.build import build_area_mesh_2d, build_area_meshes_2d
from implicit_geometry_kernel.integration.contour import ensure_closed, smooth_contour
from implicit_geometry_kernel.integration.green import (
    ClosedSpline,
    SecondMomentTensor,
    exact_second_moments,
)
from implicit_geometry_kernel.integration.offset_boundary import (
    BoundaryPath,
    BoundaryTagger,
    OffsetFamily,
)
from implicit_geometry_kernel.integration.quadtree.soa_build import build_shared_quadtree
from implicit_geometry_kernel.integration.quadtree.quadrature import (
    section_properties_all_labels,
    section_properties_from_quadtree,
)
from implicit_geometry_kernel.integration.shoelace import ring_sums_S, section_properties_S, section_properties_Sprime, validate_and_orient_polygon
from implicit_geometry_kernel.integration.quadtree.tree import QuadCell, QuadTreeMesh
from implicit_geometry_kernel.geos import INTEGRATION_METHODS, BOUNDARY_POLYGON_SUMS, boundary_polygon_centroid, boundary_polygon_sums
from implicit_geometry_kernel.integration.spec import QuadtreeSpec
from implicit_geometry_kernel.integration.thin_wall import ThinWallIntegrals, as_strips, strip_integrals, thin_wall_integrals
from implicit_geometry_kernel.integration.types import AreaMesh2D, FieldMesh2D, PhiSampler

__all__ = [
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
    # old public name: (where it lives now, what to use instead); warns until 0.9.17
    "build_root_quadtree": ("implicit_geometry_kernel.integration.quadtree.tree:build_root_quadtree", "QuadtreeSpec with section_properties_S"),
    "build_square_root_forest": ("implicit_geometry_kernel.integration.quadtree.tree:build_square_root_forest", "QuadtreeSpec with section_properties_S"),
    "contour_from_quadtree_marching_squares": ("implicit_geometry_kernel.integration.quadtree.marching:contour_from_quadtree_marching_squares", "QuadtreeSpec with section_properties_S"),
    "summarize_quadtree": ("implicit_geometry_kernel.integration.quadtree.marching:summarize_quadtree", "QuadtreeSpec with section_properties_S"),
    "ThinWallTensors": ("implicit_geometry_kernel.integration.green:ThinWallTensors", "integration.ThinWallIntegrals", "0.9.18"),
    "thin_wall_tensors": ("implicit_geometry_kernel.integration.green:thin_wall_tensors", "integration.thin_wall_integrals(midline, thickness)", "0.9.18"),
    "QuadTreeSpec": ("implicit_geometry_kernel.integration.spec:QuadtreeSpec", "integration.QuadtreeSpec"),
}
__getattr__ = deprecated_exports(__name__, __deprecated__, removed_in="0.9.17")
