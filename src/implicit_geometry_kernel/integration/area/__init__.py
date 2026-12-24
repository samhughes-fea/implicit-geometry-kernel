"""Section integrals taken over the area (adaptive quadtree on a signed-distance field): one of the two methods.

In: a field sampler and a :class:`QuadtreeSpec`. Out: a quadtree mesh of the
region, its zero contours, and areas and moments by quadrature over the cells.
Nothing here imports ``integration.boundary``: the two methods of decision 0042
are independent, so one can check the other.
"""

from __future__ import annotations

from implicit_geometry_kernel.integration.area.spec import (
    QuadtreeSpec,
)
from implicit_geometry_kernel.integration.area.contour import (
    ensure_closed,
    smooth_contour,
)
from implicit_geometry_kernel.integration.area.tree import (
    QuadCell,
    QuadTreeMesh,
    SupportBox,
    build_root_quadtree,
    build_square_root_forest,
    leaf_bounds,
)
from implicit_geometry_kernel.integration.area.types import (
    AreaMesh2D,
    FieldMesh2D,
    PhiSampler,
)
from implicit_geometry_kernel.integration.area.soa import (
    BatchEval,
)
from implicit_geometry_kernel.integration.area.soa_build import (
    build_shared_quadtree,
)
from implicit_geometry_kernel.integration.area.marching import (
    contour_from_quadtree_marching_squares,
    summarize_quadtree,
)
from implicit_geometry_kernel.integration.area.quadrature import (
    label_boundary_segments,
    label_fill_polygons,
    section_properties_all_labels,
    section_properties_from_quadtree,
)
from implicit_geometry_kernel.integration.area.build import (
    build_area_mesh_2d,
    build_area_meshes_2d,
)

__all__ = [
    "AreaMesh2D",
    "BatchEval",
    "FieldMesh2D",
    "PhiSampler",
    "QuadCell",
    "QuadTreeMesh",
    "QuadtreeSpec",
    "SupportBox",
    "build_area_mesh_2d",
    "build_area_meshes_2d",
    "build_root_quadtree",
    "build_shared_quadtree",
    "build_square_root_forest",
    "contour_from_quadtree_marching_squares",
    "ensure_closed",
    "label_boundary_segments",
    "label_fill_polygons",
    "leaf_bounds",
    "section_properties_all_labels",
    "section_properties_from_quadtree",
    "smooth_contour",
    "summarize_quadtree",
]
