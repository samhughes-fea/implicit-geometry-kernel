"""Adaptive quadtree: cells and meshes (tree), array-based refinement (soa),
zero contours (marching), exact cell moments (moments) and section property quadrature
(quadrature).
"""

from implicit_geometry_kernel.integration.quadtree.tree import (
    QuadCell,
    QuadTreeMesh,
    SupportBox,
    build_root_quadtree,
    build_square_root_forest,
    leaf_bounds,
)
from implicit_geometry_kernel.integration.quadtree.soa import (
    BatchEval,
)
from implicit_geometry_kernel.integration.quadtree.soa_build import (
    build_shared_quadtree,
)
from implicit_geometry_kernel.integration.quadtree.marching import (
    contour_from_quadtree_marching_squares,
    summarize_quadtree,
)

__all__ = [
    "QuadCell",
    "QuadTreeMesh",
    "SupportBox",
    "build_root_quadtree",
    "build_square_root_forest",
    "leaf_bounds",
    "BatchEval",
    "build_shared_quadtree",
    "contour_from_quadtree_marching_squares",
    "summarize_quadtree",
]
