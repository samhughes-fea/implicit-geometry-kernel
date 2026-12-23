"""Array evaluators: closed-form distance primitives, the Numba polygon kernel, grids,
functional CSG on callables and coordinate transforms."""

from implicit_geometry_kernel.sdf.kernels.primitives import (
    sdf_box,
    sdf_capsule,
    sdf_circle,
    sdf_ellipse,
    sdf_half_plane,
    sdf_oriented_box,
    sdf_polygon,
    sdf_rounded_box,
    sdf_segment,
)
from implicit_geometry_kernel.sdf.kernels.polygon_numba import (
    sdf_polygon_numba,
    sdf_polyline_unsigned_numba,
)
from implicit_geometry_kernel.sdf.kernels.polygon_bvh import (
    build_polygon_accel,
    sdf_polygon_bvh,
)
from implicit_geometry_kernel.sdf.kernels.csg import (
    blend,
    intersect,
    intersect_all,
    offset,
    shell,
    smooth_intersect,
    smooth_subtract,
    smooth_union,
    subtract,
    union,
    union_all,
)
from implicit_geometry_kernel.sdf.kernels.transforms import (
    SDFFrame,
    flapwise_aligned_web_angle,
    mirror_field_x,
    mirror_field_y,
    rotate_field,
    rotate_points,
    scale_field,
    translate_field,
)
from implicit_geometry_kernel.sdf.kernels.grid import (
    SDFGrid,
)
from implicit_geometry_kernel.sdf.kernels.protocol import SDFCallable

__all__ = [
    "SDFCallable",
    "SDFFrame",
    "SDFGrid",
    "blend",
    "build_polygon_accel",
    "flapwise_aligned_web_angle",
    "intersect",
    "intersect_all",
    "mirror_field_x",
    "mirror_field_y",
    "offset",
    "rotate_field",
    "rotate_points",
    "scale_field",
    "sdf_box",
    "sdf_capsule",
    "sdf_circle",
    "sdf_ellipse",
    "sdf_half_plane",
    "sdf_oriented_box",
    "sdf_polygon",
    "sdf_polygon_bvh",
    "sdf_polygon_numba",
    "sdf_polyline_unsigned_numba",
    "sdf_rounded_box",
    "sdf_segment",
    "shell",
    "smooth_intersect",
    "smooth_subtract",
    "smooth_union",
    "subtract",
    "translate_field",
    "union",
    "union_all",
]
