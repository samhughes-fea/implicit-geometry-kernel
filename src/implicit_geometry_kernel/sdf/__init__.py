"""Generic 2-D signed distance field (SDF) and constructive solid geometry (CSG)
toolbox.  No blade domain knowledge — reusable for any implicit geometry task.

**Public API**

Primitives:
    sdf_circle, sdf_box, sdf_half_plane, sdf_segment, sdf_capsule,
    sdf_rounded_box, sdf_ellipse, sdf_oriented_box, sdf_polygon

CSG operations:
    union, intersect, subtract, offset, shell, blend,
    smooth_union, smooth_intersect, smooth_subtract,
    union_all, intersect_all

Transforms:
    rotate_field, translate_field, scale_field, mirror_field_x, mirror_field_y,
    rotate_points, flapwise_aligned_web_angle, SDFFrame

Grid:
    SDFGrid

Airfoil:
    AirfoilSDF (adapter; prefer Airfoil.naca4(...).to_sdf())

CSG shapes (each an SDFNode; evaluate directly or with eval_expr_batch):
    Expr, Circle, Box, RoundedBox, OrientedBox, Capsule, HalfPlane, Polygon,
    CallableField, Union, Intersect, Subtract, Offset, Rotate, Shell, Slab,
    eval_expr, eval_expr_batch, compile_expr

Feature field (2.5-D):
    FieldSample, FeatureTable, FeatureSpec, NO_FEATURE, SDFNode,
    TagNode, PriorityUnionNode, ComplementNode, MaxNode, LawOffsetNode,
    SpanIntervalNode, LoftedPolygonSDF, GeometrySolver

Protocol:
    SDFCallable
"""

from __future__ import annotations

from implicit_geometry_kernel._deprecation import deprecated_exports

from implicit_geometry_kernel.sdf.kernels import (
    SDFCallable,
    SDFFrame,
    SDFGrid,
    blend,
    intersect,
    intersect_all,
    mirror_field_x,
    mirror_field_y,
    offset,
    rotate_field,
    rotate_points,
    scale_field,
    sdf_box,
    sdf_capsule,
    sdf_circle,
    sdf_ellipse,
    sdf_half_plane,
    sdf_oriented_box,
    sdf_polygon,
    sdf_polyline_unsigned_numba,
    sdf_rounded_box,
    sdf_segment,
    shell,
    smooth_intersect,
    smooth_subtract,
    smooth_union,
    subtract,
    translate_field,
    union,
    union_all,
)
from implicit_geometry_kernel.sdf.nodes import (
    Box,
    CallableField,
    CallableSDF,
    Capsule,
    Circle,
    ComplementNode,
    EvalCache,
    Expr,
    FeatureKind,
    FeatureSpec,
    FeatureTable,
    FieldOffsetNode,
    FieldSample,
    HalfPlane,
    Intersect,
    LawOffsetNode,
    LoftedPolygonSDF,
    MaxNode,
    NO_FEATURE,
    Offset,
    OrientedBox,
    Polygon,
    PolylineBandSDF,
    PriorityUnionNode,
    Rotate,
    RoundedBox,
    SDFNode,
    Shell,
    Slab,
    SpanIntervalNode,
    Subtract,
    TagNode,
    TrimNode,
    Union,
    eval_expr,
    eval_expr_batch,
    expr_bbox,
    subtract_expr,
    union_expr,
)
from implicit_geometry_kernel.sdf.shapes import (
    AirfoilSDF,
    CurveDistance,
    CurveSampling,
    SmoothCurve,
    chord_stations,
    distance_hessian,
    line_field,
    naca_five_digit_vertices,
    naca_four_digit_thickness,
    naca_four_digit_vertices,
    naca_six_series_vertices,
    resolve_spacing,
)
from implicit_geometry_kernel.sdf.analysis import (
    DistanceRecord,
    GeometrySolver,
    GradientUnavailable,
    LabelTies,
    SolveResult,
    declare_distance,
    declare_gradient,
    distance_record,
    erosions_of_supersets,
    require_zero_set,
    ZeroSetError,
    field_gradient,
    intersect_fields,
    label_rates,
    LabelRates,
    label_ties,
    margin_gradient,
    shape_velocity,
)

__all__ = [
    "SDFCallable",
    # primitives
    "sdf_circle", "sdf_box", "sdf_half_plane", "sdf_segment", "sdf_capsule",
    "sdf_rounded_box", "sdf_ellipse", "sdf_oriented_box", "sdf_polygon",
    # csg
    "union", "intersect", "subtract", "offset", "shell", "blend",
    "smooth_union", "smooth_intersect", "smooth_subtract",
    "union_all", "intersect_all",
    # transforms
    "rotate_field", "translate_field", "scale_field",
    "mirror_field_x", "mirror_field_y",
    "rotate_points", "SDFFrame",
    # grid
    "SDFGrid",
    # airfoil
    "AirfoilSDF",
    # nodes
    "Expr", "Circle", "Box", "RoundedBox", "OrientedBox", "Capsule",
    "HalfPlane", "Polygon", "CallableField",
    "Union", "Intersect", "Subtract", "Offset", "Rotate", "Shell", "Slab",
    "eval_expr", "eval_expr_batch",
    "union_expr", "subtract_expr",
    # feature field
    "FieldSample", "FeatureTable", "FeatureSpec", "FeatureKind", "NO_FEATURE", "SDFNode",
    "TagNode", "PriorityUnionNode",
    "ComplementNode", "MaxNode", "LawOffsetNode", "SpanIntervalNode",
    "LoftedPolygonSDF", "GeometrySolver", "SolveResult",
    "DistanceRecord", "declare_distance", "distance_record", "ZeroSetError", "erosions_of_supersets", "require_zero_set",
    "GradientUnavailable", "declare_gradient", "field_gradient",
    "LabelTies", "label_ties", "margin_gradient", "LabelRates", "label_rates",
    # smooth curves and analytic distance (decision 0017)
    "SmoothCurve", "CurveDistance", "CurveSampling", "distance_hessian", "line_field", "intersect_fields",
    # names the packages above build on (provisional, U5)
    "EvalCache", "FieldOffsetNode", "TrimNode", "CallableSDF", "PolylineBandSDF", "expr_bbox",
    "chord_stations", "resolve_spacing", "naca_four_digit_thickness", "naca_four_digit_vertices",
    "naca_five_digit_vertices", "naca_six_series_vertices", "sdf_polyline_unsigned_numba", "shape_velocity",
]

__deprecated__ = {
    # old public name: (where it lives now, what to use instead); warns until 0.9.18
    "compile_expr": ("implicit_geometry_kernel.sdf.nodes.csg:compile_expr", "Expr with union_expr"),
    "flapwise_aligned_web_angle": ("implicit_geometry_kernel.sdf.kernels.transforms:flapwise_aligned_web_angle", "nothing public (an internal helper)"),
    "intersect_expr": ("implicit_geometry_kernel.sdf.nodes.csg:intersect_expr", "Expr with union_expr"),
}
__getattr__ = deprecated_exports(__name__, __deprecated__, removed_in="0.9.18")
