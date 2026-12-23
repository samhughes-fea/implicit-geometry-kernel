"""One node model: every signed-distance field is an ``SDFNode``.

* :mod:`.base`: ``SDFNode``, ``FieldSample``, feature tables and the evaluation cache;
* :mod:`.primitives`, :mod:`.csg`, :mod:`.bbox`: the CSG shapes (frozen, hashable,
  each its own evaluator) and their bounding boxes;
* :mod:`.tagged`: nodes that stamp or propagate feature ids, and wall fields;
* :mod:`.span`: nodes whose behaviour depends on the spanwise coordinate ``z``;
* :mod:`.lofted`: the exact polygon field of a lofted body at each point's ``z``.
"""

from implicit_geometry_kernel.sdf.nodes.base import (
    EvalCache,
    FeatureKind,
    FeatureSpec,
    FeatureTable,
    FieldSample,
    KIND_PRIORITY,
    LeafNode,
    NO_FEATURE,
    SDFNode,
)
from implicit_geometry_kernel.sdf.nodes.primitives import (
    Box,
    CallableField,
    Capsule,
    Circle,
    Expr,
    HalfPlane,
    OrientedBox,
    Polygon,
    RoundedBox,
)
from implicit_geometry_kernel.sdf.nodes.csg import (
    Intersect,
    Offset,
    Rotate,
    Shell,
    Slab,
    Subtract,
    Union,
    compile_expr,
    eval_expr,
    eval_expr_batch,
    intersect_expr,
    subtract_expr,
    union_expr,
)
from implicit_geometry_kernel.sdf.nodes.bbox import (
    BBox,
    expr_bbox,
)
from implicit_geometry_kernel.sdf.nodes.tagged import (
    CallableSDF,
    FieldOffsetNode,
    MidSurfaceNode,
    PolylineBandSDF,
    PriorityUnionNode,
    TagNode,
    TrimNode,
    as_node,
)
from implicit_geometry_kernel.sdf.nodes.span import (
    ComplementNode,
    LawOffsetNode,
    MaxNode,
    SpanFunction,
    SpanIntervalNode,
)
from implicit_geometry_kernel.sdf.nodes.lofted import (
    LoftedPolygonSDF,
    SectionPolygon,
)

__all__ = [
    "BBox",
    "Box",
    "CallableField",
    "CallableSDF",
    "Capsule",
    "Circle",
    "ComplementNode",
    "EvalCache",
    "Expr",
    "FeatureKind",
    "FeatureSpec",
    "FeatureTable",
    "FieldOffsetNode",
    "FieldSample",
    "HalfPlane",
    "Intersect",
    "KIND_PRIORITY",
    "LawOffsetNode",
    "LeafNode",
    "LoftedPolygonSDF",
    "MaxNode",
    "MidSurfaceNode",
    "NO_FEATURE",
    "Offset",
    "OrientedBox",
    "Polygon",
    "PolylineBandSDF",
    "PriorityUnionNode",
    "Rotate",
    "RoundedBox",
    "SDFNode",
    "SectionPolygon",
    "Shell",
    "Slab",
    "SpanFunction",
    "SpanIntervalNode",
    "Subtract",
    "TagNode",
    "TrimNode",
    "Union",
    "as_node",
    "compile_expr",
    "eval_expr",
    "eval_expr_batch",
    "expr_bbox",
    "intersect_expr",
    "subtract_expr",
    "union_expr",
]
