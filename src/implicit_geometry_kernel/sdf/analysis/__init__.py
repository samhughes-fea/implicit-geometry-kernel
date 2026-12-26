"""What is asked of a field once it is built: its distance class, its gradient, a point
where fields meet, and how its zero set moves with a parameter.

* :mod:`.distance`: whether a node's value is a true distance, and on which side;
* :mod:`.gradient`: the analytic gradient of a node where one is declared;
* :mod:`.labels`: where labels are contested (``margin_gradient``, ``label_ties``);
* :mod:`.label_rates`: how labelled regions change with a parameter (``label_rates``);
* :mod:`.solve`: Newton solves on fields (``GeometrySolver``, ``intersect_fields``);
* :mod:`.sensitivity`: the shape velocity of a zero set.

Comes in: nodes from :mod:`..nodes`. Goes out: records and arrays. Door below: ``nodes``.
"""

from implicit_geometry_kernel.sdf.analysis.distance import (
    DistanceRecord,
    SIDES,
    ZERO_SETS,
    ZeroSetError,
    declare_distance,
    distance_record,
    erosions_of_supersets,
    require_zero_set,
)
from implicit_geometry_kernel.sdf.analysis.gradient import (
    GradientUnavailable,
    declare_gradient,
    field_gradient,
)
from implicit_geometry_kernel.sdf.analysis.label_rates import LabelRates, label_rates
from implicit_geometry_kernel.sdf.analysis.labels import (
    LabelTies,
    label_ties,
    margin_gradient,
)
from implicit_geometry_kernel.sdf.analysis.solve import (
    GeometrySolver,
    SolveResult,
    intersect_fields,
)
from implicit_geometry_kernel.sdf.analysis.sensitivity import (
    shape_velocity,
)

__all__ = [
    "DistanceRecord",
    "GeometrySolver",
    "GradientUnavailable",
    "LabelTies",
    "SIDES",
    "ZERO_SETS",
    "ZeroSetError",
    "SolveResult",
    "declare_distance",
    "declare_gradient",
    "distance_record",
    "erosions_of_supersets",
    "field_gradient",
    "intersect_fields",
    "LabelRates",
    "label_rates",
    "label_ties",
    "margin_gradient",
    "require_zero_set",
    "shape_velocity",
]
