"""Pure S <-> B tensor and vector maps: second moments (inertia), moments, forces and
thickness, and the typed vectors and tensors that carry their frame, kind and Voigt order.

Comes in: components and angles, frame tags from :mod:`..ids`. Goes out: components in the
other frame, ``TypedVectors`` and ``TypedTensors``. Door below: ``ids``.
"""

from implicit_geometry_kernel.frames.tensors.inertia import (
    structural_product_moment,
    transform_second_moments_B_to_S,
    transform_second_moments_S_to_B,
)
from implicit_geometry_kernel.frames.tensors.moments import (
    transform_moments_B_to_S,
    transform_moments_S_to_B,
)
from implicit_geometry_kernel.frames.tensors.thickness import (
    transform_thickness_B_to_Sprime,
    transform_thickness_Sprime_to_B,
)
from implicit_geometry_kernel.frames.tensors.forces import (
    transform_forces_B_to_S,
    transform_forces_S_to_B,
)
from implicit_geometry_kernel.frames.tensors.typed import (
    FIELD_KINDS,
    FOREIGN_FRAMES,
    FrameAtlas,
    MAPPED_FRAMES,
    TypedTensors,
    TypedVectors,
    UNIT_LABELS,
    VECTOR_KINDS,
    VOIGT_2D,
    VOIGT_3D,
    VoigtVectors,
    check_field_frames,
    field_unit,
    parse_unit,
    typed_field,
)

__all__ = [
    "FIELD_KINDS",
    "FOREIGN_FRAMES",
    "FrameAtlas",
    "MAPPED_FRAMES",
    "TypedTensors",
    "TypedVectors",
    "UNIT_LABELS",
    "VECTOR_KINDS",
    "VOIGT_2D",
    "VOIGT_3D",
    "VoigtVectors",
    "check_field_frames",
    "field_unit",
    "parse_unit",
    "typed_field",
    "structural_product_moment",
    "transform_second_moments_B_to_S",
    "transform_second_moments_S_to_B",
    "transform_moments_B_to_S",
    "transform_moments_S_to_B",
    "transform_thickness_B_to_Sprime",
    "transform_thickness_Sprime_to_B",
    "transform_forces_B_to_S",
    "transform_forces_S_to_B",
]
