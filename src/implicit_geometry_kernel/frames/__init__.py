"""
Geometric coordinate frames R / B / S / S′ and the shell basis C, with point and
tensor transforms. The laminate frames E / M keep their tags here; their transforms
live in laminate-constitutive-model.

Ownership home: this package (R/B/S/S′); frame ids and tags cover the shell basis C.
Short tags: ``frame_tags`` (``FrameTag`` / ``FRAME_*`` / ``require_frame_tag``).
Typed vectors and tensors that carry their frame, kind and Voigt order: ``typed``.
Demos: ``examples/demos/frames/``.

Prefer this barrel for public imports. Deep home imports are allowed for
maintainers; do not reimplement twist / NACA pivot / flap↔My/Mz outside these
homes.
"""

from implicit_geometry_kernel.frames.ids import (
    FRAME_B,
    FRAME_C,
    FRAME_D,
    FRAME_E,
    FRAME_ID_BY_LETTER,
    FRAME_M,
    FRAME_R,
    FRAME_S,
    FRAME_SPRIME,
    FRAME_TAGS,
    FRAME_XYZ,
    FrameTag,
    LETTER_BY_FRAME_ID,
    require_frame_tag,
)
from implicit_geometry_kernel.frames.transforms import (
    PITCH_AXIS_DEFAULT,
    SWAPPED_TO_B_PSEUDO,
    SWAPPED_TO_B_VECTOR,
    SWAPPED_TO_B_WRENCH,
    S_to_naca,
    Screw,
    blade_to_chord,
    chord_to_blade,
    interpolate_frames,
    naca_to_S,
    r_over_R_from_z_over_L,
    rotate_B_to_S,
    rotate_S_to_B,
    rotate_S_to_B_swapped_order,
    rotate_points_2d,
    screw_between,
    so3_exp,
    so3_log,
    transform_points_B_to_S,
    transform_points_S_to_B,
    transform_points_S_to_Sprime,
    transform_points_Sprime_to_S,
    transform_points_aerofoil_to_S,
    transform_vectors_B_to_swapped,
    transform_vectors_swapped_to_B,
)
from implicit_geometry_kernel.frames.tensors import (
    FOREIGN_FRAMES,
    FrameAtlas,
    MAPPED_FRAMES,
    TypedTensors,
    TypedVectors,
    VOIGT_2D,
    VOIGT_3D,
    VoigtVectors,
    field_unit,
    parse_unit,
    structural_product_moment,
    typed_field,
)
from implicit_geometry_kernel.frames.facade import CoordinateFrameTransforms

__all__ = [
    "FRAME_B",
    "FRAME_C",
    "FRAME_D",
    "FRAME_XYZ",
    "FOREIGN_FRAMES",
    "FrameAtlas",
    "MAPPED_FRAMES",
    "TypedTensors",
    "TypedVectors",
    "VOIGT_2D",
    "VOIGT_3D",
    "VoigtVectors",
    "field_unit", "parse_unit", "typed_field",
    "FRAME_E",
    "FRAME_ID_BY_LETTER",
    "FRAME_M",
    "FRAME_R",
    "FRAME_S",
    "FRAME_SPRIME",
    "FRAME_TAGS",
    "FrameTag",
    "LETTER_BY_FRAME_ID",
    "PITCH_AXIS_DEFAULT",
    "SWAPPED_TO_B_PSEUDO",
    "SWAPPED_TO_B_VECTOR",
    "SWAPPED_TO_B_WRENCH",
    "CoordinateFrameTransforms",
    "S_to_naca",
    "blade_to_chord",
    "chord_to_blade",
    "naca_to_S",
    "require_frame_tag",
    "rotate_B_to_S",
    "rotate_S_to_B",
    "rotate_S_to_B_swapped_order",
    "structural_product_moment",
    "rotate_points_2d",
    "transform_points_S_to_B",
    "transform_points_B_to_S",
    "transform_points_S_to_Sprime",
    "transform_points_Sprime_to_S",
    "transform_points_aerofoil_to_S",
    "r_over_R_from_z_over_L",
    "transform_vectors_B_to_swapped",
    "transform_vectors_swapped_to_B",
    "Screw",
    "interpolate_frames",
    "screw_between",
    "so3_exp",
    "so3_log",
]
