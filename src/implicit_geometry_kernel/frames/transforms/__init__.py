"""Maps between frames: NACA to S, the twist S to B, the span map R to B, the swapped
order, and rotations (SO(3), screws).

Comes in: points and angles. Goes out: points, rotation matrices, ``SpanFrameTransforms``.
Door below: none (the frame names are in :mod:`..ids`).
"""

from implicit_geometry_kernel.frames.transforms.geometry import (
    PITCH_AXIS_DEFAULT,
    S_to_naca,
    blade_to_chord,
    chord_to_blade,
    naca_to_S,
    rotate_B_to_S,
    rotate_S_to_B,
    rotate_S_to_B_swapped_order,
)
from implicit_geometry_kernel.frames.transforms.point_transforms import (
    r_over_R_from_z_over_L,
    rotate_points_2d,
    transform_points_B_to_S,
    transform_points_S_to_B,
    transform_points_S_to_Sprime,
    transform_points_Sprime_to_S,
    transform_points_aerofoil_to_S,
)
from implicit_geometry_kernel.frames.transforms.rotations import (
    Screw,
    interpolate_frames,
    screw_between,
    so3_exp,
    so3_log,
)
from implicit_geometry_kernel.frames.transforms.span import (
    SpanFrameTransforms,
)
from implicit_geometry_kernel.frames.transforms.swapped import (
    SWAPPED_TO_B_PSEUDO,
    SWAPPED_TO_B_VECTOR,
    SWAPPED_TO_B_WRENCH,
    transform_vectors_B_to_swapped,
    transform_vectors_swapped_to_B,
)

__all__ = [
    "PITCH_AXIS_DEFAULT",
    "SWAPPED_TO_B_PSEUDO",
    "SWAPPED_TO_B_VECTOR",
    "SWAPPED_TO_B_WRENCH",
    "S_to_naca",
    "Screw",
    "SpanFrameTransforms",
    "blade_to_chord",
    "chord_to_blade",
    "interpolate_frames",
    "naca_to_S",
    "r_over_R_from_z_over_L",
    "rotate_B_to_S",
    "rotate_S_to_B",
    "rotate_S_to_B_swapped_order",
    "rotate_points_2d",
    "screw_between",
    "so3_exp",
    "so3_log",
    "transform_points_B_to_S",
    "transform_points_S_to_B",
    "transform_points_S_to_Sprime",
    "transform_points_Sprime_to_S",
    "transform_points_aerofoil_to_S",
    "transform_vectors_B_to_swapped",
    "transform_vectors_swapped_to_B",
]
