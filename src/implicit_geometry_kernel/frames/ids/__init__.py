"""Frame names: the integer ids and the short tags of the frames R, B, S, S', C, D, E, M.

Comes in: nothing. Goes out: constants and ``require_frame_tag``. Door below: none.
"""

from implicit_geometry_kernel.frames.ids.frame_ids import (
    FRAME_ID_BY_LETTER,
    LETTER_BY_FRAME_ID,
)
from implicit_geometry_kernel.frames.ids.frame_tags import (
    FRAME_B,
    FRAME_C,
    FRAME_D,
    FRAME_E,
    FRAME_M,
    FRAME_R,
    FRAME_S,
    FRAME_SPRIME,
    FRAME_TAGS,
    FRAME_XYZ,
    FrameTag,
    require_frame_tag,
)

__all__ = [
    "FRAME_B",
    "FRAME_C",
    "FRAME_D",
    "FRAME_E",
    "FRAME_ID_BY_LETTER",
    "FRAME_M",
    "FRAME_R",
    "FRAME_S",
    "FRAME_SPRIME",
    "FRAME_TAGS",
    "FRAME_XYZ",
    "FrameTag",
    "LETTER_BY_FRAME_ID",
    "require_frame_tag",
]
