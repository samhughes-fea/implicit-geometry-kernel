"""Canonical short frame tags for structural containers across ``src``.

Source of truth for the R / B / S / S′ / C / E / M letter vocabulary. Long-form
section IDs live in :mod:`.frame_ids`; transforms live in this package.
Containers should type ``frame`` /
``*_frame`` fields as :data:`FrameTag` and validate with
:func:`require_frame_tag` at construction or finalize boundaries.

Notes
-----
Canonical short tags are single letters (plus ``S'`` and ``xyz``). Only exact
:data:`FRAME_TAGS` members are accepted (ASCII apostrophe on S′; no alias
rewriting).

Frame roles
-----------
R
    Rotor / global reference (span metadata; not a section XYZ).
B
    Twisted pitch-axis blade frame (installed outline = S rotated by twist).
S
    Twist-agnostic station; origin on the pitch / spanwise axis.
S'
    Twist-agnostic station; origin on the centroid axis.
E
    Laminate / ply / ABD material frame.
M
    Ply-material constitutive frame.
C
    Midline / shell-panel contour frame.
D
    Axis section frame (decision 0035): rows ``d1`` (chord, towards the trailing
    edge), ``d2 = d3 x d1``, ``d3`` the reference-axis tangent, the rotation-minimising
    frame turned by the measured twist. ``AxisFrames.frame`` and ``kappa`` are in it.
xyz
    The kernel's Cartesian order (R1.11): ``x`` towards the trailing edge, ``y``
    towards the suction side, ``z`` root to tip. B in swapped order, a reflection of
    B; ``SectionCut`` and ``ShellMesh`` are built in it.

The kernel maps between its geometric frames only (:mod:`.typed`): M needs a ply
angle and R the turbine, so neither is mapped.
"""

from __future__ import annotations

from typing import Literal

# Canonical short tags used on structural frame fields
FrameTag = Literal["R", "B", "S", "S'", "E", "M", "C", "D", "xyz"]

# Ordered catalogue of valid FrameTag values [-]
FRAME_TAGS: tuple[FrameTag, ...] = ("R", "B", "S", "S'", "E", "M", "C", "D", "xyz")

FRAME_R: FrameTag = "R"
FRAME_B: FrameTag = "B"
FRAME_S: FrameTag = "S"
FRAME_SPRIME: FrameTag = "S'"
FRAME_E: FrameTag = "E"
FRAME_M: FrameTag = "M"
FRAME_C: FrameTag = "C"
FRAME_D: FrameTag = "D"
FRAME_XYZ: FrameTag = "xyz"


def require_frame_tag(tag: str | None) -> FrameTag:
    """Require an exact canonical :data:`FrameTag` (no alias rewriting).

    Parameters
    ----------
    tag : str
        Exact tag from :data:`FRAME_TAGS` (e.g. ``"S'"``, ``"B"``).

    Returns
    -------
    FrameTag
        The same value, typed as :data:`FrameTag`.

    Raises
    ------
    ValueError
        If ``tag`` is ``None`` or not an exact member of :data:`FRAME_TAGS`.
        Message starts with ``ERROR: frame does not exist``.
    """
    if tag is None or tag not in FRAME_TAGS:
        raise ValueError(f"ERROR: frame does not exist: {tag!r}")
    return tag  # type: ignore[return-value]


__all__ = [
    "FRAME_B",
    "FRAME_C",
    "FRAME_D",
    "FRAME_E",
    "FRAME_M",
    "FRAME_R",
    "FRAME_S",
    "FRAME_SPRIME",
    "FRAME_TAGS",
    "FRAME_XYZ",
    "FrameTag",
    "require_frame_tag",
]
