"""Which member has the ground where a web meets a spar cap (R5.7, decision 0060).

A cap that goes on past a web on both sides is whole, and the web ends on the cap's
inner face. A cap that ends at the web ends on the web's face, and the web runs to the
skin. A web that covers a cap's whole width leaves no cap: that is refused where the cap
is asked for that narrow, and recorded where the cavity has trimmed it.

The answer is read from the wall recipes, once for each web and cap: the distance
fields and the polygons both follow what :class:`~.walls.CapWall` records.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from typing import Any, Literal

import numpy as np

from implicit_geometry_kernel.contract import InfeasibleSectionGeometry
from implicit_geometry_kernel.provenance import emit_event
from implicit_geometry_kernel.section.walls import CapWall

__all__ = ["cap_with_its_webs", "web_meets_cap"]

#: Halvings of the interval a web's face crosses a cap's surface in: to round-off.
_BISECTIONS = 60


def _crossings(airfoil_sdf: Any, web: Any, foot: np.ndarray, inward: np.ndarray, depths: np.ndarray) -> np.ndarray:
    """The points where the web's two faces cross the aerofoil's inward offsets, ``(face, depth, xy)``."""
    normal = np.array([-inward[1], inward[0]])
    half = 0.5 * float(web.thickness)
    start = foot[None, :] + np.array([[-half], [half]]) * normal                        # (2, 2)
    length = float(np.hypot(web.x_top - web.x_bot, web.y_top - web.y_bot))
    # from outside the skin to the web's middle: the field falls all the way
    lo = np.full((2, len(depths)), -(2.0 * half + float(depths[-1])))
    hi = np.full((2, len(depths)), 0.5 * length)
    for _ in range(_BISECTIONS):
        s = 0.5 * (lo + hi)
        p = start[:, None, :] + s[..., None] * inward
        phi = np.asarray(airfoil_sdf(p[..., 0].ravel(), p[..., 1].ravel()), float).reshape(s.shape)
        outside = phi > -depths[None, :]
        lo, hi = np.where(outside, s, lo), np.where(outside, hi, s)
    return np.asarray(start[:, None, :] + (0.5 * (lo + hi))[..., None] * inward)


def _touches(edge: float, faces: np.ndarray) -> bool:
    """Whether a cap's edge is within the web's width anywhere through the cap: ``faces`` is ``(2, 2)``, face by depth."""
    low, high = faces.min(axis=0), faces.max(axis=0)
    a, b = [float(v) for v in low], [float(v) for v in high]
    # edge - a and b - edge both non-negative at some depth, each linear from the cap's outer to its inner face
    u0, u1 = 0.0, 1.0
    for g0, g1 in ((edge - a[0], edge - a[1]), (b[0] - edge, b[1] - edge)):
        if g0 < 0.0 and g1 < 0.0:
            return False
        if g0 < 0.0:
            u0 = max(u0, g0 / (g0 - g1))
        elif g1 < 0.0:
            u1 = min(u1, g0 / (g0 - g1))
    return u0 <= u1


def web_meets_cap(airfoil_sdf: Any, web: Any, cap: CapWall) -> Literal["ends on it", "ends it", "covers it", "clear"]:
    """How ``web`` meets ``cap``, both in the chord frame.

    The web's two faces are followed through the cap's thickness, from the inner mould
    line to the cap's inner face, in the coordinate the cap's band is given in (``x``, or
    the distance along the webs' normal, R5.8). A band edge that is inside the web's
    width anywhere on the way is an end of the cap at the web.

    Returns
    -------
    str
        ``"ends on it"``: the cap goes on past both faces, and the web ends on the cap.
        ``"ends it"``: one edge of the cap is inside the web's width. ``"covers it"``: both
        are. ``"clear"``: the two do not meet.
    """
    top, bottom = np.array([web.x_top, web.y_top], float), np.array([web.x_bot, web.y_bot], float)
    foot, far = (top, bottom) if cap.surface in ("upper", "suction_surface") else (bottom, top)
    length = float(np.linalg.norm(far - foot))
    if length <= 0.0 or float(cap.cap_height) <= 0.0:
        return "clear"
    depths = float(cap.skin_thickness) + np.array([0.0, float(cap.cap_height)])
    p = _crossings(airfoil_sdf, web, foot, (far - foot) / length, depths)
    if cap.flapwise_nx is not None and cap.flapwise_c_lo is not None and cap.flapwise_c_hi is not None:
        c = float(cap.flapwise_nx) * p[..., 0] + float(cap.flapwise_ny or 0.0) * p[..., 1]
        edges = sorted((float(cap.flapwise_c_lo), float(cap.flapwise_c_hi)))
    else:
        c, edges = p[..., 0], sorted((float(cap.x_start), float(cap.x_end)))
    inside = [_touches(e, c) for e in edges]
    if all(inside):
        return "covers it"
    if any(inside):
        return "ends it"
    return "ends on it" if edges[0] < float(np.min(c)) and float(np.max(c)) < edges[1] else "clear"


def cap_with_its_webs(airfoil_sdf: Any, cap: CapWall, webs: Mapping[str, Any], *, asked: float) -> CapWall:
    """``cap`` with the webs that end it and the webs that end on it.

    ``asked`` is the width the cap was asked for, before it was trimmed to the cavity. A
    trimmed cap narrower than its web is where the cap runs out: the web takes its place,
    with a ``clamp`` event that gives the cap's width and area (width times height) that
    gave way.

    Raises
    ------
    InfeasibleSectionGeometry
        The cap is asked for no wider than a web that covers it.
    """
    how = {label: web_meets_cap(airfoil_sdf, web, cap) for label, web in webs.items()}
    covered = [label for label, h in how.items() if h == "covers it"]
    asked_out = [label for label in covered if float(webs[label].thickness) >= asked]
    if asked_out:
        raise InfeasibleSectionGeometry(
            f"the web {asked_out[0]!r} is {float(webs[asked_out[0]].thickness):.6g} m thick and covers the whole width of a "
            f"spar cap ({cap.surface}, x = {cap.x_start:.6g} to {cap.x_end:.6g} m), which leaves no cap. Widen the "
            "cap, make the web thinner, or use a layout without spar caps.")
    width = abs(float(cap.x_end) - float(cap.x_start))
    if cap.flapwise_c_lo is not None and cap.flapwise_c_hi is not None:
        width = abs(float(cap.flapwise_c_hi) - float(cap.flapwise_c_lo))
    for label in covered:
        emit_event("clamp", "section.assembly.web_on_cap", "the cap, trimmed to the cavity, is inside the web's thickness: no cap here",
                   web=label, surface=cap.surface, x_used=[float(cap.x_start), float(cap.x_end)],
                   web_thickness_m=float(webs[label].thickness), asked_m=float(asked),
                   width_lost_m=width, area_lost_m2=width * float(cap.cap_height))
    return replace(cap, cut_by=tuple(k for k, h in how.items() if h in ("ends it", "covers it")),
                   over=tuple(k for k, h in how.items() if h == "ends on it"))
