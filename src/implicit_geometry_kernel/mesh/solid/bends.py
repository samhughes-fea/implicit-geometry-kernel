"""The columns of the skin loop at bends tighter than the wall is thick (R14 Section 3.2, BG-249)."""

from __future__ import annotations

from typing import Any, NamedTuple

import numpy as np

from implicit_geometry_kernel.blade import inner_corner

__all__ = ["TightBend", "tight_bends"]


class TightBend(NamedTuple):
    """A run end in a bend whose normals cross before they reach the wall's inner face."""

    #: the run end's arc coordinate on the loop
    a: float
    #: how far before and after it the first normals are that reach the inner face
    back: float
    ahead: float
    #: ``(mid point, outward ray, c)`` of the column to the inner corner; ``None`` where the
    #: mid-line has a corner of its own, whose mitre is the column
    column: tuple[np.ndarray, np.ndarray, float] | None


#: From this turn on two runs close a sharp wedge, whose columns meet on the medial axis (R14 Section 3.3).
_WEDGE_TURN = np.radians(150.0)


def tight_bends(loop: Any, corner_turn: float) -> list[TightBend]:
    """The tight bends at the loop's run ends, but not the corner of a sharp wedge."""
    out = []
    for k, a in enumerate(loop.a0):
        turn = loop.turn(float(a))
        if turn >= _WEDGE_TURN:
            continue
        P, ray, c = loop.column(float(a))
        g0, g1 = float(loop.gauge[k - 1]), float(loop.gauge[k])
        found = inner_corner(loop.pts[k - 1], loop.pts[k], -ray, g0, g1)
        if found is None:
            continue
        corner, back, ahead = found
        column = None
        if turn < corner_turn:
            top = P + 0.25 * (g0 + g1) / c * ray
            depth = float(np.linalg.norm(top - corner))
            column = 0.5 * (top + corner), (top - corner) / depth, 0.5 * (g0 + g1) / depth
        elif any(loop.turn(float(b)) >= corner_turn and -back < (b - a + 0.5 * loop.length) % loop.length - 0.5 * loop.length < ahead
                 for b in loop.breaks):
            continue                    # two corners closer than the wall is thick, as a low base's: each has its mitre
        out.append(TightBend(float(a), back, ahead, column))
    return out
