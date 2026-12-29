"""The inner corner of a wall that bends more tightly than it is thick (R14 Section 3.2, BG-249).

A wall of gauge ``g`` whose outline turns through a radius smaller than ``g`` has no inner
curve there to follow the outline: the lines offset from the two sides of the bend meet in a
corner, and the offset of the bend between them has turned over. The normals of the bend
cross before they reach the inner face, so a column on one is not a column of the wall.
"""

from __future__ import annotations

from typing import Any

import numpy as np

__all__ = ["inner_corner"]


def inner_corner(before: Any, after: Any, inward: np.ndarray, g_before: float, g_after: float
                 ) -> tuple[np.ndarray, float, float] | None:
    """``(corner, back, ahead)``: where the inner faces of two runs that meet smoothly cross, or ``None``.

    ``before`` ends where ``after`` starts, and ``inward`` is the joint's unit normal into the
    section. The inner faces are the two mid-lines moved in by half their gauges. ``back`` and
    ``ahead`` are the arc lengths from the joint to the points of the two mid-lines the corner
    is square to: between them no column on a normal reaches the inner face.
    """
    P, Q = np.asarray(before, float)[::-1, :2], np.asarray(after, float)[:, :2]
    sides = []
    for X, g, way in ((P, float(g_before), -1.0), (Q, float(g_after), 1.0)):
        keep = np.r_[True, np.any(np.diff(X, axis=0) != 0.0, axis=1)]
        X = X[keep]
        s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(X, axis=0), axis=1))]
        last = int(np.searchsorted(s, 4.0 * g)) + 1         # the corner of a bend up to a U is within this
        X, s = X[:last + 1], s[:last + 1]
        T = way * np.gradient(X, s, axis=0)
        n = np.column_stack([-T[:, 1], T[:, 0]]) / np.linalg.norm(T, axis=1)[:, None]
        n = n if float(n[0] @ inward) > 0.0 else -n
        sides.append((X + 0.5 * g * n, s))
    (A, sa), (B, sb) = sides
    if len(A) < 2 or len(B) < 2:
        return None
    # each segment of one inner face against each of the other
    a0, e = A[:-1, None], np.diff(A, axis=0)[:, None]
    b0, f = B[None, :-1], np.diff(B, axis=0)[None]
    den = e[..., 0] * f[..., 1] - e[..., 1] * f[..., 0]
    r = b0 - a0
    with np.errstate(divide="ignore", invalid="ignore"):
        u = (r[..., 0] * f[..., 1] - r[..., 1] * f[..., 0]) / den
        v = (r[..., 0] * e[..., 1] - r[..., 1] * e[..., 0]) / den
    hit = (den != 0.0) & (u >= 0.0) & (u <= 1.0) & (v >= 0.0) & (v <= 1.0)
    hit[0, 0] = False                                        # they start from one point
    if not hit.any():
        return None
    # the crossing furthest out along both is the trimmed faces' own
    i, j = max(zip(*np.nonzero(hit)), key=lambda ij: sa[ij[0]] + sb[ij[1]])
    back = float(sa[i] + u[i, j] * (sa[i + 1] - sa[i]))
    ahead = float(sb[j] + v[i, j] * (sb[j + 1] - sb[j]))
    return A[i] + u[i, j] * (A[i + 1] - A[i]), back, ahead
