"""Columns that meet at the wall's inner corner in a bend tighter than the given layers are deep (R14 Section 3.7, BG-249).

The layers given on a wall can be deeper than the section's own skin. A bend of the outline
with a smaller radius than that depth has one inner corner: the normals on its two sides
cross before they reach the inner face. The columns there run from the outline to that
corner, so the outline is followed, and on a flat side every layer has its own depth.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any, NamedTuple

import numpy as np

__all__ = ["Fan", "fans"]

#: a bend turns by more than this in all; less is the wall's own curvature
_TURN = np.radians(20.0)
#: and by less than this; more is two walls that close on each other, which the wedge shares out
_FOLD = np.radians(135.0)
#: where a normal of the curve through the corner is looked for, in depths either side of the polygon's
_NEAR = 0.25
#: a corner this many depths or less from another wall is on that wall's inner face too
_CLEAR = 1.05


class Fan(NamedTuple):
    """The columns from ``lo`` to ``hi`` on the loop, which all end on ``corner``."""

    lo: float
    hi: float
    corner: np.ndarray
    #: the wall's depth there, from the outline
    depth: float

    def holds(self, a: float, length: float, slack: float = 0.0) -> bool:
        """Whether the column at ``a`` is one of these."""
        return bool((a - self.lo + slack) % length <= (self.hi - self.lo) % length + 2.0 * slack)

    def column(self, mid: np.ndarray, ray: np.ndarray, c: float, gauge: float) -> tuple[np.ndarray, np.ndarray, float]:
        """The loop's column ``(mid, ray, c)`` turned to run from its own point of the outline to the corner."""
        top = mid + 0.5 * gauge / c * ray
        span = top - self.corner
        long = float(np.linalg.norm(span))
        return top - 0.5 * gauge * span / self.depth, span / long, self.depth / long


def _points(loop: Any) -> tuple[np.ndarray, np.ndarray]:
    """The loop's own points and their arc coordinates, each once."""
    a = np.concatenate([a0 + t[:-1] * (a1 - a0) for a0, a1, t in zip(loop.a0, loop.a1, loop.tt)])
    X = np.vstack([p[:-1] for p in loop.pts])
    keep = np.r_[True, np.diff(a) > 4.0 * loop.tol]
    return a[keep], X[keep]


def _foot(loop: Any, corner: np.ndarray, at: float, near: float) -> float:
    """The loop position within ``near`` of ``at`` whose own normal passes through ``corner``; ``at`` where there is none."""
    def ahead(x: float) -> float:
        P, T = loop.at(x % loop.length)
        return float((corner - P[0]) @ T[0])

    lo, hi = at - near, at + near
    if not ahead(lo) > 0.0 > ahead(hi):
        return at
    while hi - lo > loop.tol:
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if ahead(mid) > 0.0 else (lo, mid)
    return 0.5 * (lo + hi)


def _clear(fan: Fan, a: np.ndarray, X: np.ndarray, length: float) -> bool:
    """Whether the bend's corner is off the inner face of every other wall; if not, the wedge shares the two out."""
    d = fan.depth
    beside = (a - fan.lo + d) % length <= (fan.hi - fan.lo) % length + 2.0 * d
    away = np.linalg.norm(X[~beside] - fan.corner, axis=1)
    return bool(not away.size or away.min() > _CLEAR * d)


def _moved_in(loop: Any, X: np.ndarray, D: np.ndarray) -> tuple[list[tuple[int, int]], Callable[..., tuple[float, float]]]:
    """The bends of the polygon ``X`` whose edges are moved in by ``D``, and what an edge loses at a corner.

    The edge that is used up first is taken out, its neighbours then meet each other, and so on
    until every edge left has a length. A bend is the pair of edges that stay with others
    between them.
    """
    n = len(X)
    E = np.roll(X, -1, axis=0) - X
    long = np.linalg.norm(E, axis=1)
    U = E / long[:, None]
    N = loop.outward(U)

    def turn(p: int, q: int) -> float:
        """The angle from edge ``p`` to edge ``q``, positive round the outside of the wall."""
        t = float(np.arctan2(U[p, 0] * U[q, 1] - U[p, 1] * U[q, 0], U[p] @ U[q]))
        return t if loop.ccw else -t

    def use(p: int, q: int, on: int) -> tuple[float, float]:
        """What edge ``on`` (``p`` or ``q``) loses at the end where the two meet: a length, and a length per depth."""
        if (p + 1) % n == q:
            return 0.0, float(np.tan(0.5 * turn(p, q)))
        # both lines move in by the depth d: P_on + s u_on - d n_on lies on the other line
        other, u = (q, U[p]) if on == p else (p, U[q])
        start, sign = (X[(p + 1) % n], -1.0) if on == p else (X[q], 1.0)
        slope = float(u @ N[other])
        if slope == 0.0:
            return 0.0, 0.0
        return (sign * float((X[other] - start) @ N[other]) / slope,
                sign * (float(N[on] @ N[other]) - 1.0) / slope)

    after, prior = (np.arange(n) + 1) % n, (np.arange(n) - 1) % n

    def gone(k: int) -> float:
        """The share of the wall's depth at which edge ``k`` has no length left; ``inf`` for one that stays."""
        (c0, m0), (c1, m1) = use(int(prior[k]), k, k), use(k, int(after[k]), k)
        left, rate = float(long[k]) - c0 - c1, m0 + m1
        return left / (rate * float(D[k])) if left < rate * float(D[k]) else np.inf

    when = np.array([gone(k) for k in range(n)])
    stays = np.ones(n, dtype=bool)
    while stays.sum() > 3 and np.isfinite(when).any():
        k = int(np.argmin(when))
        stays[k], when[k] = False, np.inf
        p, q = int(prior[k]), int(after[k])
        after[p], prior[q] = q, p
        when[p], when[q] = gone(p), gone(q)

    bends = [(int(p), int(after[p])) for p in np.flatnonzero(stays)]
    return [(p, q) for p, q in bends if (p + 1) % n != q and _TURN < turn(p, q) < _FOLD], use


def fans(loop: Any, depth: Callable[[float], float]) -> list[Fan]:
    """The rounded bends of the loop that are tighter than the wall's ``depth`` at them, one stack deep on both sides.

    Every edge of the outline's polygon is moved in square to itself (:func:`_moved_in`); the
    edges used up before the wall's inner face are a bend. Two walls that turn back on each
    other (``_FOLD``) are a wedge, not a bend. Where a layer stops inside a bend, the bend's
    corner is that of the deepest wall there.
    """
    a, X = _points(loop)
    L, n = float(loop.length), len(a)
    E = np.roll(X, -1, axis=0) - X
    long = np.linalg.norm(E, axis=1)
    N = loop.outward(E / long[:, None])
    middle = (a + 0.5 * long) % L
    half = np.array([0.5 * float(loop.gauge_at(float(q))) for q in middle])
    full = np.array([depth(float(q)) for q in middle])
    while True:
        bends, use = _moved_in(loop, X, full - half)
        out, deeper = [], False
        for p, q in bends:
            held = [(p + s) % n for s in range((q - p) % n + 1)]
            deep = float(full[held].max())
            d = deep - float(half[q])
            (c0, m0), (c1, m1) = use(p, q, p), use(p, q, q)
            hi = c1 + m1 * d
            corner = X[q] + hi / long[q] * E[q] - d * N[q]
            # the ends stand where the curve's own normals pass through the corner, so that the next column crosses neither
            ends = [_foot(loop, corner, at, _NEAR * deep) for at in (float(a[p] + long[p] - c0 - m0 * d), float(a[q] + hi))]
            deepest = max(deep, *(depth((x + s * loop.tol) % L) for x in ends for s in (-4.0, 4.0)))
            if deepest > deep + 4.0 * loop.tol or np.ptp(full[held]) > 4.0 * loop.tol:
                deeper = deeper or bool((full[held] < deepest).any())
                full[held] = deepest
            out.append(Fan(ends[0] % L, ends[1] % L, corner, deep))
        if not deeper:
            return [f for f in out if _clear(f, a, X, L)]
