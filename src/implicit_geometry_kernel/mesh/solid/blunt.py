"""The blunt base a trailing-edge wedge ends on (R14 Section 3.3, BG-246).

A wedge of the section solid mesh closes where the two walls' outer mould lines meet. On
a sharp edge that is one vertex of the outline. On a blunt one the outline ends in a
face, the base, between two corners, and the medial axis of the outline forks there: it
runs to the centre of the last disc inside the section, which touches both sides and the
base, and from there to each corner. :func:`base_face` finds the two corners, that centre
and the point where the disc touches the base, from the outline alone. :func:`base_corners`
finds the corners of a base in the loop's mid-line.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Sequence

import numpy as np

__all__ = ["BaseFace", "base_corners", "base_face", "wedge_on_base"]

#: The golden section's share: the search for the last disc keeps this share of its bracket a step.
_GOLDEN = 0.6180339887498949
#: No trailing-edge wedge is longer on one side than this share of the loop: a section thin
#: for longer than that has no wall to end the wedge on.
_WEDGE_SHARE = 0.25
#: Steps of that search: the bracket shrinks to under 1e-12 of the base's height.
_STEPS = 60


@dataclass(frozen=True)
class BaseFace:
    """A blunt base of the outline: its two corners, the last disc's centre and where it touches the base."""

    first: np.ndarray
    second: np.ndarray
    centre: np.ndarray
    touch: np.ndarray


def _corner_turns(ring: np.ndarray, span: float, which: np.ndarray) -> np.ndarray:
    """The signed angle the outline turns by at each vertex (positive to the left), seen over ``span``.

    The directions are those to the outline's points ``span`` before the vertex and after
    it along the outline, so an edge shorter than ``span`` (two vertices that an overlay left
    a round-off apart) turns no corner of its own.
    """
    n = len(ring)
    step = np.linalg.norm(np.roll(ring, -1, axis=0) - ring, axis=1)
    out = np.zeros(len(which))
    for q, i in enumerate(int(w) for w in which):
        ends = []
        for way in (-1, 1):
            j, left = i, span
            while True:
                nxt = (j + way) % n
                d = float(step[j] if way > 0 else step[nxt])
                if d >= left or nxt == i:
                    ends.append(ring[j] + min(left / d, 1.0) * (ring[nxt] - ring[j]) if d > 0.0 else ring[j])
                    break
                left -= d
                j = nxt
        before, after = ring[i] - ends[0], ends[1] - ring[i]
        out[q] = np.arctan2(before[0] * after[1] - before[1] * after[0], float(before @ after))
    return out


def base_face(ring: np.ndarray, near: np.ndarray, ray: np.ndarray, reach: float, corner: float, span: float,
              depth: Callable[[np.ndarray, np.ndarray], float]) -> BaseFace | None:
    """The base the outline ``ring`` ends in near the point ``near``, or ``None`` at a sharp edge.

    The base starts at the outline's corner within ``reach`` of ``near`` that lies farthest
    along ``ray`` and runs to the next corner of the outline, on either side, no more than
    ``reach`` along it. A corner is a vertex where the outline turns by ``corner`` or more
    to the inside, seen over the length ``span`` of outline. ``depth(o, d)`` is the medial depth from the outline's point ``o``
    along the unit vector ``d`` into the section (the radius of the disc that touches the
    outline at ``o`` and once more).
    """
    ring = np.asarray(ring, float)[:, :2]
    if len(ring) > 1 and np.allclose(ring[0], ring[-1], rtol=0.0, atol=0.0):
        ring = ring[:-1]
    keep = np.linalg.norm(ring - np.roll(ring, 1, axis=0), axis=1) > 0.0
    ring = ring[keep]
    n = len(ring)
    if n < 4:
        return None
    x, y = ring[:, 0], ring[:, 1]
    ccw = float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)) > 0.0
    local = np.flatnonzero(np.linalg.norm(ring - near, axis=1) <= 2.0 * reach)
    turns = np.zeros(n)
    turns[local] = _corner_turns(ring, span, local) * (1.0 if ccw else -1.0)
    corners = turns >= corner
    close = np.flatnonzero(corners & (np.linalg.norm(ring - near, axis=1) <= reach))
    if not close.size:
        return None
    k = int(close[np.argmax((ring[close] - near) @ ray)])
    found = []
    for way in (1, -1):
        j, run = k, 0.0
        while True:
            nxt = (j + way) % n
            run += float(np.linalg.norm(ring[nxt] - ring[j]))
            j = nxt
            if run > reach or j == k:
                break
            if corners[j] and run > span:
                found.append((run, j, way))
                break
    if not found:
        return None
    _, j, way = min(found)
    first, second = ring[k], ring[j]
    chord = second - first
    height = float(np.linalg.norm(chord))
    along = chord / height
    # the inside is on the left of a counter-clockwise outline
    inward = np.array([-along[1], along[0]]) * (1.0 if (way > 0) == ccw else -1.0)

    def radius(s: float) -> float:
        return depth(first + s * chord, inward)

    lo, hi = 0.0, 1.0
    for _ in range(_STEPS):
        a, b = hi - _GOLDEN * (hi - lo), lo + _GOLDEN * (hi - lo)
        if radius(a) < radius(b):
            lo = a
        else:
            hi = b
    s = 0.5 * (lo + hi)
    r = radius(s)
    if not np.isfinite(r) or r <= 0.0:
        return None
    touch = first + s * chord
    return BaseFace(first, second, touch + r * inward, touch)


#: A line that turns this much between two corners goes round a nose.
_NOSE = 0.5 * np.pi
#: A line between two corners this share of the loop long is a side of the section, not its base.
_SIDE = 0.25


def base_corners(curves: Sequence[np.ndarray], k: int, bonds: Sequence[np.ndarray], short: float, corner: float,
                 gap: float) -> list[int]:
    """The points inside the loop's run ``k`` that are corners of a blunt base.

    A pinched skin ends with the base's whole mid-line, between two corners, or with the part
    of it up to a point between the corners where the other skin begins, as on a base that
    bulges aft; under a bond that leaves the middle of the base each skin ends with a half of
    it, from a corner to the bond. The base may have points between its corners. ``curves``
    are the runs' points in the loop's order and ``bonds`` the bonds' points. A run's part of
    the base no longer than ``short`` is no base; a corner is a turn of ``corner`` or more, and
    a line that turns a right angle between the corners, or is a quarter of the loop long, is no base; points within ``gap`` are one.
    """
    y = curves[k]
    out: list[int] = []
    if len(y) < 4:
        return out
    side = _SIDE * sum(_length(c) for c in curves)
    for own, other in ((y, curves[k - 1][::-1]), (y[::-1], curves[(k + 1) % len(curves)])):
        bonded = any(float(np.linalg.norm(p[q] - own[0])) <= gap for p in bonds for q in (0, -1))
        a, turned = _to_corner(own, corner)
        if a is None or not short < _length(own[:a + 1]) < side:
            continue
        if not bonded:
            # the base's other corner is the run's end, or lies in the run beyond it
            across = _turn(other[1] - other[0], own[0] - own[1])
            if across < corner:
                b, beyond = _to_corner(other, corner)
                if b is None or turned + across + beyond >= _NOSE or _length(own[:a + 1]) + _length(other[:b + 1]) >= side:
                    continue
        out.append(a if own is y else len(y) - 1 - a)
    return sorted(set(out))


def _length(y: np.ndarray) -> float:
    """The length of a line of points."""
    return float(np.linalg.norm(np.diff(y, axis=0), axis=1).sum())


def _turn(a: np.ndarray, b: np.ndarray) -> float:
    """The angle between two directions, 0 where one has no length."""
    return float(abs(np.arctan2(a[0] * b[1] - a[1] * b[0], a @ b)))


def _to_corner(y: np.ndarray, corner: float) -> tuple[int | None, float]:
    """The first point after ``y[0]`` where the line turns by ``corner``, and how much it turned before.

    ``None`` where it turns a right angle in smaller steps first, or has no corner.
    """
    turned = 0.0
    for i in range(1, len(y) - 1):
        t = _turn(y[i] - y[i - 1], y[i + 1] - y[i])
        if t >= corner:
            return i, turned
        turned += t
        if turned >= _NOSE:
            break
    return None, turned


def wedge_on_base(loop: Any, base: BaseFace, tip: float, reach: float, merge: float,
                  stack_depth: Callable[..., float], thin: Callable[[float], bool],
                  edge: Callable[[float, float], float], either: bool = False) -> tuple[float, float, float] | None:
    """``(start, tip, end)`` on the loop of the wedge that ends on ``base``, or ``None`` where a side has a whole wall there.

    Each side is followed away from the base's corner in quarter stacks while it is
    ``thin`` (its medial depth less than the wall's stack); the wedge starts where it is
    the stack, found by ``edge(thin position, thick position)``. The tip is the loop's
    corner between the two corners' feet, a run end before a corner inside a run, the
    one nearest the base. The corners' feet are sought within ``reach`` of the loop's
    position ``tip``; ``merge`` is the length under which two positions are one. With
    ``either``, one side may have a whole wall there, as where it has the fewer layers: its
    start is then the tip.
    """
    L = loop.length

    def offset(a: float) -> float:
        return float((a - tip + 0.5 * L) % L - 0.5 * L)

    feet = sorted(offset(loop.locate(v, window=((tip - reach) % L, (tip + reach) % L))[0])
                  for v in (base.first, base.second))
    # a base about one wall high can have both corners' feet on one side of the loop's corner:
    # each side then starts at the corner itself (BG-251)
    feet = [min(feet[0], 0.0), max(feet[1], 0.0)]
    found: list[float | None] = []
    for foot, way in zip(feet, (-1, 1)):
        step = 0.25 * stack_depth((tip + foot + way * merge) % L, way)
        at = foot + way * step
        if not thin((tip + at) % L):
            if not either:
                return None
            found.append(None)
            continue
        # a slender wedge is thin for many stacks: it ends where a wall is whole, however far
        while abs(at - foot) <= _WEDGE_SHARE * L and thin((tip + at + way * step) % L):
            at += way * step
        if abs(at - foot) > _WEDGE_SHARE * L:
            return None
        found.append(edge((tip + at) % L, (tip + at + way * step) % L))
    between = [c for c in loop.corners() if feet[0] - merge <= offset(c) <= feet[1] + merge]
    ends = [c for c in between if float(np.abs(loop.a0 - c).min()) <= loop.tol] or between
    if not ends or found == [None, None]:
        return None
    end = min(ends, key=lambda c: float(np.linalg.norm(loop.column(c)[0] - base.touch)))
    return end if found[0] is None else found[0], end, end if found[1] is None else found[1]
