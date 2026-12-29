"""Closing a trailing-edge wedge layer by layer (R14 Section 3.3).

Where the two walls of a wedge are together thicker than the section, each point of it
belongs to the wall whose side of the outline is nearer, as far as that wall's stack
reaches. A wall's column therefore keeps its layers at their own depths and stops where it
leaves its own wall's ground: on the medial axis, or on the other wall's inner face where
the other wall has run out of layers before the axis (:func:`leaving_depth`). A layer ends
where the wall's inner interface meets that place, and the mesh has a column there
(:func:`interface_columns`, :func:`tail_events`).
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["FacingColumns", "cut_to", "interface_columns", "leaving_depth", "rows_between", "tail_events", "true_depth"]

_COINCIDENT = DEFAULT_TOLERANCES.coincident
#: Halvings of a bracket: a bracket of metres is then below the round-off of a coordinate.
_HALVINGS = 50
#: Samples per element length in the search for a layer's end along the wall.
_PER_ELEMENT = 4


def cut_to(depths: np.ndarray, stop: float, merge: float) -> np.ndarray:
    """A column's row-line ``depths`` stopped at ``stop``; a line within ``merge`` of it ends on it."""
    return np.where(depths > stop - merge, stop, depths) if stop < depths[-1] else depths


def true_depth(X: np.ndarray, A: np.ndarray, B: np.ndarray) -> tuple[float, np.ndarray]:
    """The distance from ``X`` to the segments ``(A, B)`` and the nearest point on them."""
    E = B - A
    long = np.einsum("ij,ij->i", E, E)
    u = np.clip(np.einsum("ij,ij->i", X - A, E) / np.where(long > 0.0, long, 1.0), 0.0, 1.0)
    foot = A + u[:, None] * E
    d = np.linalg.norm(foot - X, axis=1)
    q = int(np.argmin(d))
    return float(d[q]), foot[q]


def own_segments(o: np.ndarray, foot: np.ndarray, A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Which segments ``(A, B)`` of one closed ring are on the side of ``o``, not of ``foot``: nearer to it along the ring."""
    way = np.concatenate([[0.0], np.cumsum(np.linalg.norm(B - A, axis=1))])
    middle = 0.5 * (way[1:] + way[:-1])

    def away(X: np.ndarray) -> np.ndarray:
        E = B - A
        long = np.einsum("ij,ij->i", E, E)
        u = np.clip(np.einsum("ij,ij->i", X - A, E) / np.where(long > 0.0, long, 1.0), 0.0, 1.0)
        q = int(np.argmin(np.linalg.norm(A + u[:, None] * E - X, axis=1)))
        d = np.abs(middle - (way[q] + u[q] * (way[q + 1] - way[q])))
        return np.minimum(d, way[-1] - d)

    return np.asarray(away(o) < away(foot))


def leaving_depth(o: np.ndarray, d: np.ndarray, medial: float, own: float, A: np.ndarray, B: np.ndarray,
                  stack_at: Callable[[np.ndarray], float], wall: np.ndarray | None = None) -> float:
    """The depth at which the wall at ``o`` leaves its own ground, less than or equal to its own stack ``own``.

    ``medial`` is the medial depth along ``d``, less than ``own``. ``stack_at(foot)`` is the
    other wall's stack at a point of the outline. Where the other wall reaches the medial
    axis the wall stops there; where it does not, the wall goes on to the other's inner
    face, or to its own full depth where the two do not meet. The depth is the distance to
    the wall's own side of the outline, at the other's inner face on the same medial disc.
    ``wall`` marks the segments that are a side of the wedge, not its blunt base.
    """
    M = o + medial * d
    E = B - A
    long = np.einsum("ij,ij->i", E, E)
    u = np.clip(np.einsum("ij,ij->i", M - A, E) / np.where(long > 0.0, long, 1.0), 0.0, 1.0)
    feet = A + u[:, None] * E
    far = np.linalg.norm(feet - o, axis=1) > (1.0 - 1.0 / 1024.0) * medial
    foot = feet[int(np.argmin(np.where(far, np.linalg.norm(feet - M, axis=1), np.inf)))]
    other = stack_at(foot)
    mine = own_segments(o, foot, A, B)
    if wall is not None:
        mine &= wall
    if other >= medial or not mine.any():       # the mid-line's own corner past a blunt base has no side
        return medial
    X = foot + other * (M - foot) / float(np.linalg.norm(M - foot))
    return min(own, max(medial, true_depth(X, A[mine], B[mine])[0]))


class FacingColumns:
    """Two columns of a wedge that meet on the medial axis, as one line from outline to outline.

    A place on the line is its distance from the first column's foot: along the first
    column to the medial axis, then along the second. A wall that goes on past the medial
    axis, because the other has run out of layers, does so along the other's column, at
    the depths it has there from its own side of the outline. Both walls' nodes are then
    places on one line: the walls share those they both have, and leave a slit where
    neither has one.
    """

    def __init__(self, first: tuple[np.ndarray, np.ndarray, float], second: tuple[np.ndarray, np.ndarray, float],
                 A: np.ndarray, B: np.ndarray, wall: np.ndarray | None = None) -> None:
        wall = np.ones(len(A), bool) if wall is None else wall
        self.columns = (first, second)
        self.middle, self.length = first[2], first[2] + second[2]
        near = own_segments(first[0], second[0], A, B)
        self._sides = tuple((A[q], B[q]) for q in (near & wall, ~near & wall))

    def _across(self, w: int, e: float) -> float:
        """The depth from column ``w``'s side of the outline, at depth ``e`` of the other column."""
        o, d, _ = self.columns[1 - w]
        return true_depth(o + e * d, *self._sides[w])[0]

    def place(self, w: int, depth: float) -> float:
        """The place of ``depth`` of wall ``w`` (0 the first, 1 the second)."""
        here, there = self.columns[w][2], self.columns[1 - w][2]
        if depth <= here:
            c = depth
        else:
            lo, hi = 0.0, there
            for _ in range(_HALVINGS):
                e = 0.5 * (lo + hi)
                lo, hi = (e, hi) if self._across(w, e) > depth else (lo, e)
            c = self.length - 0.5 * (lo + hi)
        return c if w == 0 else self.length - c

    def depth(self, w: int, place: float) -> float:
        """Wall ``w``'s depth at a ``place``."""
        c = place if w == 0 else self.length - place
        return c if c <= self.columns[w][2] else self._across(w, self.length - c)


def interface_columns(lo: float, hi: float, length: float, h: float, tol: float, breaks: Sequence[float],
                      leaves: Callable[[float], float], lines: Callable[[float], np.ndarray]) -> list[float]:
    """The loop positions from ``lo`` to ``hi`` where an interface of the wall meets the place its column stops at.

    ``leaves(a)`` is the depth a column stops at and ``lines(a)`` the wall's interface depths.
    ``breaks`` are the loop positions between which the stack has the same layers.
    """
    span = (hi - lo) % length
    cuts = sorted({0.0, span, *(q for q in ((b - lo) % length for b in breaks) if tol < q < span - tol)})
    out: list[float] = []

    def off(s: float) -> np.ndarray:
        a = (lo + s) % length
        return np.asarray(lines(a)[1:] - leaves(a))

    for s0, s1 in zip(cuts, cuts[1:]):
        s0, s1 = s0 + min(4.0 * tol, 0.25 * (s1 - s0)), s1 - min(4.0 * tol, 0.25 * (s1 - s0))
        at = np.linspace(s0, s1, max(2, int(np.ceil(_PER_ELEMENT * (s1 - s0) / h))) + 1)
        off_at = [off(float(s)) for s in at]
        for a, b, fa, fb in zip(at, at[1:], off_at, off_at[1:]):
            for j in np.flatnonzero((fa > 0.0) != (fb > 0.0)) if len(fa) == len(fb) else ():
                u, v = float(a), float(b)
                for _ in range(_HALVINGS):
                    m = 0.5 * (u + v)
                    f = off(m)
                    u, v = (m, v) if len(f) == len(fa) and (f[j] > 0.0) == (fa[j] > 0.0) else (u, m)
                out.append((lo + 0.5 * (u + v)) % length)
    return out


def tail_events(depth: Callable[[float], float], lines: Sequence[float], hi: float, merge: float) -> list[float]:
    """The places ``0 <= s < hi`` past the loop's corner where the half depth of the tail equals one of ``lines``.

    A line within ``merge`` of the depth at the corner itself is met there, whichever side of it round-off puts it.
    """
    out = []
    first, last = depth(0.0), depth(hi)
    for n in lines:
        if abs(n - first) <= merge:
            out.append(0.0)
            continue
        if not min(first, last) < n < max(first, last):
            continue
        lo, up = 0.0, hi
        for _ in range(_HALVINGS):
            s = 0.5 * (lo + up)
            lo, up = (s, up) if (depth(s) > n) == (first > n) else (lo, s)
        out.append(0.5 * (lo + up))
    return sorted(out)


def rows_between(Lc: Sequence[float], Rc: Sequence[float], dl: np.ndarray, dr: np.ndarray
                 ) -> list[tuple[float, float, float, float, float, float, float, float, int]]:
    """A segment's elements ``(l0, l1, r0, r1, rl0, rl1, rr0, rr1, row)``, row by row: none crosses a layer interface.

    ``Lc`` and ``Rc`` are the depths of the nodes on its two columns, ``dl`` and ``dr`` its own row
    lines on them.
    """
    out = []
    for row in range(len(dl) - 1):
        left = _between(Lc, float(dl[row]), float(dl[row + 1]))
        right = _between(Rc, float(dr[row]), float(dr[row + 1]))
        for i, j, u0, u1, v0, v1 in _fan([f for _, f in left], [f for _, f in right]):
            out.append((left[i[0]][0], left[i[1]][0], right[j[0]][0], right[j[1]][0],
                        row + u0, row + u1, row + v0, row + v1, row))
    return out


def _between(values: Sequence[float], lo: float, hi: float) -> list[tuple[float, float]]:
    """The ``values`` from ``lo`` to ``hi`` with each one's fraction of the way; one value where the two are one."""
    if hi - lo <= _COINCIDENT:
        return [(min(values, key=lambda v: abs(v - lo)), 0.0)]
    return [(v, float(np.clip((v - lo) / (hi - lo), 0.0, 1.0))) for v in values
            if lo - _COINCIDENT <= v <= hi + _COINCIDENT]


def _fan(left: Sequence[float], right: Sequence[float]
         ) -> list[tuple[tuple[int, int], tuple[int, int], float, float, float, float]]:
    """The elements of one row between two edges with nodes at fractions ``left`` and ``right``.

    Per element the node indices on each edge and their fractions; one index twice is a
    triangle. An edge of one node is a closed row there: its fractions are the other's.
    """
    out = []
    i = j = 0
    while i < len(left) - 1 or j < len(right) - 1:
        up = i < len(left) - 1
        down = j < len(right) - 1
        if up and down and abs(left[i + 1] - right[j + 1]) <= _COINCIDENT:
            step = (i, i + 1), (j, j + 1)
        elif not down or (up and left[i + 1] < right[j + 1]):
            step = (i, i + 1), (j, j)
        else:
            step = (i, i), (j, j + 1)
        (i0, i1), (j0, j1) = step
        u0, u1, v0, v1 = left[i0], left[i1], right[j0], right[j1]
        if len(left) == 1:
            u0, u1 = v0, v1
        if len(right) == 1:
            v0, v1 = u0, u1
        out.append(((i0, i1), (j0, j1), u0, u1, v0, v1))
        i, j = i1, j1
    return out
