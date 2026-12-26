"""The order round the ring of the shell's mesh lines that share a point (R9.9).

Every line runs the whole span, and the lines keep one order at every station.
Where several stand on one point, as where a cap edge has run onto a web foot,
their positions do not say which comes first, and a line held through that
station is placed between its neighbours there. The partition mesher takes
their order from here, both to place the held lines and to list the ring.
"""

from __future__ import annotations

from functools import cmp_to_key
from typing import Any, Callable, Sequence

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

_U_TOL = DEFAULT_TOLERANCES.solve


def _ring_order(at: dict, rank: dict, apart: Callable[[Any, Any, int], int] | None = None,
                j: int = 0) -> list:
    """The keys of ``at`` in order round the ring.

    Lines on one point are ordered by, in turn: the web foot on that point,
    which is after every boundary that follows an earlier foot and before every
    boundary that follows it (a boundary is keyed by the foot before it); the
    nearest station where the two lines are apart (``apart(a, b, j)`` with
    ``j`` this station: negative where ``a`` is first, 0 if there is none);
    their places in ``rank``, a neighbouring station's order; and their keys.
    """
    def side(key, foot) -> int:
        """-1 before ``foot``, 1 after it, 0 where the key does not say."""
        if key[0] != "partition_boundary" or at[foot] <= _U_TOL:
            return 0
        return 1 if key[1][1] == foot else -1

    def compare(a, b) -> int:
        if at[a] != at[b]:
            return -1 if at[a] < at[b] else 1
        by_foot = side(a, b) if b[0] == "junction" else -side(b, a) if a[0] == "junction" else 0
        if not by_foot and a[0] == b[0] == "partition_boundary" and a[1][1] != b[1][1]:
            # Two boundaries on a foot that one of them follows.
            by_foot = next((s for key, s in ((a, 1), (b, -1))
                            if at.get(key[1][1]) == at[a] and at[a] > _U_TOL), 0)
        return (by_foot or (apart(a, b, j) if apart is not None else 0)
                or rank.get(a, len(rank)) - rank.get(b, len(rank))
                or (repr(a) > repr(b)) - (repr(a) < repr(b)))

    return sorted(at, key=cmp_to_key(compare))


def _apart(real: Sequence[dict]) -> Callable[[Any, Any, int], int]:
    """``f(a, b, j)``: the order of two lines at the station nearest ``j`` where both are known and apart."""
    found: dict = {}

    def order(a, b, j: int) -> int:
        if (a, b) not in found:
            gaps = ((i, at[a] - at[b]) for i, at in enumerate(real) if a in at and b in at)
            found[a, b] = [(i, -1 if gap < 0.0 else 1) for i, gap in gaps if abs(gap) > _U_TOL]
        return min(found[a, b], key=lambda p: abs(p[0] - j))[1] if found[a, b] else 0

    return order


def _foot_between(foot_lines: dict, u: float, v: float) -> bool:
    """Whether a web foot stands strictly between ``u`` and ``v`` (normalised ring ``u``)."""
    lo, hi = min(u, v) + _U_TOL, max(u, v) - _U_TOL
    return any(lo < f < hi for f in foot_lines.values())
