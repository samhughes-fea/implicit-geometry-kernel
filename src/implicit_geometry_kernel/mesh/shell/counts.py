"""Column counts of a shell segment along the span, solved as one problem.

Interval assignment in structured-grid practice: every side of every block
takes a whole number of intervals, bounded by the size asked for and by what
the blocks between them can be filled with, and the numbers are chosen
together. In a partition shell mesh the blocks of one segment (a member
between two neighbouring mesh lines) are stacked along the span and share
only their rows, and neighbouring segments share a line but no count, so the
problem separates by segment and each segment's is a shortest path: the
count at each station is a state, a bay joins two states that its transition
pattern can fill, and the path of least cost is found exactly by dynamic
programming (decision 0052, plan row SS7).

The cost of a path is, at each station, how much finer than asked the count
is, and, at each bay where the count changes, a fixed price, a price per
pattern, how far the pattern's cells are from square, and a price for
standing beside a row that should be left regular (a rib's).
"""

from __future__ import annotations

import math
from typing import Collection, Sequence

import numpy as np

__all__ = ["solve_counts"]

#: Price of a bay in which the count changes: a change is worth making when the
#: count it saves is this much finer than asked, summed over the stations it serves.
CHANGE = 0.5
#: Price of each pattern (three-to-one quads, or a pentagon) in a changing bay.
PATTERN = 0.01
#: Price per unit of ``|ln(aspect)|`` of a changing bay's cells: patterns are
#: best where the bay is as long as the wide row's edges.
SQUARE = 0.1
#: Price of a change in a bay that touches a row to be left regular.
BESIDE = 0.2
#: Counts looked at above the largest count needed, in steps.
_HEADROOM = 2
#: A width this close above a whole number of edges is that number.
_WHOLE = 1.0e-9


def solve_counts(need: Sequence[int], width: Sequence[float], length_m: Sequence[float],
                 bay_m: Sequence[float], step: int = 2,
                 regular_rows: Collection[int] = ()) -> list[int] | None:
    """Column count of one segment at each of its stations, of least cost.

    Parameters
    ----------
    need : sequence of int
        The least count each station may take: its edges are then no longer
        than the size asked for (and no chord further from the surface than
        the tolerance).
    width : sequence of float
        The segment's width at each station in edges of the size asked for:
        the count it would take if counts were not whole.
    length_m : sequence of float
        The segment's width at each station in metres.
    bay_m : sequence of float
        Length of each bay along the span in metres, one fewer than stations.
    step : int
        What a count changes by: 2 with three-to-one quad patterns (one
        parity along the span), 1 with pentagons. A bay's two counts differ
        by no more than ``step`` times the smaller.
    regular_rows : collection of int
        Stations a change of count should keep away from (rib rows).

    Returns
    -------
    list of int or None
        The count at each station, each at least its ``need``; None if no
        run of counts satisfies the bounds (the caller then falls back on the
        per-segment rule).
    """
    n_st = len(need)
    if n_st == 0:
        return []
    least = [max(1, int(n)) for n in need]
    lo = max(1, min(least))
    hi = int(max(need)) + _HEADROOM * step
    states = np.arange(lo, hi + 1)
    wide = np.maximum(states[:, None], states[None, :])
    small = np.minimum(states[:, None], states[None, :])
    diff = wide - small
    joinable = (diff % step == 0) & (diff <= step * small)
    patterns = diff // step

    def station_cost(j: int) -> np.ndarray:
        # Columns more than the width's own (one, for a strip narrower than an edge), as
        # a fraction of the width: a strip far narrower than an edge is not to be split.
        own = max(float(width[j]), _WHOLE)
        cost = ((states - max(own, 1.0)) / own) ** 2
        # At or above the count needed; a count below the width's own (a need raised
        # by the chord check sits above it) is never looked at.
        return np.where(states >= least[j], cost, np.inf)

    best = station_cost(0)
    back: list[np.ndarray] = []
    for j in range(n_st - 1):
        bay = max(float(bay_m[j]), 0.0)
        # The wide row's edge, by the station that has the wide row.
        edge_a = float(length_m[j]) / states
        edge_b = float(length_m[j + 1]) / states
        edge = np.where(states[:, None] >= states[None, :], edge_a[:, None], edge_b[None, :])
        with np.errstate(divide="ignore", invalid="ignore"):
            aspect = np.where((edge > 0.0) & (bay > 0.0), bay / edge, 1.0)
            off_square = np.abs(np.log(aspect))
        change = CHANGE + PATTERN * patterns + SQUARE * off_square
        if j in regular_rows or j + 1 in regular_rows:
            change = change + BESIDE
        move = np.where(diff == 0, 0.0, change)
        move = np.where(joinable, move, np.inf)
        total = best[:, None] + move
        arg = np.argmin(total, axis=0)
        back.append(arg)
        best = total[arg, np.arange(len(states))] + station_cost(j + 1)
    end = int(np.argmin(best))
    if not math.isfinite(float(best[end])):
        return None
    path = [end]
    for arg in reversed(back):
        path.append(int(arg[path[-1]]))
    return [int(states[i]) for i in reversed(path)]
