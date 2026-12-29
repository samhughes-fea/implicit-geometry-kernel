"""Where a web is absent its foot's line is held on the side of a partition's edge it starts on (BG-247).

A partition boundary no web foot sits on is followed along the span by the
foot line before it round the ring, held feet included
(``partition_mesh._track_boundaries``), and a held foot is placed among the
other feet alone. A boundary that is really there can then stand on one side
of a held foot at one station and on the other at the next. Nothing crossed:
the foot is not there. But the boundary became another line, and every column
between the two slid across the partition's edge in that bay. These functions
put the held foot on the side of the boundary it is on where the web is
really there, so the boundary is one line.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any

from implicit_geometry_kernel.mesh.shell.span_fairing import LEAN
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: Two lines this close in ``u`` are on one point (the mesher's own tolerance).
_U_TOL = DEFAULT_TOLERANCES.solve

#: A boundary this close to the ring's start or end stands on it.
_RING_END = 4.0 * _U_TOL

#: Passes of tracking and moving: each settles the feet one boundary crosses, and a
#: boundary crosses few.
_PASSES = 4


def _changes(bounds: Sequence[dict], lengths: Sequence[float], z_list: Sequence[float]):
    """``(j, old, new)``: a boundary line that ends at station ``j - 1`` where one of its kind begins at ``j`` within reach."""
    first: dict = {}
    for j, at in enumerate(bounds):
        for key in at:
            first.setdefault(key, j)
    for j in range(1, len(bounds)):
        reach = LEAN * (z_list[j] - z_list[j - 1])
        for old, u0 in bounds[j - 1].items():
            if old in bounds[j]:
                continue
            for new, u1 in bounds[j].items():
                differs = new[1][0] == old[1][0] and new[1][1] != old[1][1]
                # On the ring's start the boundary is the trailing edge: no foot is held across that.
                inside = min(u0, u1) > _RING_END and max(u0, u1) < 1.0 - _RING_END
                if first[new] == j and differs and inside and abs(u1 - u0) * lengths[j] <= reach:
                    yield j, old, new


def settle_held_feet(track: Callable[[list[dict]], list[dict]], feet: dict, foot_lines: list[dict],
                     lengths: Sequence[float], z_list: Sequence[float]) -> tuple[list[dict], list[dict]]:
    """``(foot_lines, bounds)`` with every held foot on one side of each boundary it meets (BG-247).

    ``track`` follows the partition boundaries for given foot lines. Where a
    boundary ends at one station and one of its kind begins at the next in the
    same place, and the two differ in the foot they follow, the feet between
    are held at both stations: the boundary did not cross a web, the held line
    was placed across it. Such a foot is moved, at the stations on the wrong
    side, to stand just beside the boundary on the side it has at the station
    nearest to where its web is, and the boundaries are followed again.

    Parameters
    ----------
    track : collections.abc.Callable
        ``foot_lines -> bounds``, the boundary tracker.
    feet : dict
        ``{(station, web, end): u}`` of the web feet that are there.
    foot_lines : list
        Per station, ``{foot key: u}`` of every foot, held where absent.
    lengths : collections.abc.Sequence
        The ring's length at each station, in metres.
    z_list : collections.abc.Sequence
        The stations' span positions.

    Returns
    -------
    tuple
        The foot lines, moved where needed, and the boundaries followed on them.
    """
    lines = [dict(at) for at in foot_lines]
    bounds = track(lines)
    there: dict[Any, list[int]] = {}
    for (j, web, end) in feet:
        there.setdefault((web, end), []).append(j)
    for _ in range(_PASSES):
        moved = False
        for j, old, new in _changes(bounds, lengths, z_list):
            u0, u1 = bounds[j - 1][old], bounds[j][new]
            for foot in sorted(lines[j], key=lambda k: lines[j][k]):
                real = there.get((foot[1], foot[2]), [])
                if not real or j - 1 in real or j in real or foot not in lines[j - 1]:
                    continue
                before0, before1 = lines[j - 1][foot] < u0 - _U_TOL, lines[j][foot] < u1 - _U_TOL
                if before0 == before1:
                    continue
                if min(real) >= j:  # the web starts further out: the side it has here is the one it starts on
                    rows, key, before = range(j - 1, -1, -1), old, before1
                elif max(real) <= j - 1:  # the web ended further in
                    rows, key, before = range(j, len(bounds)), new, before0
                else:
                    continue
                at = None
                for r in rows:
                    if r in real:
                        break
                    if key in bounds[r]:
                        u = bounds[r][key]
                        at = (u - 2.0 * _U_TOL) if before else (u + 2.0 * _U_TOL)
                    if at is None:
                        break
                    # Past the boundary's end the foot runs straight on from it.
                    lines[r][foot] = at
                    moved = True
        if not moved:
            break
        bounds = track(lines)
    return lines, bounds


__all__ = ["settle_held_feet"]
