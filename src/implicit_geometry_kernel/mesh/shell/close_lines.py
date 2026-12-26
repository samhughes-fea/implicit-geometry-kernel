"""Layer edges as mesh lines of the shell, where they come close to another line or cross one (decision 0052).

A sub-partition band's edge is a mesh line along the span. Within ``e h`` of
another line it stands on that line (:func:`_merge_close_lines`, R9.36), and
past a line it crosses it is a new line (:func:`_split_crossing_edges`, R9.37).
``e`` is ``Tolerances.mesh_line``. The partition mesher calls both once per mesh.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

from implicit_geometry_kernel.provenance import emit_event
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

_U_TOL = DEFAULT_TOLERANCES.solve

#: A band edge that crosses another line along the span, and is within this
#: fraction of the local chord of it wherever both are there, is that line: an
#: edge a file places by its own arc measure lands a hair either side of the
#: feature it was drawn on (BG-094), and lines cannot cross.
_CROSS_CHORD = 1e-2


def _split_crossing_edges(real: list[dict], hints: list[dict], foot_lines: Sequence[dict],
                          tols: Sequence[float]) -> tuple[list[dict], list[dict]]:
    """A layer edge that crosses another line along the span is a new line on the far side (R9.37).

    A mesh line cannot cross another, but a ply that follows a cap crosses the
    foot of a web that does not. From the first station on the far side of a
    line the edge ``("band", name, k)`` is ``("band", name, k, n)``, its
    ``n``-th run; each run is held on its own side where the other is real, as
    a partition boundary that passes a web foot is. Feet count where they are
    held too (``foot_lines``), and so does the place just inside its host's end
    where an edge on that end waits (``hints``). A line the edge stays within ``tols[j]`` of
    wherever both are there is one it was drawn on, and is left to
    :func:`_merge_close_lines`. Returns ``real`` and ``hints`` with the runs' keys.
    """
    edges = sorted({k for at in real for k in at if k[0] == "band"}, key=repr)
    if not edges:
        return real, hints
    n = len(real)
    tol = np.asarray(tols, float)
    others = [{**hints[j], **foot_lines[j], **real[j]} for j in range(n)]
    keys = sorted({k for at in others for k in at if k[0] != "band"}, key=repr) + edges
    at_key = {k: np.array([float(at.get(k, np.nan)) for at in others]) for k in keys}
    run_of: dict = {}
    for m, key in enumerate(edges):
        own = at_key[key]
        starts: set = set()
        for other in keys[:len(keys) - len(edges) + m]:
            gap = own - at_key[other]
            there = np.flatnonzero(np.abs(gap) > _U_TOL)  # NaN, a line that is not there, is not
            if not len(there) or (np.abs(gap[there]) <= tol[there]).all():
                continue
            after = gap[there] > 0.0
            starts |= {int(j) for j in there[1:][after[1:] != after[:-1]]}
        for j in np.flatnonzero(~np.isnan(own)):
            run_of[(int(j), key)] = sum(1 for start in starts if start <= j)
    if not any(run_of.values()):
        return real, hints

    def named(rows: list[dict]) -> list[dict]:
        return [{(*k, run_of[(j, k)]) if run_of.get((j, k)) else k: u for k, u in at.items()} for j, at in enumerate(rows)]

    return named(real), named(hints)


def _crosses_another(line: np.ndarray, others: np.ndarray) -> bool:
    """Whether ``line`` (``u`` per station, NaN where absent) passes from one side of another line to the other."""
    gap = np.nan_to_num(others - line)
    return bool(((gap > _U_TOL).any(axis=1) & (gap < -_U_TOL).any(axis=1)).any())


def _merge_close_lines(real: list[dict], tols: Sequence[float], cross: Sequence[float] | None = None,
                       lengths: Sequence[float] | None = None, z_list: Sequence[float] | None = None,
                       ) -> tuple[list[dict], dict]:
    """Stand each band edge on a line it is close to wherever both are there (R9.36).

    A band edge takes the place of another line when, at every station ``j``
    where both are real, the two are within ``tols[j]`` (normalised ring ``u``),
    or they cross along the span and are within ``cross[j]``. The distance is
    always from the edge's own authored place, so edges never chain: five plies
    stepped by a third of the tolerance stand on two or three lines, not on one.
    Of several lines the nearest is taken. Web feet and partition boundaries
    keep their places, and the two edges of one band never share a line, so a
    band narrower than the tolerance keeps its own width and no layer is lost.

    A line and the edges on it are real where any of them is: at the line's own
    place where it is there, else at the first edge's, and an edge does not
    stand on a line that would then cross another. Returns the stations'
    lines and ``{edge: line}`` for the edges that moved. One ``clamp`` event
    per moved edge gives its largest move (metres with ``lengths``, else in ``u``).
    """
    n = len(real)
    keys = sorted({k for at in real for k in at}, key=repr)
    edges = [k for k in keys if k[0] == "band"]
    if not edges:
        return real, {}
    near = np.asarray(tols, float)
    far = near if cross is None else np.maximum(near, np.asarray(cross, float))
    scale = np.ones(n) if lengths is None else np.asarray(lengths, float)
    zs = np.arange(n, dtype=float) if z_list is None else np.asarray(z_list, float)

    def place(key) -> np.ndarray:
        return np.array([float(at.get(key, np.nan)) for at in real])

    roots = [k for k in keys if k[0] != "band"]
    at_root = np.array([place(k) for k in roots]).reshape(len(roots), n)
    on: dict = {k: set() for k in roots}  # line -> the ``(band, edge)`` that stand on it
    alias: dict = {}
    for key in edges:
        own = place(key)
        gap = at_root - own
        both = ~np.isnan(gap)
        size = np.where(both, np.abs(gap), 0.0)
        crosses = (np.where(both, gap, 0.0) > _U_TOL).any(axis=1) & (np.where(both, gap, 0.0) < -_U_TOL).any(axis=1)
        fits = both.any(axis=1) & ((size <= near).all(axis=1) | (crosses & (size <= far).all(axis=1)))
        move = (size * scale).max(axis=1, initial=0.0)
        found = [i for i in np.flatnonzero(fits) if (key[1], 1 - key[2]) not in on[roots[i]]
                 and not _crosses_another(np.where(np.isnan(at_root[i]), own, at_root[i]), np.delete(at_root, i, axis=0))]
        if not found:
            roots.append(key)
            at_root = np.vstack([at_root, own])
            on[key] = {key[1:3]}
            continue
        i = min(found, key=lambda m: float(move[m]))
        alias[key] = roots[i]
        on[roots[i]].add(key[1:3])
        at_root[i] = np.where(np.isnan(at_root[i]), own, at_root[i])
        if move[i] > 0.0:
            hit = np.flatnonzero(both[i])
            emit_event("clamp", "mesh.shell.partition_mesh",
                       f"layer edge {key!r} stands on mesh line {roots[i]!r} from z = {zs[hit[0]]:.6g} to {zs[hit[-1]]:.6g} m",
                       line=repr(key), onto=repr(roots[i]), stations=len(hit), z_first=float(zs[hit[0]]),
                       z_last=float(zs[hit[-1]]), distance=float(move[i]))
    if not alias:
        return real, alias
    where = {k: i for i, k in enumerate(roots)}
    out = []
    for j, at in enumerate(real):
        merged = {k: u for k, u in at.items() if k not in alias}
        for root in dict.fromkeys(alias.values()):
            if root not in merged and not np.isnan(at_root[where[root], j]):
                merged[root] = float(at_root[where[root], j])
        out.append(merged)
    return out, alias
