"""How the layered solid follows a web's foot and a cap's end along the span (R14, decision 0060).

A web stands on the inner face of a cap that goes on past it, and beside the end face of
a cap that ends at it. Where the last web outboard of another one ends, the cap goes from
the first to the second, and the mesh keeps one topology: the cap is cut into two parts at
the web that stays, the part past it stops, and the rows under the web become the web's.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from implicit_geometry_kernel.mesh.solid.section import _FACE_SNAP, SectionSolidMesh

__all__ = ["columns_under_webs", "crossed_columns", "elements_under_webs", "end_beyond", "face_snap", "parts_past_webs"]


def crossed_columns(sources: Sequence[Sequence[tuple[float, Any]]], meshers: Sequence[Any]) -> set[int]:
    """The shell's loop columns that are beside a web's foot at one station, and in it or past it at another."""
    side: dict[tuple[int, str, int], set[int]] = {}
    for found, me in zip(sources, meshers):
        L = me.loop.length
        feet: dict[tuple[str, int], list[float]] = {}
        for a, n in found:
            if n[0] == "foot":
                feet.setdefault((n[1], n[2]), []).append(a)
        for (web, end), at in feet.items():
            off = [(a - at[0] + 0.5 * L) % L - 0.5 * L for a in at]
            lo, hi = min(off), max(off)
            for a, n in found:
                d = (a - at[0] + 0.5 * L) % L - 0.5 * L
                if n[0] != "col" or min(abs(d - x) for x in off) <= me.merge or not lo - me.h <= d <= hi + me.h:
                    continue                                  # one line with the foot (the merge plan's), or far from it
                side.setdefault((n[1], web, end), set()).add(-1 if d < lo else 1 if d > hi else 0)
    return {i for (i, _, _), seen in side.items() if len(seen) > 1}


def end_beyond(meshers: Sequence[Any], own: Sequence[Mapping[tuple[str, int, int], float]], key: tuple[str, int, int],
                at: Sequence[tuple[float, float]], sense: int, snap: Sequence[float]) -> list[float] | None:
    """The run end next past a stepped face ``key``'s wide place, one run end at every station.

    Per station its way along the loop (over the loop's length) from the layer's other end;
    ``None`` if there is none. It is one that every station has, by name: past the last
    web's end the web's own run end is there at some stations only, and the nearest run end
    would be another there. The run end the wide face stands on, within the section
    mesher's own snap distance ``snap`` where the face is the section's, is not past it.
    """
    names = [me.run_end_names() for me in meshers]
    best: list[float] | None = None
    for name in names[0]:
        if any(ns.count(name) != 1 for ns in names):
            continue
        way = []
        for me, ns, own_k, at_k, near in zip(meshers, names, own, at, snap):
            L = me.loop.length
            far = own_k[(key[0], key[1], 1 - key[2])]
            x = (sense * (float(me.loop.a0[ns.index(name)]) / L - far)) % 1.0
            x_w = (sense * (at_k[1] - far)) % 1.0
            if x <= x_w + near / L:
                break
            way.append(x)
        if len(way) == len(names) and (best is None or way[0] < best[0]):
            best = way
    return best


def parts_past_webs(meshers: Sequence[Any], tracks: Sequence[Mapping[tuple[str, int], int]]
                     ) -> list[list[tuple[str, int, float]]]:
    """Where a partial layer's part goes on past a web that it ends at at another station.

    Per station the cuts ``(layer key, part, arc coordinate)``, each on the web's row line
    whose foot the layer's end face stands on where it ends there: the web stands on the
    cap's inner face where the cap goes on (R5.7), and past the cut the cap stops with its web.
    """
    cuts: list[list[tuple[str, int, float]]] = [[] for _ in meshers]
    feet = []
    for me in meshers:
        at: dict[tuple[str, int], dict[int, float]] = {}
        for a, n in me.feet_found():
            at.setdefault((n[1], n[2]), {})[n[3]] = a
        feet.append(at)
    every = set(feet[0]).intersection(*feet[1:])
    for key in sorted((q[0], t) for q, t in tracks[0].items()):
        parts = [q for tr in tracks for q, t in tr.items() if (q[0], t) == key]
        if len(parts) < len(tracks):
            continue                       # (a track is one part at a station) not at every station
        for end in (0, 1):
            for foot in sorted(every):
                on: list[int | None] = []       # the row line the layer's end stands on
                through: list[bool] = []        # the layer goes on past the whole foot
                for me, q, at in zip(meshers, parts, feet):
                    L = me.loop.length
                    lo, hi = me.partial[q[0]][q[1]]
                    near = face_snap(me, (q[0], q[1], end)) if (q[0], q[1], end) in me._face_ranges else me.merge
                    off = {i: abs((a - (hi if end else lo) + 0.5 * L) % L - 0.5 * L) for i, a in at[foot].items()}
                    i = min(off, key=lambda i: off[i])
                    on.append(i if off[i] <= near else None)
                    through.append(all(near < (a - lo) % L < (hi - lo) % L - near for a in at[foot].values()))
                lines = {i for i in on if i is not None}
                if len(lines) != 1 or not any(through) or any((i is None) != t for i, t in zip(on, through)):
                    continue
                for k, cut in enumerate(through):
                    if cut:
                        q = parts[k]
                        cuts[k].append((q[0], q[1], feet[k][foot][next(iter(lines))]))
    return cuts


def columns_under_webs(me: Any, feet: Mapping[str, Sequence[Sequence[Any]]], cuts: Sequence[tuple[str, int, float]]
                        ) -> dict[str, dict[Any, tuple[str, int, Any]]]:
    """Per layer key cut at a web's foot (``cuts``), the foot's other columns: ``{column: (web, row line, cut's column)}``."""
    out: dict[str, dict[Any, tuple[str, int, Any]]] = {}
    L = me.loop.length
    at = {name: float(a) for a, name in zip(me.stations, me.column_names)}
    for label, _, a in cuts:
        for web, ends in feet.items():
            for foot in ends:
                on = [n[0] for n in foot if n is not None]
                cut = [n for n in on if abs((at[n] - a + 0.5 * L) % L - 0.5 * L) <= me.merge]
                if cut:
                    out.setdefault(label, {}).update(
                        {n[0]: (web, q, cut[0]) for q, n in enumerate(foot) if n is not None and n[0] not in cut})
    return out


def elements_under_webs(base: SectionSolidMesh, under: Mapping[str, Mapping[Any, tuple[str, int, Any]]]) -> dict[int, int]:
    """Per element of a cut layer under a web (``columns_under_webs``), the web's element that stands on it."""
    corners = [{int(i) for i in el[:4 if kind[0] == "Q" else 3]} for el, kind in zip(base.elements, base.kinds)]
    out: dict[int, int] = {}
    for key, columns in under.items():
        for w in sorted({w for w, _, _ in columns.values()}):
            feet: dict[frozenset, int] = {}
            for e, (name, rk) in enumerate(zip(base.region, base.region_kind)):
                if rk == "web" and name == w:
                    on = frozenset(base.node_ident[i][1] for i in corners[e]
                                   if base.node_ident[i] is not None and base.node_ident[i][0] == "loop")
                    if len(on) == 2:
                        feet[on] = e
            for e, lay in enumerate(base.layer):
                names = [base.node_ident[i] for i in corners[e]]
                if lay == key and all(x is not None and x[0] == "loop" for x in names):
                    on = frozenset(x[1] for x in names if x is not None)
                    if on in feet:
                        out[e] = feet[on]
    return out


def face_snap(me: Any, key: tuple[str, int, int]) -> float:
    """The distance within which a run end or a shell column is on the end face ``key`` of mesher ``me``.

    A cap that ends on a partition boundary lands a fraction of the wall's thickness
    from it (its polygon is a chord polyline): the section mesher's own share,
    ``_FACE_SNAP``, of the wall with the cap (the loop's gauge and the face's length).
    """
    face = me._faces[me._face_ranges.index(key)]
    wall = float(np.max(me.loop.gauge)) + float(np.linalg.norm(face.inner - face.outer))
    return max(float(me.merge), _FACE_SNAP * wall)
