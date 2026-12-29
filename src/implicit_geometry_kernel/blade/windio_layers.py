"""windIO layers placed on the blade as layer extents (decision 0028).

A windIO ``structure.layers`` entry gives a layer's name, its thickness along the
span and its arc window ``[start_nd_arc, end_nd_arc]`` on the outer mould line
(0 at the trailing edge, round the suction side to the leading edge and back
along the pressure side to 1). This is the geometric half of the layer table:
:func:`windio_layer_extents` places each skin or cap layer on the loop partitions
of the blade's own sections as :class:`~implicit_geometry_kernel.structure.LayerExtent`
bands under the layer's name. Its material and fibre orientation are not read
here; they belong to the caller's ply book.

Each sampled section maps a loop partition's mid-line points to the arc fraction
of their nearest point on that section's outer mould line, so a layer's arc
window becomes a ``t`` window on every partition it covers. A layer split
across partitions gives one extent per partition, with the same layer key.

A layer on a web (``web: <name>``) covers that web's whole depth. At each sample
the file's web is the shear-web run of the section whose two ends lie nearest,
in arc fraction, to the web's ``start_nd_arc`` and ``end_nd_arc`` there; the
layer becomes an extent on that run's partition with the full ``t`` window. A
layer whose web is not in ``structure.webs``, has no arc tables, or matches no
run at any sample is returned as skipped.
"""

from __future__ import annotations

import sys
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from typing import Any

import numpy as np
from scipy.integrate import trapezoid

from implicit_geometry_kernel._numeric import segment_param

from implicit_geometry_kernel.blade.loft import side_curves
from implicit_geometry_kernel.blade.topology import anchor_stations
from implicit_geometry_kernel.blade.trailing_edge import CLOSURE_NAME
from implicit_geometry_kernel.blade.windio_arc import _base_pieces
from implicit_geometry_kernel.blade.windio_nd import (
    _STEP,
    _anchors_by_name,
    _grid_to_z,
    _nd_table,
    _refuse_missing_values,
    _refuse_part_web_layers,
    _web_start_end,
    resolve_nd_arc_table,
)
from implicit_geometry_kernel.provenance import emit_event, events_captured
from implicit_geometry_kernel.structure import LayerExtent, TableLaw
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

#: Narrowest ``t`` window kept at a sample (a layer that only touches a partition).
_MIN_DT = 1e-4

#: Largest summed arc-fraction distance of a web run's two ends from the file
#: web's two arcs for the run to be that web. Runs end on the skin mid-surface,
#: half a skin inside the outer mould line, so a match lands within about 1e-3;
#: two webs of a blade sit a tenth of the arc or more apart.
_WEB_ARC_TOL = 0.02  # a matching window (which web is meant), not a tolerance: see tolerance.py


def _oml_arc(geo, z: float, arc_convention: str = "surface") -> tuple[np.ndarray, np.ndarray]:
    """OML points ``(x, y)`` at ``z`` and their arc fraction, trailing edge, suction side, leading edge, pressure side.

    With ``arc_convention="with_base"`` an open trailing edge's base is part of the
    arc: the mid-point of its two corners is the first and last point (decision 0033).
    """
    p = np.asarray(geo.oml_polyline(float(z)), float)[:, :2]
    chord, *_rest, surfaces = geo.interpolate(float(z))
    x_up, upper, x_lo, lower = side_curves(surfaces)
    # the outline is a ring with its first point repeated: on an open trailing edge its last piece is the base, on a
    # closed one it is the end of the pressure side, which belongs to the arc (BG-300)
    if len(p) == len(x_up) + len(x_lo):
        p = p[:-1]
    if arc_convention == "with_base":
        if abs(float(upper[-1]) - float(lower[-1])) * float(chord) > 1e-9:
            mid = 0.5 * (p[0] + p[-1])
            p = np.vstack([mid, p, mid])
    elif arc_convention != "surface":
        raise ValueError(f"arc_convention must be 'surface' or 'with_base', not {arc_convention!r}")
    seg = np.linalg.norm(np.diff(p, axis=0), axis=1)
    arc = np.concatenate([[0.0], np.cumsum(seg)])
    return p, arc / arc[-1]


def _nearest_arc(p: np.ndarray, arc: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Arc fraction of the nearest OML point to each of ``q``."""
    a, b = p[:-1], p[1:]
    d = b - a
    w = segment_param(np.einsum("kij,ij->ki", q[:, None, :] - a[None], d), np.einsum("ij,ij->i", d, d))
    foot = a[None] + w[..., None] * d[None]
    k = np.argmin(np.einsum("kij,kij->ki", foot - q[:, None, :], foot - q[:, None, :]), axis=1)
    rows = np.arange(len(q))
    return arc[k] + w[rows, k] * (arc[k + 1] - arc[k])


def _run_t(points: np.ndarray) -> np.ndarray:
    seg = np.linalg.norm(np.diff(points, axis=0), axis=1)
    t = np.concatenate([[0.0], np.cumsum(seg)])
    return t / t[-1] if t[-1] > 0.0 else t


def _narrowest(t: float) -> tuple[float, float]:
    """The narrowest window kept, about ``t`` and inside the partition."""
    start = min(max(t - 0.5 * _MIN_DT, 0.0), 1.0 - _MIN_DT)
    return start, start + _MIN_DT


def _windows_on_loop(geo, z: float, s0: float, s1: float, arc_convention: str = "surface",
                     keep: Mapping[str, tuple[float, float]] | None = None) -> dict[str, tuple[float, float]]:
    """``{partition: (t0, t1)}`` that the arc window ``[s0, s1]`` covers at ``z``.

    A window of the whole loop covers every loop partition whole, with no projection:
    near the tip, where the section is small, a run's end can land on the far side
    of the seam, which gave such a window a part of a partition only, or none (BG-135).
    A partition in ``keep`` (its window at the sample beside) that the window does not reach gets the narrowest window, at
    its point nearest to it.
    """
    keep = keep or {}
    runs = geo.section_at(float(z)).shell_graph().loop
    if s0 <= 0.0 and s1 >= 1.0:
        return {run.name: (0.0, 1.0) for run in runs if len(run.points) >= 2}
    p, arc = _oml_arc(geo, z, arc_convention)
    out: dict[str, tuple[float, float]] = {}
    for run in runs:
        pts = np.asarray(run.points, float)[:, :2]
        if len(pts) < 2:
            continue
        s = _nearest_arc(p, arc, pts)
        if run.name == CLOSURE_NAME:
            window = _window_on_closure(s, _run_t(pts), s0, s1)
            if window is not None:
                out[run.name] = window
            elif run.name in keep:   # it has no one nearest point: the panel crosses the seam
                out[run.name] = _narrowest(0.5 * sum(keep[run.name]))
            continue
        # At the trailing edge arc 0 and arc 1 meet: a point there may land on
        # either. Keep every point on the run's own side of the seam.
        mid = float(np.median(s))
        s = np.where((mid < 0.5) & (s > mid + 0.5), s - 1.0, s)
        s = np.where((mid >= 0.5) & (s < mid - 0.5), s + 1.0, s)
        # Near the tip the section is small, and a run's end at the trailing edge can
        # land on the other surface; it then takes its neighbour's arc (BG-135).
        if len(s) >= 3:
            for end, nxt in ((0, 1), (-1, -2)):
                if abs(s[end] - s[nxt]) > _END_JUMP:
                    s[end] = s[nxt]
        t = _run_t(pts)
        if s[-1] < s[0]:
            s, t = s[::-1], t[::-1]
        s = np.maximum.accumulate(s)
        # Arc 0 and arc 1 are the trailing edge itself: a window that reaches
        # either takes in the run's points at the seam, wherever they landed.
        lo = float(s[0]) if s0 <= 0.0 else max(s0, float(s[0]))
        hi = float(s[-1]) if s1 >= 1.0 else min(s1, float(s[-1]))
        ta, tb = sorted((float(np.interp(lo, s, t)), float(np.interp(hi, s, t))))
        if hi - lo > 0.0 and tb - ta >= _MIN_DT:
            out[run.name] = (ta, tb)
        elif run.name in keep:
            mid = float(np.interp(0.5 * (min(s0, s1) + max(s0, s1)), s, t))
            out[run.name] = _narrowest(mid)
    return out


def _base_corners(geo, z: float) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """The suction and pressure corners of an open trailing-edge base at ``z``, and the two surfaces' points; or ``None``.

    The base is a gap between the ends of the surfaces, or listed as their last points (:func:`section_arc_loop`).
    """
    p, _arc = _oml_arc(geo, z)
    chord, *_rest, (_x, upper, lower) = geo.interpolate(round(float(z), 9))
    if abs(float(upper[-1]) - float(lower[-1])) * float(chord) <= DEFAULT_TOLERANCES.coincident:   # a listed base: p[0] is its middle
        half = len(p) // 2
        above, below = _base_pieces(p[:half]), _base_pieces(p[:half:-1])
        if not (above or below):
            return None
        p = p[above:len(p) - below]
    return p[0], p[-1], p


def _on_base(geo, z: float) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """``{partition: (t at the ends of its segments, length in metres of each on the open base)}`` at ``z``.

    A segment of a wall's mid-line is on the base where its middle is nearer the base than either surface.
    """
    corners = _base_corners(geo, z)
    if corners is None:
        return {}
    first, last, surfaces = corners
    out = {}
    for run in geo.section_at(float(z)).shell_graph().loop:
        pts = np.asarray(run.points, float)[:, :2]
        if len(pts) < 2:
            continue
        mid, seg = 0.5 * (pts[1:] + pts[:-1]), np.linalg.norm(np.diff(pts, axis=0), axis=1)
        near = _distance_to(mid, np.vstack([first, last])) < _distance_to(mid, surfaces)
        if near.any():
            out[run.name] = (_run_t(pts), np.where(near, seg, 0.0))
    return out


def _distance_to(q: np.ndarray, line: np.ndarray) -> np.ndarray:
    """Distance of each of ``q`` to the polyline ``line``."""
    a, d = line[:-1], np.diff(line, axis=0)
    w = segment_param(np.einsum("kij,ij->ki", q[:, None, :] - a[None], d), np.einsum("ij,ij->i", d, d))
    return np.linalg.norm(a[None] + w[..., None] * d[None] - q[:, None, :], axis=2).min(axis=1)


def _note_strips_on_base(geo, laid, arc_convention: str) -> None:
    """A ``clamp`` event for each layer that covers an open base from one side (BG-292).

    ``laid`` holds ``(layer, side, partition, [(z, t0, t1)])``, with ``t0 = t1`` where the layer does not come
    from that side. Its area on the base is linear between the samples; the file's own part is half the base
    where its arcs count the base, and nothing where they do not.
    """
    bases: dict[float, dict[str, tuple[np.ndarray, np.ndarray]]] = {}
    found: dict[tuple[str, str], dict[str, Any]] = {}
    for layer, side, host, rows in laid:
        widths, halves = [], []
        for z, t0, t1 in rows:
            if z not in bases:
                bases[z] = _on_base(geo, z)
            t, metres = bases[z].get(host, (np.array([0.0, 1.0]), np.zeros(1)))
            step = np.diff(t)
            covered = np.clip(np.minimum(t[1:], t1) - np.maximum(t[:-1], t0), 0.0, None)
            widths.append(float(np.sum(metres * np.divide(covered, step, out=np.zeros_like(step), where=step > 0.0))))
            halves.append(0.5 * sum(float(m.sum()) for _t, m in bases[z].values()))
        if max(widths) <= 0.0:
            continue
        z = np.asarray([row[0] for row in rows])
        entry = found.setdefault((layer, side), {"area": 0.0, "file": 0.0, "hosts": set(), "widest": (0.0, 0.0)})
        entry["area"] += float(trapezoid(widths, z))
        if arc_convention == "with_base":
            entry["file"] += float(trapezoid(np.minimum(widths, halves), z))
        entry["hosts"].add(host)
        k = int(np.argmax(widths))
        entry["widest"] = max(entry["widest"], (widths[k], float(z[k])))
    for (layer, side), entry in found.items():
        emit_event("clamp", "blade.windio_layers.base",
                   f"layer {layer!r} covers {entry['area']:.3g} m2 of the open trailing-edge base from the {side} side; "
                   f"the file's arcs, read as {arc_convention!r}, put {entry['file']:.3g} m2 of it there (BG-292)",
                   layer=layer, side=side, partitions=sorted(entry["hosts"]), arc_convention=arc_convention,
                   area=entry["area"], area_in_file=entry["file"],
                   widest=entry["widest"][0], z_widest=entry["widest"][1])


def _window_on_closure(s: np.ndarray, t: np.ndarray, s0: float, s1: float) -> tuple[float, float] | None:
    """The part ``(t0, t1)`` of the trailing-edge closure that the arc window ``[s0, s1]`` covers.

    The panel crosses the seam: its points (arcs ``s`` at ``t``) lie beside arc 0 on one
    side of it and beside arc 1 on the other, so they are read as one arc through 0
    (BG-151). Where the file measures the arc along the surfaces only, an open base has
    no arc of its own: ``_SEAM`` of slope then gives each side the half next to it, as
    where the base counts.
    """
    s = np.unwrap(s, period=1.0)
    s = s - np.round(np.median(s))
    s = s + (_SEAM if s[0] >= s[-1] else -_SEAM) * (0.5 - t)
    if s[-1] < s[0]:
        s, t = s[::-1], t[::-1]
    s = np.maximum.accumulate(s)
    for shift in (0.0, -1.0):          # beside arc 0, beside arc 1
        lo, hi = max(s0 + shift, float(s[0])), min(s1 + shift, float(s[-1]))
        if hi - lo > 0.0:
            ta, tb = sorted((float(np.interp(lo, s, t)), float(np.interp(hi, s, t))))
            return (ta, tb) if tb - ta >= _MIN_DT else None
    return None


def _web_on_section(geo, z: float, s0: float, s1: float,
                    arc_convention: str = "surface") -> dict[str, tuple[float, float]]:
    """``{web partition: (0, 1)}`` for the section's web whose ends are nearest the arcs ``s0`` and ``s1`` at ``z``.

    Empty when the section has no web there within ``_WEB_ARC_TOL``: a file web
    outside its span window is never put on a neighbouring web.
    """
    runs = [r for r in geo.section_at(float(z)).shell_graph().webs if len(r.points) >= 2]
    if not runs:
        return {}
    p, arc = _oml_arc(geo, z, arc_convention)
    want = sorted((s0 % 1.0, s1 % 1.0))
    best, best_d = None, np.inf
    for run in runs:
        pts = np.asarray(run.points, float)[:, :2]
        ends = sorted(float(v) for v in _nearest_arc(p, arc, pts[[0, -1]]))
        d = abs(ends[0] - want[0]) + abs(ends[1] - want[1])
        if d < best_d:
            best, best_d = run.name, d
    return {} if best is None or best_d > _WEB_ARC_TOL else {best: (0.0, 1.0)}


def _law(z: list[float], v: list[float]):
    return float(v[0]) if np.allclose(v, v[0], rtol=0.0, atol=1e-12) else TableLaw(z, v)


def _live_pieces(zt: np.ndarray, t: np.ndarray, step: np.ndarray | None = None) -> list[tuple[np.ndarray, np.ndarray]]:
    """The layer's thickness table as the pieces ``(z, t)`` of the span where the layer is there.

    The table is linear between its rows, so a layer that grows from a row of zero
    thickness, or fades to one, starts or ends at that row, and its piece has the
    row (BG-273). Two rows closer together than the thickness that comes or goes
    between them are a step, not a ramp: the layer starts or ends at the row that has it,
    with its thickness there. So it does at the table's own ends
    (BG-227). A table of one value holds along the whole span. ``step`` is true between the two
    rows of a span position given twice: the layer is there on both sides in two pieces, so the mesh
    has a row at the step.
    """
    if len(zt) == 1:
        return [(np.array([-np.inf, np.inf]), np.array([t[0], t[0]]))] if t[0] > 0.0 else []
    pieces: list[tuple[np.ndarray, np.ndarray]] = []
    has = t > 0.0
    step = np.zeros(len(t) - 1, bool) if step is None else step
    for first in np.flatnonzero(has & ~np.concatenate([[False], has[:-1] & ~step])).tolist():
        last = first
        while last + 1 < len(t) and has[last + 1] and not step[last]:
            last += 1
        lo, hi = first, last
        if first > 0 and t[first - 1] <= 0.0 and zt[first] - zt[first - 1] > t[first]:
            lo = first - 1
        if last + 1 < len(t) and t[last + 1] <= 0.0 and zt[last + 1] - zt[last] > t[last]:
            hi = last + 1
        ends = zt[lo:hi + 1].copy()
        if last + 1 < len(t) and step[last]:
            ends[-1] = zt[last + 1]   # up to the position itself, where the other piece begins
        pieces.append((ends, np.maximum(t[lo:hi + 1], 0.0)))
    return pieces


def _thickness_at(z: float, zt: np.ndarray, t: np.ndarray) -> float | None:
    """The thickness at ``z`` of one of :func:`_live_pieces`'s pieces, ``None`` past its ends."""
    if not round(zt[0], 9) <= round(z, 9) <= round(zt[-1], 9):  # as the samples are told apart
        return None
    return float(t[0]) if np.isinf(zt[0]) else float(np.interp(z, zt, t))


def _closings(geo, z_of_s: np.ndarray | None, start: tuple[np.ndarray, np.ndarray],
              end: tuple[np.ndarray, np.ndarray]) -> list[float]:
    """The span positions where a layer's two edges meet, so that it narrows to nothing there (BG-284).

    The arc tables are linear between their rows, so between a row where the window is open and the
    next one where it is closed the layer narrows to the point where its edges cross. Two rows
    closer together than the width that comes or goes, in metres, are a step, not a taper: the
    layer stops at the open one with its width, as it does where its thickness steps (BG-273).
    """
    s = np.unique(np.concatenate([start[0], end[0]]))
    z = _grid_to_z(s, z_of_s)
    width = np.interp(s, *end) - np.interp(s, *start)
    z_lo, z_hi = float(geo.stations[0].z), float(geo.stations[-1].z)
    found = []
    for i, j in ((i, j) for a in range(len(s) - 1) for i, j in ((a, a + 1), (a + 1, a))):
        if not width[i] > _ZERO_WIDTH >= width[j]:
            continue
        meet = float(z[i] + (z[j] - z[i]) * width[i] / (width[i] - min(width[j], 0.0)))
        outline = np.asarray(geo.oml_polyline(float(np.clip(z[i], z_lo, z_hi))), float)[:, :2]
        around = float(np.linalg.norm(np.diff(outline, axis=0), axis=1).sum())
        if z_lo <= meet <= z_hi and abs(meet - float(z[i])) > width[i] * around:
            found.append(meet)
    return found


_SEAM = DEFAULT_TOLERANCES.solve  # nd arc; the arc given to a base the file leaves out
_ZERO_WIDTH = 1e-9  # nd arc; a window this narrow covers nothing
#: nd arc; a run's end point this far from its neighbour landed on the other surface
_END_JUMP = 0.25


#: How close the two samples either side of a change of partitions are, metres: near
#: enough that no mesh row lies between them (the solve tolerance, taken as metres).
_EVENT_SIDE = DEFAULT_TOLERANCES.solve


@contextmanager
def _cuts_kept(geo) -> Iterator[None]:
    """Keep every section cut on ``geo`` while its layers are placed, and only as many as before afterwards.

    Each layer goes over nearly the same span positions in turn, so where they are more than the cache holds, each is cut
    again for each layer.
    """
    size = getattr(geo, "_section_cache_size", None)
    if size is None:
        yield
        return
    geo._section_cache_size = sys.maxsize
    try:
        yield
    finally:
        geo._section_cache_size = size
        while len(geo._section_cache) > size:
            geo._section_cache.popitem(last=False)


def _hosts(geo, z: float) -> frozenset[str]:
    """The loop and web partitions of the section at ``z``."""
    graph = geo.section_at(float(z)).shell_graph()
    return frozenset(str(r.name) for r in (*graph.loop, *graph.webs))


#: Probes of the section's partitions along the span, at least (BG-141).
_PROBES = 400


def _partition_changes(geo, samples: Sequence[float]) -> list[tuple[float, float]]:
    """Each change of the section's partitions between consecutive ``samples``, as ``(a, b)``.

    ``a`` has the partitions inboard of the change and ``b`` those outboard, at most
    ``_EVENT_SIDE`` apart: each interval whose ends differ is halved until it is that
    short. A partition can go and come back between two samples with the same
    partitions (a sliver bay where a cap edge runs along a web foot), so each
    interval is first probed at most ``span / _PROBES`` apart (BG-141); a change that
    comes and goes between two probes is still not seen.
    """
    zs = sorted(set(float(z) for z in samples))
    if len(zs) >= 2:
        pitch = (zs[-1] - zs[0]) / _PROBES
        probes = [float(z) for a, b in zip(zs, zs[1:]) if b - a > pitch
                  for z in np.linspace(a, b, int(np.ceil((b - a) / pitch)) + 1)[1:-1]]
        zs = sorted(set(zs) | set(probes))
    known = {z: _hosts(geo, z) for z in zs}
    out: list[tuple[float, float]] = []

    def split(a: float, b: float) -> None:
        if known[a] == known[b]:
            return
        if b - a <= _EVENT_SIDE:
            out.append((a, b))
            return
        m = 0.5 * (a + b)
        known[m] = _hosts(geo, m)
        split(a, m)
        split(m, b)

    for a, b in zip(zs, zs[1:]):
        split(a, b)
    return out


def _span_samples(geo, base: Sequence[float]) -> tuple[list[float], dict[float, float]]:
    """``base`` and the topology events, with a sample either side of each change of partitions.

    A partition appears or goes where a web starts or stops or a cap edge crosses a
    web foot, often between two of the blade's stations. A layer's table on a host
    ends at the host's last sample, so without a sample next to the change the
    elements between that sample and the change have no layer (BG-132). The inboard
    sample of a change is recorded at the outboard one (the second map): a host's
    table ends there, and the mesh row there, which has the partitions outboard of
    the change, starts the elements of the new partitions. The topology events
    (``mesh_stations``' anchors, a web's birth or end) are samples, and a change at
    one is recorded on its mesh row: where a web's authored span ends, that is the
    inboard sample, so there the outboard one is recorded at it (BG-143).
    """
    z_lo, z_hi = float(geo.stations[0].z), float(geo.stations[-1].z)
    inside = [float(z) for z in (*base, *anchor_stations(geo, defining=False)) if z_lo <= z <= z_hi]
    out = list(inside)
    at: dict[float, float] = {}
    rows = {round(float(z), 9) for z in anchor_stations(geo, defining=False)}
    for a, b in _partition_changes(geo, inside):
        out.extend((a, b))
        if round(a, 9) in rows:
            at[round(b, 9)] = a
        else:
            at[round(a, 9)] = b
    return out, at


def _recorded(run: list[tuple[float, float, float, float]],
              at: Mapping[float, float]) -> list[tuple[float, float, float, float]]:
    """A host's run with each sample beside a change of partitions recorded at the change.

    Where the host is on both sides of the change, both samples stay at their own
    places, the two sides a solve tolerance apart: the host's extent can change there
    (a web that ends gives its bay to the panel beside it), so a layer's window on it
    jumps. Recording only the inboard sample at the change interpolated the inboard
    window out to the next sample, and spread a layer over the grown host (BG-212).
    That offset stays inside the layer's laws: its span ends, which are mesh rows
    with ``mesh_lines="span"``, are each recorded at the change (:func:`_run_ends`),
    so a run that starts or ends there gives one mesh row, not two a tolerance apart.
    """
    out: list[tuple[float, float, float, float]] = []
    own: list[float] = []  # each kept row's own sample
    for row in run:
        z = at.get(round(row[0], 9), row[0])
        if out and z <= out[-1][0]:
            # the host is on both sides of the change: each sample at its own place
            out[-1] = (own[-1], *out[-1][1:])
            z = row[0]
            if z <= out[-1][0]:
                continue
        out.append((z, *row[1:]))
        own.append(row[0])
    return out


def _run_ends(run: list[tuple[float, float, float, float]],
              at: Mapping[float, float]) -> tuple[float, float]:
    """A recorded run's span ends, each sample beside a change of partitions at the change."""
    return (at.get(round(run[0][0], 9), run[0][0]), at.get(round(run[-1][0], 9), run[-1][0]))


def _layer_on_section(geo, z: float, s0: float, s1: float, web: bool, wraps: bool, arc_convention: str,
                      beside: Mapping[str, tuple[float, float]] | None = None) -> dict[str, tuple[float, float]]:
    """``{partition: (t0, t1)}`` a layer of the arc window ``[s0, s1]`` covers at ``z``.

    ``beside`` is given at a row where the layer's thickness is zero: the windows at the sample
    beside it. A layer often closes to no width, or leaves a partition, at that very row, and its
    window there is then the narrowest one, at the partition's point nearest to the arc window; without
    it the layer would stop at the sample beside.
    """
    keep = beside or {}
    if web:
        if beside is None:
            return _web_on_section(geo, z, s0, s1, arc_convention)
        there = _hosts(geo, z)
        return {host: window for host, window in keep.items() if host in there}
    if abs(s1 - s0) <= _ZERO_WIDTH or (s0 > s1 and not wraps):
        # a closed window places nothing (it is not a whole-loop wrap)
        middle = 0.5 * (s0 + s1)
        return _windows_on_loop(geo, z, middle, middle, arc_convention, keep) if keep else {}
    if s0 < s1:
        return _windows_on_loop(geo, z, s0, s1, arc_convention, keep)
    out: dict[str, tuple[float, float]] = {}
    for a, b in ((s0, 1.0), (0.0, s1)):
        if b - a <= _ZERO_WIDTH and not keep:
            continue  # a wrap that starts at arc 1 or ends at arc 0 has no piece there (BG-131)
        for host, (t0, t1) in _windows_on_loop(geo, z, a, b, arc_convention, keep).items():
            if host not in out:
                out[host] = (t0, t1)
            elif host == CLOSURE_NAME:   # both pieces of a wrap: they meet there
                out[host] = (min(t0, out[host][0]), max(t1, out[host][1]))
            else:  # the piece that covers it, or of two that do not the one nearer the sample beside
                near = sum(keep.get(host, (t0, t1)))
                out[host] = max((out[host], (t0, t1)),
                                key=lambda w: (round(w[1] - w[0], 9), -abs(w[0] + w[1] - near)))
    return out


def _piece_on_hosts(geo, piece: Sequence[tuple[float, float]], arcs: Mapping[float, tuple[float, float]], web: bool,
                    wraps: bool, arc_convention: str,
                    closings: Sequence[float] = ()) -> dict[str, list[list[tuple[float, float, float, float]]]]:
    """``{partition: runs}`` of a layer over one piece of its span, each run rows ``(z, t0, t1, thickness)``.

    Rows at consecutive samples form one run; a sample between two rows where the layer is
    absent from the partition splits them. At one of ``closings`` (:func:`_closings`) the layer
    has the narrowest window, on the partitions it has at the samples beside.
    """
    found = [_layer_on_section(geo, z, *arcs[z], web, wraps, arc_convention) if th > 0.0 else {} for z, th in piece]
    for i, near in ((0, 1), (len(piece) - 1, len(piece) - 2)):
        if len(piece) > 1 and piece[i][1] <= 0.0:
            z = piece[i][0]
            found[i] = _layer_on_section(geo, z, *arcs[z], web, wraps, arc_convention, found[near])
    meets = {round(z, 9) for z in closings}
    narrowed = {}
    for i, (z, th) in enumerate(piece):
        if th > 0.0 and not found[i] and round(z, 9) in meets:
            beside = {**(found[i + 1] if i + 1 < len(piece) else {}), **(found[i - 1] if i else {})}
            if beside:
                narrowed[i] = _layer_on_section(geo, z, *arcs[z], web, wraps, arc_convention, beside)
    for i, windows in narrowed.items():
        found[i] = windows
    out: dict[str, list[list[tuple[float, float, float, float]]]] = {}
    last: dict[str, int] = {}
    for i, ((z, th), windows) in enumerate(zip(piece, found)):
        for host, (t0, t1) in windows.items():
            runs = out.setdefault(host, [])
            if last.get(host) != i - 1:
                runs.append([])
            runs[-1].append((z, t0, t1, th))
            last[host] = i
    return out


def windio_layer_extents(structure: Mapping[str, Any], geo, z_of_s: np.ndarray | None = None, *,
                         zs: Sequence[float] | None = None, outer_first: bool = True,
                         arc_convention: str = "surface",
                         ) -> tuple[tuple[LayerExtent, ...], tuple[str, ...]]:
    """The layers of a windIO ``structure`` as layer extents on ``geo``'s loop and web partitions.

    Skin and cap layers go on the loop partitions their arc window covers; web
    layers cover their web's partition whole. It returns the extents and the
    names of the layers not placed (no thickness or arc window, or a web the
    file or the section does not have), as ``(extents, skipped)``.

    Parameters
    ----------
    structure:
        The blade's windIO ``structure`` block.
    geo:
        The blade the layers are placed on (its sections and outer mould line).
    z_of_s:
        ``(n, 2)`` table from the file's span grid to ``z`` (``WindIOOuterShape.z_of_s``);
        ``None`` reads the grid as ``z``.
    zs:
        Span samples; default the blade's stations. The mesh's topology events are
        added, with a sample either side of each change of the section's partitions
        (BG-132), and so are the rows of each layer's own thickness and arc tables, so a
        layer starts, stops and bends where the file says (BG-286). Its edges and its thickness are
        linear between the file's rows: a layer whose edges meet narrows to nothing where
        they do (BG-284), and one that grows from a row of zero thickness, or fades to one,
        reaches that row (BG-273). It stops with its full thickness where the table ends, at a span position given twice, and between two rows closer
        together than the thickness that comes or goes there.
    outer_first:
        windIO lists a wall's layers from the outer mould line inwards; their stack
        position is the reverse (innermost lowest).
    arc_convention:
        How the file measures ``nd_arc`` on a blunt trailing edge: ``"surface"``
        (along the two surfaces only, the default) or ``"with_base"`` (windIO 2:
        the base is part of the arc). See
        :func:`~implicit_geometry_kernel.blade.detect_arc_convention`.

    Raises
    ------
    ValueError
        For a layer that covers only part of its web (BG-290), or a table with a missing
        value (BG-306).
    """
    _refuse_missing_values(structure)
    _refuse_part_web_layers(structure)
    layers = list(structure.get("layers") or [])
    anchors = _anchors_by_name(structure)
    webs = {str(w.get("name")): w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)}
    z_lo, z_hi = float(geo.stations[0].z), float(geo.stations[-1].z)
    base, at_change = _span_samples(geo, [float(s.z) for s in geo.stations] if zs is None else zs)
    extents: list[LayerExtent] = []
    skipped: list[str] = []
    from_one_side: list[tuple[str, str, str, list[tuple[float, float, float]]]] = []
    n = len(layers)
    for idx, layer in enumerate(layers):
        name = str(layer.get("name", f"layer_{idx}"))
        thick = _nd_table(layer.get("thickness"))
        web = layer.get("web")
        if web:
            start, end = _web_start_end(webs[str(web)], anchors) if str(web) in webs else (None, None)
        else:
            start = resolve_nd_arc_table(layer.get("start_nd_arc"), anchors)
            end = resolve_nd_arc_table(layer.get("end_nd_arc"), anchors)
        if thick is None or start is None or end is None:
            skipped.append(name)
            continue
        zt = _grid_to_z(thick[0], z_of_s)
        # the edges bend at the rows of their own tables, and may meet between two of them
        edges = [] if web else [*_grid_to_z(start[0], z_of_s).tolist(), *_grid_to_z(end[0], z_of_s).tolist()]
        closings = [] if web else _closings(geo, z_of_s, start, end)
        samples = sorted({round(z, 9): z for z in [*base, *zt.tolist(), *edges, *closings] if z_lo <= z <= z_hi}.values())
        pieces = [[(z, th) for z in samples if (th := _thickness_at(z, *piece)) is not None]
                  for piece in _live_pieces(zt, thick[1], np.diff(thick[0]) <= 1.5 * _STEP)]
        arcs = {z: (float(np.interp(z, _grid_to_z(start[0], z_of_s), start[1])),
                    float(np.interp(z, _grid_to_z(end[0], z_of_s), end[1]))) for piece in pieces for z, _th in piece}
        # A window runs round the trailing edge (start past end) only for a layer
        # whose start is past its end all along its span. Where the start of a
        # layer that is elsewhere a plain window passes its end, the window has
        # closed: it places nothing there, not the rest of the loop (BG-130).
        wraps = not any(arcs[z][1] - arcs[z][0] > _ZERO_WIDTH for piece in pieces for z, th in piece if th > 0.0)
        per_host: dict[str, list[list[tuple[float, float, float, float]]]] = {}
        for piece in pieces:
            for host, runs in _piece_on_hosts(
                    geo, piece, arcs, bool(web), wraps, arc_convention, closings).items():
                per_host.setdefault(host, []).extend(runs)
        position = float(n - idx) if outer_first else float(idx)
        placed = False
        for host, runs in per_host.items():
            # A run whose ends are both at one change (its two samples there) has no span.
            for k, run in enumerate(r for r in (_recorded(r, at_change) for r in runs)
                                    if len(r) >= 2 and _run_ends(r, at_change)[0] < _run_ends(r, at_change)[1]):
                z = [r[0] for r in run]
                extents.append(LayerExtent(
                    f"{name}@{host}" + (f"#{k}" if k else ""), host,
                    (_law(z, [r[1] for r in run]), _law(z, [r[2] for r in run])),
                    _law(z, [r[3] for r in run]), _run_ends(run, at_change), position=position, layer=name))
                placed = True
                if not web:
                    first = np.interp(z, _grid_to_z(start[0], z_of_s), start[1]) <= 0.0
                    last = np.interp(z, _grid_to_z(end[0], z_of_s), end[1]) >= 1.0
                    for side, here in (("suction", first & ~last), ("pressure", last & ~first)):
                        if here.any():
                            from_one_side.append((name, side, host, [(r[0], r[1], r[2] if yes else r[1])
                                                                     for r, yes in zip(run, here)]))
        if not placed:
            skipped.append(name)
    if from_one_side and events_captured():
        _note_strips_on_base(geo, from_one_side, arc_convention)
    return tuple(extents), tuple(skipped)


__all__ = ["windio_layer_extents"]
