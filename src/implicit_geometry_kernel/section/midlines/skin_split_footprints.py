"""Split host skins at cap-footprint ends (loop-run uniqueness)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from implicit_geometry_kernel._numeric import feet_where_it_stops
from implicit_geometry_kernel.contract import ShellMidlineStrip, StripBond
from implicit_geometry_kernel.section.curves import open_polyline_prefix_lengths
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL


def split_skin_at_cap_footprints(
    strips: tuple[ShellMidlineStrip, ...],
    *,
    merge_s_tol_m: float | None = None,
) -> tuple[ShellMidlineStrip, ...]:
    """Split host skins at cap-footprint ends so loop run names stay unique.

    Web splits already isolate LE / bay / TE. A cap sitting *inside* a panel
    (one-web root/tip) would otherwise colour ``skin → cap → skin`` with the
    same wall label twice. Extra cuts are merged when they coincide with web
    feet (two-web 2D-F is a no-op).
    """
    from implicit_geometry_kernel.section.assembly.members import wall_cell_face
    from implicit_geometry_kernel.section.junctions.cap_skin_bonds import _chain
    from implicit_geometry_kernel.section.midlines.cap_skin_ray_resample import (
        _surface_side,
    )
    from implicit_geometry_kernel.section.midlines.skin_split import (
        _MERGE_S_TOL_FRAC,
        _PRESSURE,
        _SUCTION,
        _VERTEX_AT_CUT_FRAC,
        _classify_side_arcs,
        _label_key,
        _mean_dist_to_polyline,
        _normalise_side,
        _s_on_polyline,
    )

    if not any(wall_cell_face(s.label) == "cap" and s.bonds for s in strips):
        return strips

    side_hosts: dict[str, list[tuple[int, ShellMidlineStrip]]] = {
        _SUCTION: [],
        _PRESSURE: [],
    }
    for i, s in enumerate(strips):
        if wall_cell_face(s.label) != "skin":
            continue
        side = _normalise_side(s.skin_side, label=_label_key(s.label))
        if side in side_hosts:
            side_hosts[side].append((i, s))

    webs = [s for s in strips if wall_cell_face(s.label) == "web"]
    web_lines = [(np.asarray(w.midline_twisted_pitch_axis_blade_frame, dtype=float), float(w.thickness_m)) for w in webs]
    new_skins: list[ShellMidlineStrip] = []
    side_length: dict[str, float] = {}
    for side in (_SUCTION, _PRESSURE):
        hosts = side_hosts[side]
        if not hosts:
            continue
        try:
            chain = _chain(hosts)
        except ValueError as exc:
            from implicit_geometry_kernel.provenance import emit_event
            emit_event("fallback", "section.midlines.skin_split_footprints", "the footprint chain failed, so the skins are kept unsplit", error=str(exc))
            new_skins.extend(s for _i, s in hosts)
            continue
        chunks = [np.asarray(arc.oriented, dtype=float) for arc in chain]
        pts = np.vstack([chunks[0]] + [p[1:] for p in chunks[1:]])
        L = float(open_polyline_prefix_lengths(pts)[-1]) if pts.shape[0] > 1 else 0.0
        side_length[side] = L
        tol = (
            float(merge_s_tol_m)
            if merge_s_tol_m is not None
            else _MERGE_S_TOL_FRAC * max(L, 1e-12)
        )
        joints: list[float] = []
        acc = 0.0
        for piece in chunks[:-1]:
            acc += float(open_polyline_prefix_lengths(piece)[-1])
            joints.append(acc)
        panels = [0.0] + joints + [L]
        extra: list[float] = []
        for st in strips:
            if wall_cell_face(st.label) != "cap":
                continue
            if _surface_side(st.surface) != _surface_side(side):
                continue
            st_line = np.asarray(st.midline_twisted_pitch_axis_blade_frame, dtype=float)
            for bond in st.bonds:
                hp = np.asarray(bond.host_points, dtype=float)
                if hp.shape[0] < 2:
                    continue
                # a cut closer than this to a panel's end would leave a sliver of skin
                floor = max(tol, 1e-3)
                min_remnant = max(floor, 0.01 * max(L, 1e-12))
                feet = feet_where_it_stops(st_line, np.asarray(bond.points, dtype=float), hp, web_lines)
                s_lo, s_hi = sorted(
                    _s_on_polyline(hp[e] if foot is None else foot, pts) for e, foot in zip((0, -1), feet)
                )
                # but a piece of cap is dropped only if it lies in the corner of a
                # junction: shorter than the skin is thick, or than half the nearest web,
                # so it ends inside that web. A cap that runs on past a web's face is
                # still cap there (BG-207), where any piece shorter than the sliver
                # window was given to the skin beyond the foot.
                if (s_hi - s_lo) < max(floor, float(hosts[0][1].thickness_m), _half_web_near(webs, hp)):
                    continue
                overlap = []
                for k in range(len(panels) - 1):
                    s0, s1 = float(panels[k]), float(panels[k + 1])
                    lo, hi = max(s_lo, s0), min(s_hi, s1)
                    if hi - lo > 0.0:
                        overlap.append((hi - lo, k, s0, s1))
                if not overlap:
                    continue
                _span, _k, s0, s1 = max(overlap, key=lambda item: item[0])
                if s_lo > s0 + min_remnant:
                    extra.append(s_lo)
                if s_hi < s1 - min_remnant:
                    extra.append(s_hi)
        if not extra:
            new_skins.extend(s for _i, s in hosts)
            continue
        classified = _classify_side_arcs(
            side,
            pts,
            float(hosts[0][1].thickness_m),
            joints + extra,
            merge_s_tol_m=merge_s_tol_m,
        )
        new_skins.extend(classified if classified else [s for _i, s in hosts])

    if len(new_skins) < 2:
        return strips

    remapped: list[ShellMidlineStrip] = []
    for st in strips:
        if wall_cell_face(st.label) == "skin":
            continue
        if wall_cell_face(st.label) != "cap" or not st.bonds:
            remapped.append(st)
            continue
        new_bonds = []
        line = np.asarray(st.midline_twisted_pitch_axis_blade_frame, dtype=float)
        for bond in st.bonds:
            hp = np.asarray(bond.host_points, dtype=float)
            best = min(
                new_skins,
                key=lambda sk: _mean_dist_to_polyline(
                    hp, np.asarray(sk.midline_twisted_pitch_axis_blade_frame, float)
                ),
            )
            window = _VERTEX_AT_CUT_FRAC * side_length.get(_normalise_side(best.skin_side, label=_label_key(best.label)) or "", 0.0)
            kept, partners = _ending_at_the_cuts(bond, best, window)
            line = _without(line, partners, kept.points)
            new_bonds.append(replace(kept, host_label=best.label))
        remapped.append(replace(st, midline_twisted_pitch_axis_blade_frame=line, bonds=tuple(new_bonds)))
    return tuple(new_skins + remapped)


def _ending_at_the_cuts(bond: StripBond, host: ShellMidlineStrip, window: float) -> tuple[StripBond, np.ndarray]:
    """``bond`` without the skin vertices that gave way to a cut when the skin was split at the caps' ends, and their partners on the cap.

    A skin vertex within ``window`` of a cut is left out (BG-231), and a bond that names it would point at
    nothing. An end of the bond moves onto the cut: a cap that ends a hair short of a web's foot (BG-313).
    A pair between the ends goes with its vertex: a cap that ends a hair past a vertex of the skin has its
    own pair on the cut (BG-325). Its partner on the cap goes too, so consecutive pairs stay consecutive
    vertices of both strips; the cap moves by less than ``window`` times the sine of its turn there. Those are the only two places a vertex has in a bond. A vertex missing
    farther from both cuts was not left out by the split, and stays named, so the section is refused.
    """
    on_host = np.array(bond.host_points, dtype=float)
    skin = np.asarray(host.midline_twisted_pitch_axis_blade_frame, dtype=float)
    cuts = skin[[0, -1]]
    gaps = np.linalg.norm(cuts[None] - on_host[:, None], axis=2)
    gone = np.linalg.norm(skin[None] - on_host[:, None], axis=2).min(axis=1) > _TOL.coincident
    gone &= gaps.min(axis=1) <= window + _TOL.coincident
    for row in (0, -1):
        if gone[row]:
            on_host[row] = cuts[int(gaps[row].argmin())]
    ends = on_host[[0, -1]]
    gone |= np.linalg.norm(ends[None] - on_host[:, None], axis=2).min(axis=1) <= _TOL.coincident   # one pair per vertex
    gone[[0, -1]] = False
    points = np.asarray(bond.points, dtype=float)
    return replace(bond, points=points[~gone], host_points=on_host[~gone]), points[gone]


def _without(line: np.ndarray, points: np.ndarray, kept: np.ndarray) -> np.ndarray:
    """``line`` without its vertices at ``points``; the vertices at ``kept`` stay, however near."""
    for point in points:
        off = np.linalg.norm(line - point, axis=1)
        off[[int(np.linalg.norm(line - p, axis=1).argmin()) for p in kept]] = np.inf
        line = np.delete(line, int(off.argmin()), axis=0)
    return line


def _half_web_near(webs: list[ShellMidlineStrip], piece: np.ndarray) -> float:
    """Half the thickness of the web whose foot is nearest either end of ``piece``, or 0."""
    best, half = float("inf"), 0.0
    for web in webs:
        mid = np.asarray(web.midline_twisted_pitch_axis_blade_frame, dtype=float)
        if mid.shape[0] < 2:
            continue
        d = min(float(np.linalg.norm(f - e)) for f in (mid[0], mid[-1]) for e in (piece[0], piece[-1]))
        if d < best:
            best, half = d, 0.5 * float(web.thickness_m)
    return half


__all__ = ["split_skin_at_cap_footprints"]
