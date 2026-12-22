"""Sub-partitions at web feet: bond flanges, web feet and wedges (decision 0016).

:func:`foot_sub_partitions` builds :class:`~implicit_geometry_kernel.structure.SubPartition`
bands at every web (or stringer) foot of a blade, sized in metres:

``"bond_flange"``
    On the skin, ``width`` metres either side of the foot (``side="both"``) or
    on one side. The flange is the web's bonded foot lying on the skin.
``"wedge"``
    On the skin, ``width`` metres on the acute side of the joint only: the
    filler in the corner where the web leans onto the skin. Its eccentricity
    is a vector ``(normal, tangential)``, carried as data.
``"web_foot"``
    On the web itself, ``width`` metres from each foot along the web.

A width in metres is a band whose ``t`` window changes along the span as its
host's length does, so each ``t`` edge is a :class:`~implicit_geometry_kernel.structure.TableLaw`
of ``z`` through the sampled stations. Properties only: no node moves and no
second surface is built (decision 0016); the partition mesher puts a mesh line
on every band edge.

A band stops at its host's end: where the width runs past the partition the
foot lies on, the band is clipped there. Where the foot's host partition
changes name along the span (a cap that starts or ends), the band is split into
one band per host, each with the span window of its stations.
"""

from __future__ import annotations

from typing import Iterable, Sequence, Tuple

import numpy as np

from implicit_geometry_kernel.structure.laws import SpanLaw, TableLaw, ThicknessField
from implicit_geometry_kernel.structure.subpartition import SubPartition

#: Kinds :func:`foot_sub_partitions` builds, and the surface each lies on.
FOOT_BAND_KINDS = {"bond_flange": "skin", "wedge": "skin", "web_foot": "web"}
FOOT_KINDS = FOOT_BAND_KINDS  # old name; ``blade.FOOT_KINDS`` warns until 0.9.18

#: Default number of span samples for the ``t`` laws (plus the blade stations).
_N_SAMPLES = 17


def _length(points: np.ndarray) -> float:
    p = np.asarray(points, float)[:, :2]
    return float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1))) if len(p) > 1 else 0.0


def _forward_hosts(node, loop_dir: dict) -> dict:
    """``{"ahead"/"behind": (host, t, sense)}``: the loop run on each side of a foot.

    ``ahead`` is the side the loop direction runs into from the foot. ``sense``
    is +1 where the host's own ``t`` grows in that direction, -1 where it falls.
    """
    out: dict = {}
    for host, t in node.runs.items():
        if host not in loop_dir:
            continue
        rev = loop_dir[host]
        grow = -1.0 if rev else 1.0  # host t per unit of loop direction
        t = float(t)
        # The side ahead of the foot lies on this host if the host continues
        # from t in the loop direction.
        if (grow > 0 and t < 1.0 - 1e-9) or (grow < 0 and t > 1e-9):
            out.setdefault("ahead", (host, t, grow))
        if (grow > 0 and t > 1e-9) or (grow < 0 and t < 1.0 - 1e-9):
            out.setdefault("behind", (host, t, -grow))
    return out


def _sample_zs(geo, zs: Iterable[float] | None) -> list[float]:
    if zs is not None:
        return sorted({float(z) for z in zs})
    st = [float(s.z) for s in geo.stations]
    return sorted(set(st) | set(np.linspace(st[0], st[-1], _N_SAMPLES).tolist()))


def foot_sub_partitions(
    geo,
    kind: str,
    width: float,
    thickness: float | SpanLaw | ThicknessField,
    *,
    members: Sequence[str] | None = None,
    side: str = "both",
    eccentricity: Tuple[float, float] = (0.0, 0.0),
    layers: Tuple[str, ...] = (),
    zs: Iterable[float] | None = None,
) -> Tuple[SubPartition, ...]:
    """Bands of ``width`` metres at every web foot (see the module docstring).

    Parameters
    ----------
    geo:
        The blade (``BladeGeometry``).
    kind:
        ``"bond_flange"``, ``"wedge"`` or ``"web_foot"``.
    width:
        Band width in metres along the host's mid-line, per side.
    thickness, eccentricity, layers:
        As :class:`~implicit_geometry_kernel.structure.SubPartition`. A
        :class:`ThicknessField`'s ``t`` is the host's own ``t``.
    members:
        Webs or stringers to use; default every member with a foot on the skin.
    side:
        ``"both"``, ``"ahead"`` or ``"behind"`` (along the skin loop's
        direction) for a bond flange. A wedge always takes the acute side; a web
        foot ignores ``side``.
    zs:
        Span stations at which the windows are sampled (default the blade's
        stations and 17 even samples); the ``t`` edges are linear between them.
        A band covers the span from the first to the last sample where its foot
        is on that host, so pass a mesh's ``stations`` (which hold every web
        end) to make a band end exactly where its web does.

    Returns
    -------
    tuple of SubPartition
        Named ``"<kind>:<member>:<end>[:<side>][:<n>]"``, ``n`` counting the
        pieces where the host changes along the span.
    """
    from implicit_geometry_kernel.blade.skeleton import section_skeleton
    from implicit_geometry_kernel.blade.trailing_edge import BOND_NAME

    if kind not in FOOT_BAND_KINDS:
        raise ValueError(f"kind must be one of {', '.join(FOOT_BAND_KINDS)}; got {kind!r}")
    if not float(width) > 0.0:
        raise ValueError("width must be positive")
    if side not in ("both", "ahead", "behind"):
        raise ValueError(f'side must be "both", "ahead" or "behind"; got {side!r}')
    z_list = _sample_zs(geo, zs)
    # (member, end, side) -> list of (z, host, t0, t1) at each sampled station
    samples: dict = {}
    for z in z_list:
        graph = geo.section_at(z).shell_graph()
        chain = graph.closed_loop_chain() or ()
        loop_dir = {name: bool(rev) for name, _xy, rev in chain}
        runs = {r.name: r for r in (*graph.loop, *graph.webs, *graph.branches)}
        sk = section_skeleton(graph)
        for node in sk.of_class("junction"):
            if node.key[0] != "junction":
                continue
            _, member, end = node.key
            if members is not None and member not in members:
                continue
            if member == BOND_NAME:
                continue  # the bond's root is the ring's vertex, not a foot on one host
            if kind == "web_foot":
                run = runs.get(member)
                if run is None:
                    continue
                dt = float(width) / max(_length(run.points), 1e-300)
                t0, t1 = (0.0, min(dt, 1.0)) if int(end) == 0 else (max(1.0 - dt, 0.0), 1.0)
                samples.setdefault((member, int(end), None), []).append((z, member, t0, t1))
                continue
            sides = _forward_hosts(node, loop_dir)
            if kind == "wedge":
                phi = node.phi_deg
                if phi is None or abs(float(phi) - 90.0) < 1e-9:
                    continue  # a square joint has no acute side
                # phi runs from the skin tangent in the loop direction to the web:
                # under 90 degrees the acute corner is ahead of the foot.
                wanted = ["ahead" if float(phi) < 90.0 else "behind"]
            else:
                wanted = ["ahead", "behind"] if side == "both" else [side]
            for sd in wanted:
                hit = sides.get(sd)
                if hit is None:
                    continue
                host, t, sense = hit
                dt = float(width) / max(_length(runs[host].points), 1e-300)
                other = t + sense * dt
                t0, t1 = sorted((t, float(np.clip(other, 0.0, 1.0))))
                if t1 - t0 <= 1e-12:
                    continue
                key = (member, int(end), sd if kind == "bond_flange" else None)
                samples.setdefault(key, []).append((z, host, t0, t1))
    out: list[SubPartition] = []
    for (member, end, sd), rows in samples.items():
        pieces: list[list] = []
        for row in rows:
            if pieces and pieces[-1][-1][1] == row[1]:
                pieces[-1].append(row)
            else:
                pieces.append([row])
        for n, piece in enumerate(pieces):
            name = f"{kind}:{member}:{end}" + (f":{sd}" if sd else "") + (f":{n}" if len(pieces) > 1 else "")
            zz = [r[0] for r in piece]
            if len(piece) < 2:
                continue  # a piece seen at one station only has no span to cover
            t_range = (TableLaw(zz, [r[2] for r in piece]), TableLaw(zz, [r[3] for r in piece]))
            whole = zz[0] <= z_list[0] and zz[-1] >= z_list[-1]
            z_range = None if whole else (zz[0], zz[-1])
            out.append(SubPartition(
                name=name, host=piece[0][1], t_range=t_range, thickness=thickness, z_range=z_range,
                eccentricity=eccentricity, kind=kind, layers=tuple(layers),
            ))
    return tuple(out)


__all__ = ["FOOT_BAND_KINDS", "FOOT_KINDS", "foot_sub_partitions"]
