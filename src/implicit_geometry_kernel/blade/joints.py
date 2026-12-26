"""Joint angles along each web-to-skin junction (decision 0017).

A web meets the skin along a junction line that runs down the span. At each
station :func:`joint_angles` gives three angles at each web foot:

``phi_deg``
    The in-plane web-to-skin angle of the section (as on
    :class:`~implicit_geometry_kernel.blade.skeleton.SkeletonNode`): from the
    skin tangent, in the loop's own direction, to the web direction pointing
    away from the foot. 90 for a web normal to the skin in the section plane.
``dihedral_deg``
    The same angle measured in 3D, in the plane normal to the junction line:
    from the skin's direction across the junction to the web's. It is the angle
    between the two surfaces a solver sees. It equals ``phi_deg`` where the
    junction runs straight down the span, and differs where taper, sweep or a
    web that leans along the span make the junction line oblique.
``roll_deg``
    The web's roll about the span axis: the signed angle, about +z, from the
    section's chord normal to the web direction (from foot 0 to foot 1), in
    (-90, 90]. Zero for a web square to the chord; its change along the span is
    how much the web twists relative to the chord.

The surfaces come from :class:`~implicit_geometry_kernel.blade.patch.PartitionPatch`,
so tangents are analytic. Geometry only: angles in degrees.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence, Tuple

import numpy as np

from implicit_geometry_kernel.blade.skeleton import PHI_RANGE_DEG


@dataclass(frozen=True)
class JointAngles:
    """The angles of one web foot along the span.

    Attributes
    ----------
    key:
        ``("junction", member, end)``, the skeleton key of the foot (the same
        key as the mesh's :class:`~implicit_geometry_kernel.mesh.shell.SkeletonLine`).
    member:
        The web or stringer.
    end:
        0 or 1: which end of the member is the foot.
    z:
        Span stations, metres (the ``zs`` asked for).
    phi_deg, dihedral_deg, roll_deg:
        One value per station, NaN where the foot is not there or a surface
        could not be built (see the module docstring).
    """

    key: Tuple
    member: str
    end: int
    z: np.ndarray
    phi_deg: np.ndarray
    dihedral_deg: np.ndarray
    roll_deg: np.ndarray


def _unit(v: np.ndarray) -> np.ndarray | None:
    n = float(np.linalg.norm(v))
    return v / n if n > 0.0 else None


def _angle_in_plane(a: np.ndarray, b: np.ndarray, axis: np.ndarray) -> float:
    """Unsigned angle in degrees between ``a`` and ``b`` after removing their ``axis`` parts."""
    a2 = a - (a @ axis) * axis
    b2 = b - (b @ axis) * axis
    ua, ub = _unit(a2), _unit(b2)
    if ua is None or ub is None:
        return float("nan")
    return float(np.degrees(np.arccos(np.clip(ua @ ub, -1.0, 1.0))))


def _roll(web_dir: np.ndarray, chord_dir: np.ndarray) -> float:
    """Signed angle about +z from the chord normal to ``web_dir``, in (-90, 90] degrees."""
    normal = np.array([-chord_dir[1], chord_dir[0]])
    ang = float(np.degrees(np.arctan2(normal[0] * web_dir[1] - normal[1] * web_dir[0], normal @ web_dir)))
    if ang > 90.0:
        ang -= 180.0
    elif ang <= -90.0:
        ang += 180.0
    return ang


def _patch(cache: dict, geo, name: str, present: Sequence[float]):
    from implicit_geometry_kernel.blade.patch import PartitionPatch

    key = (name, tuple(present))
    if key not in cache:
        try:
            cache[key] = PartitionPatch(geo, name, present, sampling="flag") if len(present) >= 2 else None
        except ValueError as exc:
            from implicit_geometry_kernel.provenance import emit_event
            emit_event("fallback", "blade.joints", "no partition patch for this part, so its joint angles are left out", error=str(exc))
            cache[key] = None
    return cache[key]


def joint_angles(geo, zs: Iterable[float] | None = None) -> Tuple[JointAngles, ...]:
    """In-plane, dihedral and roll angles of every web foot at stations ``zs``.

    Parameters
    ----------
    geo:
        The blade (``BladeGeometry``).
    zs:
        Increasing span stations; default the blade's own stations. Pass a
        mesh's ``stations`` to line the values up with its skeleton lines.

    Returns
    -------
    tuple of JointAngles
        One per web or stringer foot on the skin, in the order first met. The
        trailing-edge bond's root (a Y junction at the ring's vertex) has none.
    """
    from implicit_geometry_kernel.blade.skeleton import section_skeleton
    from implicit_geometry_kernel.blade.trailing_edge import BOND_NAME

    z_list = [float(z) for z in (zs if zs is not None else [s.z for s in geo.stations])]
    graphs = [geo.section_at(z).shell_graph() for z in z_list]
    skeletons = [section_skeleton(g) for g in graphs]
    loop_at = [{r.name for r in g.loop} for g in graphs]
    member_at = [{r.name: r for r in (*g.webs, *g.branches)} for g in graphs]
    keys: list = []
    for sk in skeletons:
        for jn in sk.of_class("junction"):
            # the trailing-edge bond meets the ring at its vertex, between two skin
            # runs: a Y junction with no one host to measure a foot angle from
            if jn.key[0] == "junction" and jn.key[1] != BOND_NAME and jn.key not in keys:
                keys.append(jn.key)
    cache: dict = {}
    out = []
    n = len(z_list)
    for key in keys:
        _, member, end = key
        phi = np.full(n, np.nan)
        dihedral = np.full(n, np.nan)
        roll = np.full(n, np.nan)
        member_present = [z for j, z in enumerate(z_list) if member in member_at[j]]
        web_patch = _patch(cache, geo, member, member_present)
        for j, z in enumerate(z_list):
            node = skeletons[j].by_key().get(key)
            if node is None:
                continue
            if node.phi_deg is not None:
                phi[j] = node.phi_deg
            run = member_at[j][member]
            pts = np.asarray(run.points, float)[:, :2]
            web_dir = _unit(pts[-1] - pts[0])
            if web_dir is not None:
                roll[j] = _roll(web_dir, _chord_direction(geo, z))
            hosts = [(h, t) for h, t in node.runs.items() if h in loop_at[j]]
            if web_patch is None or not hosts:
                continue
            host, t_host = min(hosts, key=lambda ht: abs(ht[1] - 0.5))  # inside a run, not on its end
            host_present = [zz for jj, zz in enumerate(z_list) if host in loop_at[jj]]
            skin_patch = _patch(cache, geo, host, host_present)
            if skin_patch is None:
                continue
            w = web_patch.derivatives(float(end), z)
            s = skin_patch.derivatives(t_host, z)
            line = _unit(w["x_z"])
            inward = -w["x_t"] if end == 1 else w["x_t"]
            across = s["x_t"]
            # The skin direction in the loop's own sense: the in-plane tangent phi uses.
            tangent = _loop_tangent(graphs[j], node.point)
            if tangent is not None and float(across[:2] @ tangent) < 0.0:
                across = -across
            if line is None:
                continue
            dihedral[j] = _angle_in_plane(across, inward, line)
        out.append(JointAngles(key, str(member), int(end), np.asarray(z_list), phi, dihedral, roll))
    return tuple(out)


def _chord_direction(geo, z: float) -> np.ndarray:
    """Unit chord direction (leading to trailing edge) of the placed section at ``z``."""
    twist = float(geo.interpolate(z)[1])
    a = np.radians(float(geo._placement_twist(twist)))
    return np.array([np.cos(a), -np.sin(a)])


def _loop_tangent(graph, point: np.ndarray) -> np.ndarray | None:
    from implicit_geometry_kernel.blade.skeleton import _loop_ring, _scale, _tangent_at

    ring = _loop_ring(graph)
    if ring is None:
        return None
    return _tangent_at(ring, np.asarray(point, float), 1e-9 * _scale(graph))


def joint_issues(angles: Sequence[JointAngles], dihedral_range: Sequence[float] = PHI_RANGE_DEG) -> list[str]:
    """Web feet whose dihedral lies outside ``dihedral_range`` (degrees), as messages."""
    lo, hi = float(dihedral_range[0]), float(dihedral_range[1])
    out = []
    for a in angles:
        for z, d in zip(a.z, a.dihedral_deg):
            if np.isfinite(d) and not lo <= d <= hi:
                out.append(f"z={z:g} {a.member!r} end {a.end}: dihedral {d:.1f} deg outside [{lo:g}, {hi:g}]")
    return out


__all__ = ["JointAngles", "joint_angles", "joint_issues"]
