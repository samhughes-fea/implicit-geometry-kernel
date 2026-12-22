"""Fibre angles of layers on a shell mesh: the fibre rules of decision 0051, evaluated.

A layer extent may carry a fibre rule (``LayerExtent.fibre``). Here each rule is
evaluated on the elements its extent covers, and the angle is reported in radians,
counter-clockwise about the element normal ``e3`` from ``e1`` of the element's
laminate frame E (:func:`~implicit_geometry_kernel.mesh.shell.frames.element_axes`,
decision 0046), in ``(-pi/2, pi/2]``. Geometry only: the rule says how a fibre runs
on the surface, never which ply it is.

``mesh`` does not import ``structure``: rules are read by their ``kind``. This module
imports neither ``fields`` nor ``frames`` (``fields`` calls it): the caller hands in the
element normals, and ``e1`` is :func:`~implicit_geometry_kernel.mesh.shell.frames.element_axes`'
default axis, the blade's reference axis tangent at the element's ``z`` (decision 0044; ``+z`` on
a straight axis), projected onto each element, which is E's ``e1`` on the skin and webs that
layer extents cover (``tests/test_fibre_rules.py`` checks the two agree).
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL

#: Fraction of a projected vector's length below which it is normal to an element (the
#: ``solve`` class, as ``BladeField.reference_frame`` uses for the axis tangent).
_NORMAL_TOL = _TOL.solve
#: Round-off slack on span positions (m) and patch parameters.
_Z, _T = _TOL.coincident, _TOL.parameter


def _wrap(a: Any) -> Any:
    """Angles into ``(-pi/2, pi/2]``: a fibre and its reverse are one direction."""
    return -((-np.asarray(a, float) + 0.5 * np.pi) % np.pi - 0.5 * np.pi)


class _Axes:
    """``e1`` and ``e3`` of E on the elements extents cover (skin and webs).

    ``e1`` is the blade's reference axis tangent at the element's ``z`` projected onto
    the element (decision 0044), as ``element_axes`` gives it.
    """

    def __init__(self, normals: np.ndarray, tangents: np.ndarray) -> None:
        e3 = np.asarray(normals, float)
        d3 = np.asarray(tangents, float)
        p = d3 - np.einsum("ij,ij->i", d3, e3)[:, None] * e3
        size = np.linalg.norm(p, axis=1)
        self.e3 = e3
        self.e1 = np.divide(p, size[:, None], out=np.full_like(p, np.nan), where=size[:, None] > _NORMAL_TOL)

    def from_direction(self, i: int, direction: np.ndarray) -> float:
        """Angle (rad) about ``e3`` from element ``i``'s ``e1`` to ``direction`` projected onto the element."""
        e1, e3 = self.e1[i], self.e3[i]
        p = direction - float(direction @ e3) * e3
        return float(np.arctan2(float(np.cross(e1, p) @ e3), float(e1 @ p)))


def _along_direction(rule: Any, axes: Any, elements: Sequence[int], name: str) -> dict[int, float]:
    d = np.asarray(rule.direction, float)
    out: dict[int, float] = {}
    for i in elements:
        e1, e3 = axes.e1[i], axes.e3[i]
        if not np.all(np.isfinite(e1)):
            raise ValueError(f"layer extent {name!r}: element {i} is normal to the reference axis, so E has no e1")
        p = d - float(d @ e3) * e3
        if float(np.linalg.norm(p)) <= _NORMAL_TOL * float(np.linalg.norm(d)):
            raise ValueError(f"layer extent {name!r}: the fibre direction {tuple(d)} is normal to element {i}")
        e2 = np.cross(e3, e1)
        out[i] = float(_wrap(np.arctan2(float(p @ e2), float(p @ e1)) + rule.offset))
    return out


def _host_stations(mesh, host: str) -> np.ndarray:
    nodes = np.asarray(mesh.nodes, float)
    zs = [nodes[list(conn), 2] for conn, part in zip(mesh.elements, mesh.partition) if part == host]
    lo, hi = float(min(z.min() for z in zs)), float(max(z.max() for z in zs))
    st = np.asarray(sorted(set(float(s) for s in mesh.stations)), float)
    return st[(st >= lo - _Z) & (st <= hi + _Z)]


def _tangents(geo: Any, z: Any) -> np.ndarray:
    """The reference axis tangent at each ``z``, ``(n, 3)``: the reference axis of E (decision 0044)."""
    from implicit_geometry_kernel.blade.reference_axis import reference_axis

    zq = np.atleast_1d(np.asarray(z, float)).ravel()
    return np.asarray(reference_axis(geo).tangent(list(zq)), float).reshape(zq.size, 3)


def _path_to(patch: Any, t0: float, z0: float, angle_deg: float, z_end: float, axis: np.ndarray) -> Any:
    """The geodesic from ``(t0, z0)``, integrated until it passes ``z_end`` or leaves the patch."""
    from implicit_geometry_kernel.blade.fibre_paths import geodesic_path

    length = 1.5 * abs(z_end - z0) / abs(np.cos(np.radians(angle_deg)))  # |angle| <= 80 degrees (GeodesicFrom)
    while True:
        path = geodesic_path(patch, t0, z0, angle_deg, axis=tuple(float(v) for v in axis), max_length=length)
        reached = path.z[-1] >= z_end if z_end > z0 else path.z[-1] <= z_end
        if reached or path.s[-1] < 0.5 * length:  # passed z_end, or stopped at the patch edge
            return path
        length *= 2.0


def _tow(patch: Any, t0: float, z0: float, angle: float, z_lo: float, z_hi: float,
         axis: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """One tow through ``(t0, z0)`` at ``angle`` (rad, about the patch normal): ``(z, t, angle)`` by increasing ``z``."""
    parts = []
    if z_hi > z0:
        f = _path_to(patch, t0, z0, float(np.degrees(angle)), z_hi, axis)
        parts.append((f.z, f.t, f.angle))
    if z_lo < z0:
        b = _path_to(patch, t0, z0, float(np.degrees(angle)) + 180.0, z_lo, axis)
        parts.insert(0, (b.z[::-1], b.t[::-1], b.angle[::-1]))
    if not parts:
        return np.array([z0]), np.array([t0]), np.array([angle])
    if len(parts) == 2:  # the start sample is in both
        parts[1] = tuple(a[1:] for a in parts[1])
    z = np.concatenate([p[0] for p in parts])
    t = np.concatenate([p[1] for p in parts])
    a = np.unwrap(_wrap(np.concatenate([p[2] for p in parts])), period=np.pi)
    if z.size > 1 and np.any(np.diff(z) <= 0.0):
        raise ValueError("a geodesic tow turns back along the span: its start angle is too far from e1 here")
    return z, t, a


def _geodesic_from(mesh, geo, extent: Any, elements: Sequence[int], t: np.ndarray, z: np.ndarray,
                   axes: Any) -> dict[int, float]:
    from implicit_geometry_kernel.blade.patch import PartitionPatch

    rule, name, host = extent.fibre, extent.name, extent.host
    zs = _host_stations(mesh, host)
    if zs.size < 2:
        raise ValueError(f"layer extent {name!r}: host {host!r} spans fewer than two stations of the mesh")
    patch = PartitionPatch(geo, host, [float(v) for v in zs], sampling="flag")
    if rule.z0 is not None:
        z0 = rule.z0
    elif extent.z_range is not None:
        z0 = float(extent.z_range[0])
    else:
        z0 = float(zs[0])
    if zs[0] - _Z <= z0 <= zs[-1] + _Z:
        z0 = float(np.clip(z0, zs[0], zs[-1]))  # round-off at an end station
    if not zs[0] <= z0 <= zs[-1]:
        raise ValueError(f"layer extent {name!r}: start station z0={z0:g} is outside host {host!r} "
                         f"({zs[0]:g} to {zs[-1]:g})")
    # the patch's normal x_t x x_z against the mesh's e3: angles about e3 are angles about +-n
    i_ref = int(elements[0])
    d = patch.derivatives(float(t[i_ref]), float(z[i_ref]))
    sense = 1.0 if float(np.cross(d["x_t"], d["x_z"]) @ axes.e3[i_ref]) >= 0.0 else -1.0
    zel = z[list(elements)]
    z_lo, z_hi = float(zel.min()), float(zel.max())
    # the tows start at the rule's angle from E's e1 at z0, the axis tangent there (decision 0044); a tow's
    # angle is then measured from that one direction, and each element turns it to its own e1
    d3_0 = _tangents(geo, [z0])[0]
    tows = [_tow(patch, float(ts), z0, sense * rule.angle, z_lo, z_hi, d3_0)
            for ts in np.linspace(0.0, 1.0, rule.n_tows)]
    out: dict[int, float] = {}
    missed: list[int] = []
    for i in elements:
        zi, ti = float(z[i]), float(t[i])
        at = [(float(np.interp(zi, tz, tt)), float(np.interp(zi, tz, ta))) for tz, tt, ta in tows
              if tz[0] - _Z <= zi <= tz[-1] + _Z]
        if len(at) < 2:
            missed.append(i)
            continue
        tk = np.array([p[0] for p in at])
        ak = np.array([p[1] for p in at])
        if np.any(np.diff(tk) <= 0.0):
            raise ValueError(f"layer extent {name!r}: its geodesic tows cross at z={zi:g}; start them nearer the "
                             "region or narrow the window")
        if not tk[0] - _T <= ti <= tk[-1] + _T:
            missed.append(i)
            continue
        out[i] = float(_wrap(sense * np.interp(ti, tk, ak) + axes.from_direction(i, d3_0)))
    if missed:
        raise ValueError(f"layer extent {name!r}: {len(missed)} of its {len(elements)} elements lie outside the band "
                         f"its geodesic tows sweep across host {host!r} from z0={z0:g} (first: element "
                         f"{missed[0]}); tows do not yet cross into the next partition, so keep the extent inside "
                         "the band (decision 0051)")
    return out


def layer_angles(mesh, geo, sources: Sequence[Sequence[Any]], t: np.ndarray, z: np.ndarray,
                 normals: np.ndarray) -> tuple[tuple[float, ...], ...]:
    """Each element's layer angles from the fibre rules of the extents that cover it.

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    geo : BladeGeometry
        The blade the mesh was built from.
    sources : collections.abc.Sequence
        Per element, the layer extents that cover it, innermost first (aligned with
        its layer keys).
    t, z : numpy.ndarray
        Each element centroid's ``(t, z)`` on its partition (``element_tz``).
    normals : numpy.ndarray
        ``(n_elements, 3)`` unit element normals (``element_normals``).

    Returns
    -------
    tuple of tuple of float
        Per element, one angle (rad) per covering extent, about ``e3`` from E's
        ``e1``; NaN for an extent with no rule.
    """
    jobs: dict[str, tuple[Any, list[int]]] = {}
    for i, src in enumerate(sources):
        for e in src:
            if getattr(e, "fibre", None) is not None:
                jobs.setdefault(e.name, (e, []))[1].append(i)
    values: dict[tuple[int, str], float] = {}
    if jobs:
        axes = _Axes(normals, _tangents(geo, z))
        for name, (e, els) in jobs.items():
            kind = getattr(e.fibre, "kind", None)
            if kind == "along_direction":
                got = _along_direction(e.fibre, axes, els, name)
            elif kind == "geodesic_from":
                got = _geodesic_from(mesh, geo, e, els, t, z, axes)
            else:
                raise TypeError(f"layer extent {name!r}: unknown fibre rule {type(e.fibre).__name__}")
            values.update(((i, name), a) for i, a in got.items())
    return tuple(tuple(values.get((i, e.name), float("nan")) for e in src) for i, src in enumerate(sources))


__all__ = ["layer_angles"]
