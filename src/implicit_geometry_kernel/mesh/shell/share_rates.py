"""How fast each element's layer shares change with the edges of the layers (R9.47).

The share :func:`~implicit_geometry_kernel.mesh.assign_layer_extents` gives an element is
the part of its ``(t, z)`` area inside the extent (R9.38). An edge that moves sweeps area
along the part of it inside the element, so the rate is a line integral over that part. It
jumps where the edge runs along a side of the element, so it is found for both directions.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from implicit_geometry_kernel.blade import LayerShareRate
from implicit_geometry_kernel.geos import signed_area
from implicit_geometry_kernel.mesh.shell.fields import (
    _covered_share, _element_shares, _host_lengths, _mesh_stations, _resolved_extents, _stack_keys, element_tz,
)
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL


class _PerMetre:
    """The change of ``t`` for a metre along an extent's host, at a span position.

    That is ``1 / L`` with ``L`` the host's length, taken as a metric edge is resolved
    (``structure.Inset``): at the mesh's stations in the extent's window that have the host,
    linear between them and constant beyond, so an edge given in metres moves by just this.
    A region that is in pieces at every one of them has their summed length (R9.43).
    """

    def __init__(self, mesh, geo) -> None:
        self.geo, self.zs = geo, tuple(float(z) for z in _mesh_stations(mesh))
        self.lengths: dict[float, tuple[dict[str, float], dict[str, float]]] = {}
        self.laws: dict[tuple, tuple[np.ndarray, np.ndarray]] = {}

    def _length(self, host: str, z: float, pieces: bool) -> float:
        key = round(z, 9)
        if key not in self.lengths:
            self.lengths[key] = _host_lengths(self.geo, z)
        whole, regions = self.lengths[key]
        return (regions if pieces else whole).get(host, 0.0)

    def __call__(self, extent, z: float, inside: float) -> float:
        """At ``z``; ``inside`` is a span position in the element, for a host at no station."""
        key = (extent.host, extent.z_range)
        if key not in self.laws:
            zs = np.asarray(self.zs)
            if extent.z_range is not None:
                a, b = extent.z_range
                ends = [v for v in (a, b) if zs[0] <= v <= zs[-1]]
                zs = np.unique([*ends, *zs[(zs > a) & (zs < b)]])
            for at, pieces in ((zs, False), (zs, True), (np.array([inside]), True)):
                lengths = np.array([self._length(extent.host, float(v), pieces) for v in at])
                there = lengths > 0.0
                if there.any():
                    self.laws[key] = (at[there], 1.0 / lengths[there])
                    break
        return float(np.interp(z, *self.laws[key]))


def _edge_rates(p: np.ndarray, start: np.ndarray, end: np.ndarray, k: int, rows: tuple[float, float] | None = None,
                zc: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """``(backward, forward)`` of the covered share of polygon ``p`` with edge ``k``'s ``t`` at its two rows.

    ``p`` holds the element's corners ``(t, z)`` in order, ``start`` and ``end`` the edges'
    ``t`` at ``rows`` (its lowest and highest ``z``), linear between. The edge is cut where it can enter
    or leave the element: at the corners' ``z`` and where it crosses a side or the other edge.
    On each piece it is inside, outside or on a side for its whole length, which its middle tells.
    """
    tol = _TOL.solve
    z0, z1 = rows if rows is not None else (float(p[:, 1].min()), float(p[:, 1].max()))
    out = np.zeros((2, 2))
    whole = abs(signed_area(p)) if len(p) >= 3 else 0.0
    own, other = (start, end) if k == 0 else (end, start)
    sign = -1.0 if k == 0 else 1.0
    width = float(np.ptp(p[:, 0]))
    if whole <= tol * max(width, tol):
        # no area: its t interval against the edges at the element's own z (its middle), as the share is
        if width <= tol:
            return out[0], out[1]
        mid = np.array([p[:, 0].min(), p[:, 0].max()])
        w = min(max((zc - z0) / (z1 - z0), 0.0), 1.0) if zc is not None and z1 > z0 else 0.5
        weights = np.array([1.0 - w, w])
        out[:] = _sides(mid, weights @ own, weights @ other, k, tol)[:, None] * sign / width * weights
        return out[0], out[1]

    def at(ends: np.ndarray, z: float) -> float:
        return float(ends[0] + (z - z0) / (z1 - z0) * (ends[1] - ends[0]))

    q = np.roll(p, -1, axis=0)
    cuts = list(p[:, 1])
    for (ta, za), (tb, zb) in zip(p, q):
        da, db = ta - at(own, za), tb - at(own, zb)
        if da * db < 0.0:
            cuts.append(za + (zb - za) * da / (da - db))
    da, db = own - other
    if da * db < 0.0:
        cuts.append(z0 + (z1 - z0) * da / (da - db))
    cuts = sorted(c for c in cuts if p[:, 1].min() <= c <= p[:, 1].max())
    for za, zb in zip(cuts[:-1], cuts[1:]):
        if zb - za <= _TOL.coincident * (z1 - z0):
            continue
        z = 0.5 * (za + zb)
        side = (p[:, 1] - z) * (q[:, 1] - z) < 0.0
        t = np.sort(p[side, 0] + (z - p[side, 1]) / (q[side, 1] - p[side, 1]) * (q[side, 0] - p[side, 0]))
        w = (z - z0) / (z1 - z0)
        out += _sides(t, at(own, z), at(other, z), k, tol)[:, None] * sign * (zb - za) / whole * np.array([1.0 - w, w])
    return out[0], out[1]


def _sides(t: np.ndarray, own: float, other: float, k: int, tol: float) -> np.ndarray:
    """Whether edge ``k`` at ``own`` sweeps the intervals ``t[0::2]`` to ``t[1::2]`` when it moves to ``-t`` and ``+t``."""
    gap = (other - own) if k == 0 else (own - other)  # the layer's width: it can open from none, not turn over
    opens, closes = gap >= -tol, gap > tol
    lo, hi = t[0::2], t[1::2]
    back = np.any((lo + tol < own) & (own <= hi + tol)) and (opens if k == 0 else closes)
    fore = np.any((lo - tol <= own) & (own < hi - tol)) and (closes if k == 0 else opens)
    return np.array([float(back), float(fore)])


def layer_share_rates(mesh, geo, extents: Sequence[Any]) -> tuple[LayerShareRate, ...]:
    """The rate of each element's layer shares with each layer edge, per metre along the host (R9.47).

    For the elements and extents of :func:`~implicit_geometry_kernel.mesh.assign_layer_extents`,
    with the mesh and the hosts held. An edge has a rate at each of the element's two span
    rows, as it may move by different amounts there. Where it runs along a mesh line, the
    element it moves into changes and the one it leaves does not, so the two directions
    differ and each element beside the line has a rate for one of them.

    The rates are those of the covered share (R9.38), without the rounding of
    ``assign_layer_extents`` to a whole layer or none; ``LayerShareRate.rounded`` marks an
    element where the two shares are not the same. For an extent with ``mesh_lines="all"``
    a mesh built again follows the edge (``mesh_follows``): use these rates or the motion of
    its nodes, never both. Where a window's end lies inside an element (R9.45), the rates are
    times the share of its span the window covers. An edge at a span end (``z_range``) moves along the span and has
    no rate here.

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    geo : BladeGeometry
        The blade the mesh was built from.
    extents : collections.abc.Sequence of LayerExtent
        The layer extents, as given to ``assign_layer_extents``.

    Returns
    -------
    tuple of LayerShareRate
        One entry per element, extent and edge whose rate is not zero both ways, in the order
        of the elements, then of their stacks.

    Raises
    ------
    ValueError
        As ``assign_layer_extents``, for extents that share a name or overlap themselves.
    """
    extents = _resolved_extents(mesh, geo, extents)
    if not extents:
        return ()
    t, z = element_tz(mesh, geo)
    per_metre = _PerMetre(mesh, geo)
    nodes = np.asarray(mesh.nodes, float)
    out = []
    for i, reaches, _straddles in _element_shares(mesh, geo, extents, t, z):
        keys = _stack_keys(reaches)
        nz = nodes[list(mesh.elements[i]), 2]
        rows = (float(nz.min()), float(nz.max()))
        # an extent hosted on a region may be on two pieces the element covers: one entry, their sum
        found: dict[tuple[str, int], tuple[Any, np.ndarray, bool, bool]] = {}
        for r in reaches:
            e, zr = r.extent, r.extent.z_range
            if len(r.nt) < 2 or r.weight <= 0.0 or (zr is not None and not zr[0] <= r.z <= zr[1]):
                continue
            at = np.clip(rows, *zr) if zr is not None else np.array(rows)  # beyond its window an edge stands as at the end
            start, end = (np.broadcast_to(np.asarray(v, float), (2,)) for v in e.t_window(at))
            follows = getattr(e, "mesh_lines", "all") == "all" and not r.on_region
            rounded = abs(r.share - r.weight * _covered_share(e, r.nt, r.nz, r.z)) > _TOL.solve
            for k in (0, 1):
                rates = r.weight * np.array(_edge_rates(np.column_stack([r.nt, r.nz]), start, end, k, rows, r.z))
                was = found.get((e.name, k))
                found[e.name, k] = (e, rates, follows, rounded) if was is None else (
                    e, was[1] + rates, was[2] and follows, was[3] or rounded)
        for (name, k), (e, rates, follows, rounded) in found.items():
            if not rates.any():
                continue
            at = np.clip(rows, *e.z_range) if e.z_range is not None else np.array(rows)
            rates = rates * [per_metre(e, zk, float(z[i])) for zk in at]
            back, fore = (tuple(float(v) for v in r) for r in rates)
            out.append(LayerShareRate(
                e.host, i, name, e.layer, keys.index(e.layer) if e.layer in keys else None, ("start", "end")[k],
                (float(at[0]), float(at[1])), back, fore, on_boundary=bool(np.abs(rates[0] - rates[1]).max() > _TOL.solve * np.abs(rates).max()),
                mesh_follows=follows, rounded=rounded))
    return tuple(out)


__all__ = ["layer_share_rates"]
