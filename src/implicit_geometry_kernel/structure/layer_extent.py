"""Layer extents: named layers that stack on a band of one partition (decision 0028 amending 0016).

A :class:`LayerExtent` is where one named layer lies on the blade: a window in a
host partition's normalised arc length ``t`` and, optionally, a span window in
``z``, with a thickness in metres and a stack position. Unlike a
:class:`~implicit_geometry_kernel.structure.SubPartition`, layer extents on one
host may overlap: where several cover a point they stack, ordered by
``position`` (lowest innermost), and the element's laminate is that ordered
list of layer keys and thicknesses.

Geometry only (decision 0001): the kernel places the layer and reports its key
and thickness. Which ply or material the key names, and the rules that decided
where it starts and stops, belong to the caller.

This module sits in ``structure`` and imports nothing above it.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, Sequence, Tuple, overload

import numpy as np
from numpy.typing import ArrayLike

from implicit_geometry_kernel.structure.fibre_rule import FibreRule, check_fibre_rule
from implicit_geometry_kernel.structure.laws import SpanLaw, ThicknessField
from implicit_geometry_kernel.structure.subpartition import Inset, SubPartition

#: How a layer extent's edges reach the partition mesher (decision 0031).
#: ``"all"``: a mesh line on each ``t`` edge and a station at each span end.
#: ``"span"``: the stations only; an element a ``t`` edge crosses carries the
#: layer at the fraction of its width the extent covers.
MESH_LINES = ("all", "span")


@dataclass(frozen=True)
class LayerExtent:
    """One named layer on a band of one host partition.

    Attributes
    ----------
    name:
        Unique name of the extent.
    host:
        Name of the shell-graph run it lies on (a loop partition or a web).
    t_range:
        ``(t0, t1)`` in the host's normalised arc length, as on
        :class:`~implicit_geometry_kernel.structure.SubPartition`; either end
        may be a :class:`SpanLaw` of ``z`` (a staggered or tapering edge) or
        an :class:`~implicit_geometry_kernel.structure.Inset` in metres from a
        host edge or a reference ``t`` (a ply stepped a fixed distance in from
        a cap edge, decision 0031).
    thickness:
        Metres: a number, a :class:`SpanLaw` of ``z`` or a
        :class:`ThicknessField` of ``(t, z)``.
    z_range:
        ``(z0, z1)`` span window in metres, or ``None`` for wherever the host
        exists. Each end inside the blade is a mesh station (a drop station).
    position:
        Stack position; lower is further inside. Ties keep the order given.
    layer:
        The layer key reported on the mesh. Defaults to ``name``; several
        extents may share a key (one ply cut into bands on several hosts).
    mesh_lines:
        ``"all"`` (default): each ``t`` edge is a mesh line and each span end a
        station, so no element straddles the extent. An edge within a tenth of
        the element size of another mesh line stands on that line, and an element
        it then crosses carries the layer at the share it covers, as ``"span"``
        does (``SkeletonLine.offset`` has the distance). ``"span"``: only the span
        ends are stations; an element that a ``t`` edge crosses carries the
        layer at the share of its width the extent covers (decision 0031), so
        a stagger of many plies does not put a mesh line at every ply edge.
    fibre:
        How the layer's fibre is laid on the surface: a
        :class:`~implicit_geometry_kernel.structure.AlongDirection` or
        :class:`~implicit_geometry_kernel.structure.GeodesicFrom` rule, which the
        mesh evaluates into an angle per covered element (decision 0051), or
        ``None`` (default): no rule, and the kernel reports no angle for the layer.
    """

    name: str
    host: str
    t_range: Tuple[float | SpanLaw, float | SpanLaw]
    thickness: float | SpanLaw | ThicknessField
    z_range: Tuple[float, float] | None = None
    position: float = 0.0
    layer: str = ""
    mesh_lines: str = "all"
    fibre: FibreRule | None = None

    def __post_init__(self) -> None:
        if self.mesh_lines not in MESH_LINES:
            raise ValueError(f"layer extent {self.name!r}: mesh_lines must be one of {MESH_LINES}, got {self.mesh_lines!r}")
        check_fibre_rule(self.fibre, f"layer extent {self.name!r}")
        band = SubPartition(self.name, self.host, self.t_range, self.thickness, self.z_range,
                            kind="layer_extent", layers=(self.layer or self.name,))
        object.__setattr__(self, "t_range", band.t_range)
        object.__setattr__(self, "z_range", band.z_range)
        object.__setattr__(self, "position", float(self.position))
        if not self.layer:
            object.__setattr__(self, "layer", self.name)
        object.__setattr__(self, "_band", band)

    @property
    def band(self) -> SubPartition:
        """The extent as a sub-partition band (its mesh lines and window tests)."""
        return self._band  # type: ignore[attr-defined, no-any-return]

    @property
    def varies_in_t(self) -> bool:
        """True when an end of ``t_range`` follows ``z`` (a span law or an inset)."""
        return self.band.varies_in_t

    @property
    def has_insets(self) -> bool:
        """True when an end of ``t_range`` is an :class:`Inset` not yet resolved."""
        return self.band.has_insets

    def t_window(self, z: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
        """``(t0, t1)`` at span ``z``; see :meth:`SubPartition.t_window`.

        Parameters
        ----------
        z : float or array_like
            Span positions in metres.

        Returns
        -------
        tuple of numpy.ndarray
            ``(t0, t1)``.
        """
        return self.band.t_window(z)

    def contains(self, t: ArrayLike, z: ArrayLike) -> np.ndarray:
        """True where ``(t, z)`` lies in the extent (edges included).

        Parameters
        ----------
        t, z : array_like
            Position across the host in ``[0, 1]`` and span in metres, broadcast
            together.

        Returns
        -------
        numpy.ndarray
            Boolean, broadcast shape.
        """
        return self.band.contains(t, z)

    def thickness_at(self, t: ArrayLike, z: ArrayLike) -> np.ndarray:
        """Layer thickness in metres at ``(t, z)``.

        Parameters
        ----------
        t, z : array_like
            Position across the host in ``[0, 1]`` and span in metres, broadcast
            together.

        Returns
        -------
        numpy.ndarray
            Thickness in metres, broadcast shape.
        """
        return self.band.thickness_at(t, z)


def check_layer_extents(extents: Sequence[LayerExtent]) -> list[str]:
    """Problems with a set of layer extents: duplicate names, and one key twice in one stack.

    Overlap is allowed (layers stack); the same ``layer`` key overlapping itself
    on one host is not, since a point would carry that layer twice. Extents
    with :class:`Inset` ends are checked once resolved (``blade.resolve_insets``).

    Parameters
    ----------
    extents : collections.abc.Sequence of LayerExtent
        The extents.

    Returns
    -------
    list of str
        One message per problem; empty when consistent.
    """
    out: list[str] = []
    seen: set = set()
    for e in extents:
        if e.name in seen:
            out.append(f"duplicate layer extent name {e.name!r}")
        seen.add(e.name)
    items = list(extents)
    for i, a in enumerate(items):
        for b in items[i + 1:]:
            if a.layer == b.layer and a.band.overlaps(b.band):
                out.append(f"layer {a.layer!r} overlaps itself on {a.host!r} ({a.name!r}, {b.name!r})")
    return out


@dataclass(frozen=True)
class DropStation:
    """A span position where layer extents start or stop, with their layer keys.

    ``started`` and ``stopped`` are the layer keys (``LayerExtent.layer``) of the
    extents whose span window starts or ends at ``z``, sorted, each once. A key cut
    into bands on several hosts is listed when any of its bands starts or stops there.
    The keys are the ply book's, unchanged; which ply drops where stays its own.
    """

    z: float
    started: Tuple[str, ...]
    stopped: Tuple[str, ...]


@overload
def drop_stations(extents: Sequence[LayerExtent], z_min: float = ..., z_max: float = ...,
                  *, keys: Literal[False] = ...) -> tuple[float, ...]: ...


@overload
def drop_stations(extents: Sequence[LayerExtent], z_min: float = ..., z_max: float = ...,
                  *, keys: Literal[True]) -> tuple[DropStation, ...]: ...


def drop_stations(extents: Sequence[LayerExtent], z_min: float = -np.inf, z_max: float = np.inf,
                  *, keys: bool = False) -> tuple[float, ...] | tuple[DropStation, ...]:
    """Sorted span positions where a layer extent starts or stops, strictly inside ``(z_min, z_max)``.

    These are the mesh stations the partition mesher adds for the extents, and
    the stations a beam model needs nodes at so its stiffness steps there. With
    ``keys=True`` each station is a :class:`DropStation` carrying the layer keys
    that start and stop there (the ply book's drop keys).

    Parameters
    ----------
    extents : collections.abc.Sequence of LayerExtent
        The extents.
    z_min, z_max : float, optional
        Open span range (default unbounded).
    keys : bool, optional
        Return :class:`DropStation` records instead of positions (default False).

    Returns
    -------
    tuple
        Span positions in metres, or :class:`DropStation` records.
    """
    zs = {round(float(z), 9): float(z) for e in extents for z in (e.z_range or ())
          if z_min + 1e-9 < float(z) < z_max - 1e-9}
    if not keys:
        return tuple(sorted(zs.values()))
    out = []
    for r, z in sorted(zs.items()):
        started = {e.layer for e in extents if e.z_range is not None and round(float(e.z_range[0]), 9) == r}
        stopped = {e.layer for e in extents if e.z_range is not None and round(float(e.z_range[1]), 9) == r}
        out.append(DropStation(z, tuple(sorted(started)), tuple(sorted(stopped))))
    return tuple(out)


__all__ = ["MESH_LINES", "DropStation", "Inset", "LayerExtent", "check_layer_extents", "drop_stations"]
