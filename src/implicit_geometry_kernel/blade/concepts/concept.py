"""``BladeConcept`` / ``SpanwiseScheme``: full-blade authoring compiled to loft kwargs."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence, Union

import numpy as np

from implicit_geometry_kernel.blade.definition import BladeDefinition
from implicit_geometry_kernel.blade.stations import PlyDrop, Station, Stringer, TipClosure, TransverseMember
from implicit_geometry_kernel.catalogue import SystemLayoutSpec, resolve_system_type
from implicit_geometry_kernel.section.layout.section_layout import SectionLayout

LayoutInput = Union[str, SectionLayout, SystemLayoutSpec]


def catalogue_ribs(stations: Sequence[Station], n_ribs: int) -> tuple[TransverseMember, ...]:
    """``n_ribs`` interior rib faces, evenly spaced between the root and the tip.

    The tip is closed by the blade's :class:`TipClosure`, which is not a rib, so
    a ``-10R`` layout has 10 ribs here plus the tip closure.
    """
    n = int(n_ribs)
    if n <= 0:
        return ()
    z0, z1 = float(stations[0].z), float(stations[-1].z)
    zs = np.linspace(z0, z1, n + 2)[1:-1]
    return tuple(TransverseMember(f"rib_{i + 1}", float(z), 0.012) for i, z in enumerate(zs))


def _n_ribs(layout: LayoutInput) -> int:
    n = getattr(layout, "n_ribs", None)
    if n is not None:
        return int(n)
    if isinstance(layout, str):
        return int(resolve_system_type(layout).n_ribs)
    return 0


@dataclass(frozen=True)
class SpanwiseScheme:
    """Typed list of spanwise extras already modeled on ``BladeGeometry``.

    ``tip_closure`` of ``None`` gives the blade the default :class:`TipClosure`.
    """

    transverse: tuple[TransverseMember, ...] = ()
    stringers: tuple[Stringer, ...] = ()
    ply_drops: tuple[PlyDrop, ...] = ()
    tip_closure: TipClosure | None = None


@dataclass(frozen=True)
class BladeConcept:
    """A catalogue token or parametric layout plus a spanwise scheme.

    W/X/Y are the station slice (``SystemLayoutSpec``). Z is web freeze. R is
    the number of interior rib faces, filled from the token when
    ``scheme.transverse`` is empty and ``to_geometry_kwargs(stations=...)`` is
    given. The tip closure is not counted in R.
    """

    layout: LayoutInput
    scheme: SpanwiseScheme = SpanwiseScheme()

    @classmethod
    def from_key(cls, key: str, scheme: SpanwiseScheme | None = None) -> "BladeConcept":
        return cls(resolve_system_type(key), scheme or SpanwiseScheme())

    def to_geometry_kwargs(self, stations: Sequence[Station] | None = None) -> dict:
        """The concept as :class:`~implicit_geometry_kernel.blade.BladeGeometry` keyword arguments.

        Parameters
        ----------
        stations : collections.abc.Sequence of Station, optional
            Defining stations; with them a layout's ``nR`` ribs are placed when the
            scheme names no transverse members.

        Returns
        -------
        dict
            ``layout``, ``transverse``, ``stringers``, ``ply_drops`` and, when set,
            ``tip_closure``.
        """
        transverse = self.scheme.transverse
        if stations is not None and not transverse:
            n = _n_ribs(self.layout)
            if n:
                transverse = catalogue_ribs(stations, n)
        out: dict[str, object] = {
            "layout": self.layout,
            "transverse": transverse,
            "stringers": self.scheme.stringers,
            "ply_drops": self.scheme.ply_drops,
        }
        if self.scheme.tip_closure is not None:
            out["tip_closure"] = self.scheme.tip_closure
        return out

    def definition(self, stations: Sequence[Station], skin_thickness: Any, **kwargs: Any) -> BladeDefinition:
        """The blade definition record of this concept on ``stations`` (decision 0054).

        ``BladeGeometry(concept.definition(stations, skin_thickness, pitch_axis=...))``
        builds the blade. The compiled concept (:meth:`~implicit_geometry_kernel.blade.BladeConcept.to_geometry_kwargs`) comes first
        and ``kwargs`` override it.

        Parameters
        ----------
        stations : collections.abc.Sequence of Station
            Defining stations.
        skin_thickness : float or collections.abc.Callable
            Skin thickness in metres, or a law of ``z``.
        **kwargs
            Other :class:`~implicit_geometry_kernel.blade.BladeDefinition` fields
            (``pitch_axis`` is required to build).

        Returns
        -------
        BladeDefinition
            The record; nothing is built.
        """
        fields = dict(self.to_geometry_kwargs(stations=stations))
        fields.update(kwargs)
        return BladeDefinition(stations=stations, skin_thickness=skin_thickness, **fields)

    def region_graph(self, **kwargs):
        """Compile this concept's layout to a keyed :class:`WallRegionGraph`.

        Parameters
        ----------
        **kwargs
            Passed to ``WallRegionGraph.from_section_layout``.

        Returns
        -------
        WallRegionGraph
            The graph.
        """
        from implicit_geometry_kernel.blade.topology import WallRegionGraph

        return WallRegionGraph.from_section_layout(self.layout, **kwargs)


__all__ = ["BladeConcept", "SpanwiseScheme", "catalogue_ribs"]
