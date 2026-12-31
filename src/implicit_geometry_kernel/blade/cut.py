"""A cut section in the blade frame: wall midlines, cells and the merged mid-surface.

``BladeGeometry.section_at(z)`` returns a ``SectionCut``. Two views of the same cut:

* **Solids / bonds / cells** — ``walls`` always lists every cap as its own
  ``SectionWall`` (``kind="cap"``). Do not delete those rows. Cap–skin
  ``bonds`` are the solid footprint on the host skin.
* **Shell graph** — conformal **skin mid**. A cap is a *partition* on that
  loop (``kind="cap"`` as colour, xy stays the skin). Mesh thickness is
  ``t_skin``; ``eccentricity_m = t_cap/2`` for constitutive OFFSET. Stack
  ``T = t_cap + t_skin`` remains the thickness oracle (``StackThickness`` /
  cavity), not the mesh gauge. ``shell_graph()`` exports one loftable skin
  loop plus web branches. Sandwich cores and inserts sit on ``solids``
  (``surface`` ``core`` / ``insert``) by default; they stay off the loftable
  loop. Pass ``include_solids=False`` to omit them.

``cells`` are the closed cell interiors (``CellPolygon``).

Graph types and builders live in :mod:`implicit_geometry_kernel.blade.shell_graph`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Callable, ClassVar, Dict, Optional, Tuple

import numpy as np

from implicit_geometry_kernel.blade.stations import Stringer, TipClosure, TransverseMember

if TYPE_CHECKING:
    from implicit_geometry_kernel.integration import ThinWallIntegrals
    from implicit_geometry_kernel.blade.shell_graph import MidSurface, ShellGraph
    from implicit_geometry_kernel.blade.solid_regions import SolidRegion
    from implicit_geometry_kernel.blade.trailing_edge import TrailingEdgeMeasures
    from implicit_geometry_kernel.section.inputs import SectionMidlineHost


@dataclass(frozen=True)
class SectionWall:
    """One wall midline of a cut section, in the kernel's Cartesian order ``xyz`` (B in swapped order, R1.11).

    ``kind`` is ``"skin"``, ``"web"`` or ``"cap"``. ``label`` is the section
    geometry's region label (``"skin_suction_surface:bay_0"``, ``"shear_web_1"``,
    ``"spar_cap_pressure_surface"``, ...). A cap lies inside the skin it is bonded to:
    ``bonds`` maps each host skin label to the (cap vertex, skin vertex) pairs that
    face each other across the bond, as index arrays into the two midlines.
    """

    FIELD_FRAMES: ClassVar[dict] = {"points": ("xyz", "point", "m"), "bonds": (None, "scalar", "index")}

    label: str
    kind: str
    points: np.ndarray  # (n, 3): x, y, z
    thickness: float
    side: Optional[str] = None  # "suction" / "pressure" for skins and caps
    bonds: Dict[str, Tuple[np.ndarray, np.ndarray]] = field(default_factory=dict)

    @property
    def xy(self) -> np.ndarray:
        return self.points[:, :2]

    @property
    def length(self) -> float:
        return float(np.sum(np.linalg.norm(np.diff(self.xy, axis=0), axis=1)))

    @property
    def region(self) -> str:
        """The label without its part suffix: ``"skin_suction_surface"`` for ``"skin_suction_surface:bay_0"``."""
        return self.label.split(":")[0]

    @property
    def lookup_keys(self) -> Tuple[str, ...]:
        """Names a property (a laminate, an element count) is looked up by, most specific first."""
        return tuple(dict.fromkeys((self.label, self.region, self.kind)))


@dataclass(frozen=True)
class CellPolygon:
    """A closed cell of the section: its wall-midline polygon and the walls around it."""

    FIELD_FRAMES: ClassVar[dict] = {"points": ("xyz", "point", "m")}

    id: int
    points: np.ndarray  # (n, 3), first point repeated at the end
    area: float
    wall_labels: Tuple[str, ...]


@dataclass(frozen=True)
class SectionCut:
    """The section of a ``BladeGeometry`` at span position ``z``.

    ``layout`` is the authored **concept** token (W/X/Y, span Z, transverse R).
    Webs that no longer fit are listed on ``dropped_web_indices``; the realised
    station slice is ``station_webs`` (W) and ``station_family`` (X). Those two
    are not a new catalogue token. ``tip_closure`` is set on the tip station's cut
    only, with its thickness resolved.

    Every coordinate of a cut is in the kernel's Cartesian order (``FRAME``,
    ``"xyz"``; R1.11, decision 0025): read its vectors in B through
    ``frames.TypedVectors(..., "xyz", kind).to("B")``.
    """

    FRAME: ClassVar[str] = "xyz"

    z: float
    chord: float
    twist: float
    pitch_axis: float
    offset: Tuple[float, float]
    layout: str
    walls: Tuple[SectionWall, ...]
    cells: Tuple[CellPolygon, ...]
    dropped_webs: Tuple[str, ...] = ()
    transverse: Tuple[TransverseMember, ...] = ()
    stringers: Tuple[Stringer, ...] = ()
    host: SectionMidlineHost | None = field(default=None, repr=False, compare=False)
    scale: float = 1.0
    dropped_web_indices: Tuple[int, ...] = ()
    station_webs: int = 0
    station_family: str = ""
    tip_closure: Optional[TipClosure] = None
    # How the loft that made the cut builds its shell graph. These are fields so
    # that ``dataclasses.replace`` carries them to the copy (BG-125).
    _wall_reference: str = field(default="mid", repr=False, compare=False)
    _trailing_edge: str = field(default="pinch", repr=False, compare=False)
    _te_measures: Optional[TrailingEdgeMeasures] = field(default=None, repr=False, compare=False)
    # The closed outer mould line at z, (N, 2), the points of ``oml_polyline`` (BG-170).
    _outline: Optional[np.ndarray] = field(default=None, repr=False, compare=False)
    # Gives the partitions with a wall just outboard of z, none at the blade's tip. Asked
    # only where a layer ends at z (BG-336).
    _beyond: Optional[Callable[[], frozenset[str]]] = field(default=None, repr=False, compare=False)

    def wall(self, label: str) -> SectionWall:
        """The wall with a given label.

        Parameters
        ----------
        label : str
            Wall label.

        Returns
        -------
        SectionWall
            The wall.

        Raises
        ------
        KeyError
            If no wall has that label.
        """
        for w in self.walls:
            if w.label == label:
                return w
        raise KeyError(f"no wall '{label}'. Walls: {', '.join(w.label for w in self.walls)}")

    def thin_wall_strips(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The walls as straight strips for :func:`~implicit_geometry_kernel.integration.thin_wall_integrals`.

        One strip per wall segment on the wall's own mid-line (a spar cap on its own
        mid-line, so its offset from the skin is in the moments), with the wall's
        thickness. The strips of one wall are mitred where it turns; walls are not
        trimmed where they meet, so a web runs to the mid-line of the wall it stands
        on. A section jet (:func:`~implicit_geometry_kernel.blade.probe`) trims them.

        Returns
        -------
        tuple of ndarray
            Start points ``(n, 2)``, end points ``(n, 2)`` and thicknesses ``(n,)``, metres.
        """
        from implicit_geometry_kernel.integration import as_strips

        parts = [as_strips(w.xy, w.thickness) for w in self.walls if float(w.thickness) != 0.0 and len(w.xy) >= 2]
        if not parts:
            return np.zeros((0, 2)), np.zeros((0, 2)), np.zeros(0)
        return (np.concatenate([q[0] for q in parts]), np.concatenate([q[1] for q in parts]),
                np.concatenate([q[2] for q in parts]))

    def integrals(self) -> "ThinWallIntegrals":
        """Thin-wall area, centroid and second moments of the cut's walls (R7.24).

        Returns
        -------
        ThinWallIntegrals
            The integrals of ``thin_wall_strips()``, in the cut's ``x, y``.
        """
        from implicit_geometry_kernel.integration import thin_wall_integrals

        return thin_wall_integrals(self)

    def walls_of(self, kind: str) -> Tuple[SectionWall, ...]:
        """The walls of one kind.

        Parameters
        ----------
        kind : str
            Wall kind, such as ``"skin"``, ``"cap"`` or ``"web"``.

        Returns
        -------
        tuple of SectionWall
            The walls of that kind, in cut order.
        """
        return tuple(w for w in self.walls if w.kind == kind)

    def to_blade(self, x, y) -> np.ndarray:
        """Blade-frame (x, y) of untwisted section coordinates measured from the pitch axis.

        Parameters
        ----------
        x, y : array_like
            Untwisted section coordinates in metres from the pitch axis.

        Returns
        -------
        numpy.ndarray
            Blade-frame points, shape ``(n, 2)``.
        """
        return _twist_offset(np.column_stack([np.ravel(x), np.ravel(y)]), self.twist, self.offset)

    def mid_surface(self) -> "MidSurface":
        """The section's walls as one graph of straight segments on their mid-surfaces.

        Skins and webs become one segment per midline segment, joined where they meet.
        A spar cap is merged with the skin it is bonded to: along the bond the segment
        is the cap and skin stacked (``layers`` = (cap, skin), inside first) and is
        named after the cap. It stays on the skin mid-surface: a consumer carries the
        stack's eccentricity (half the cap thickness, inward) in its laminate, as
        ``shell_graph().offset_regions()`` reports it. Segments are oriented so that
        z x (end - start), the laminate normal of a shell or thin wall laid along them,
        points out of the section on the skins and towards the trailing edge on the
        webs. Shell meshers and an external thin-wall consumer build on it;
        ``implicit_geometry_kernel`` has no ``thin_wall`` module.

        Returns
        -------
        MidSurface
            The graph of segments.
        """
        from implicit_geometry_kernel.blade.shell_graph import _mid_surface

        return _mid_surface(self)

    def place_host_xy(self, pts_B) -> np.ndarray:
        """Blade-frame polyline of section-frame points on this cut (G9 solids).

        Parameters
        ----------
        pts_B : array_like
            Points in the section's B coordinates, shape ``(n, 2)``.

        Returns
        -------
        numpy.ndarray
            Blade-frame points, shape ``(n, 2)``.
        """
        from implicit_geometry_kernel.frames import blade_to_chord

        k = float(self.scale) if float(self.scale) else 1.0
        pts = np.asarray(pts_B, float) / k
        if pts.ndim != 2 or pts.shape[1] < 2:
            return np.zeros((0, 3))
        naca = blade_to_chord(
            pts[:, :2], -np.radians(self.twist), self.chord, self.pitch_axis
        )
        local = np.column_stack([naca[:, 0] - self.pitch_axis * self.chord, naca[:, 1]])
        xy = _twist_offset(local, self.twist, self.offset)
        return np.column_stack([xy, np.full(len(xy), self.z)])

    def shell_graph(self, include_solids: bool = True) -> "ShellGraph":
        """Loftable shell: one wall loop (caps as partitions) plus web branches.

        Sandwich cores and inserts sit on ``solids`` by default. Pass
        ``include_solids=False`` to omit them.

        The graph is built once per cut and option, then reused: the graph and
        its runs are frozen, so callers share one instance.

        Parameters
        ----------
        include_solids : bool, optional
            Keep sandwich cores and inserts on ``solids`` (default True).

        Returns
        -------
        ShellGraph
            The shared, frozen graph.
        """
        from implicit_geometry_kernel.blade.shell_graph import shell_graph as _shell_graph

        cache = self.__dict__.setdefault("_shell_graph_cache", {})
        key = bool(include_solids)
        graph = cache.get(key)
        if graph is None:
            graph = _shell_graph(self, include_solids=include_solids)
            cache[key] = graph
        return graph

    def solid_regions(self) -> tuple["SolidRegion", ...]:
        """The exact solid of this cut as regions keyed by shell-graph partition (decisions 0032, 0040).

        See :func:`~implicit_geometry_kernel.blade.solid_regions`.

        Returns
        -------
        tuple of SolidRegion
            One region per partition.
        """
        from implicit_geometry_kernel.blade.solid_regions import solid_regions as _solid_regions

        return _solid_regions(self)

    def key_points(self) -> dict[str, np.ndarray]:
        """LE, TE, cap-edge vertices and web feet at this station.

        Returns
        -------
        dict
            Point name to ``(x, y)`` in the blade frame.
        """
        from implicit_geometry_kernel.blade.topology.map import station_key_points

        return station_key_points(self)


def _twist_offset(xy: np.ndarray, twist_deg: float, offset) -> np.ndarray:
    t = np.radians(twist_deg)
    c, s = np.cos(t), np.sin(t)
    x, y = xy[:, 0], xy[:, 1]
    return np.column_stack([c * x + s * y + offset[0], -s * x + c * y + offset[1]])


__all__ = [
    "CellPolygon",
    "SectionCut",
    "SectionWall",
]
