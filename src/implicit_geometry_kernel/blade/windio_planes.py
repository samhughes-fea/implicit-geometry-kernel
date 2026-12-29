"""A windIO file's planes: the arcs they define, and whether its web tables describe the same webs.

windIO gives a web's position twice: as arcs of its two feet along the outline (``start_nd_arc``, ``end_nd_arc``)
and as the plane that defines them (``plane_intersection``, a plane fixed in the blade root's frame). A spar cap has a
plane through its middle and a width. The reader places both by the arcs unless it is asked for the planes
(``anchor_source="planes"``): :func:`arcs_from_planes` then intersects each plane with the placed blade and writes
the arcs it finds in place of the file's (R3 Section 3.11), so everything read from arcs follows.

A plane with ``rotation`` 0 leans by the section's twist in the section's own frame, so the
line through the two feet should lean by the twist as well. :func:`web_plane_evidence` compares the two, also with
the two ways the arcs could have been written otherwise: counted from the pressure side's trailing edge, and
with the twist's sign reversed. It decides nothing about how the file is read.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.loft import side_curves
from implicit_geometry_kernel.blade.cut import _twist_offset
from implicit_geometry_kernel.blade.windio_arc import _arc_lengths, _clip_z, ARC_CONVENTIONS, arc_point, section_arc_loop
from implicit_geometry_kernel.blade.windio_nd import _anchors_by_name, _grid_to_z, _nd_table, _web_start_end
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL

#: Rows from which the evidence counts: with six on each side a ratio of ``_MISFIT_RATIO`` between two rms misfits is a
#: ratio of 9 of variances, about the 1 % level of an F test (F(6, 6) = 8.5).
_MIN_ROWS = 6
#: How many times smaller the rms misfit of another reading has to be, and how many times the misfit as read has to
#: exceed what the choice of blend between two aerofoils makes of the lean.
_MISFIT_RATIO = 3.0

#: Where the reader takes the arcs of an anchor that also has a plane.
ANCHOR_SOURCES = ("arcs", "planes")
#: How far, as a share of the outline's length, an arc interpolated between two rows of :func:`arcs_from_planes` may
#: be from the plane's own at the thirds between them: a tenth of the gap tolerance, 0.2 mm on an outline of 20 m.
_ROW_DRIFT = 0.1 * _TOL.gap
#: Rows closer than this, as a share of the span, are not divided: a step in a table is one.
_CLOSEST_ROWS = 10.0 * _TOL.solve


@dataclass(frozen=True)
class WebPlaneEvidence:
    """How far a windIO file's web tables lean from its web planes, as read and read otherwise.

    ``misfit`` maps ``(twist sign, starting side)`` to the rms difference in degrees between the lean of the line
    through a web's feet and ``sign * twist``, over ``rows`` table rows of ``webs``; ``(1, "suction")`` is how the
    file is read. ``blend`` is the rms difference of the lean as read between the two blends of the aerofoils
    (linear or thickness-preserving bay by bay, and one PCHIP through all stations), which the file does not fix.
    """

    misfit: dict[tuple[int, str], float]
    blend: float
    rows: int
    webs: tuple[str, ...]

    @property
    def best(self) -> tuple[int, str]:
        """The reading with the smallest misfit."""
        return min(self.misfit, key=lambda k: self.misfit[k])

    @property
    def disagrees(self) -> bool:
        """Whether another reading fits the planes better than the tables as read, beyond rows and blend."""
        read = self.misfit[1, "suction"]
        return (self.rows >= _MIN_ROWS and read >= _MISFIT_RATIO * self.misfit[self.best]
                and read > _MISFIT_RATIO * self.blend)


def _lean(blade, z: float, s0: float, s1: float, arc_convention: str) -> tuple[float, float, float]:
    """``(twist, lean, lean)`` in degrees at ``z``: of the line through the arcs ``s0`` and ``s1`` counted from the
    suction and from the pressure side's trailing edge, positive with its suction end aft."""
    _chord, twist, _pa, _off, surfaces = blade.interpolate(round(float(z), 9))
    x, upper, x_lo, lower = (np.asarray(v, float) for v in side_curves(surfaces))
    out = []
    for a, b in ((s0, s1), (1.0 - s0, 1.0 - s1)):
        p, q = (arc_point(x, upper, lower, s, arc_convention=arc_convention, x_lower=x_lo)[:2] for s in (a, b))
        dx, dy = p[0] - q[0], p[1] - q[1]
        out.append(float(np.degrees(np.arctan2(dx, dy) if dy > 0.0 else np.arctan2(-dx, -dy))))
    return float(twist), out[0], out[1]


def web_plane_evidence(structure: Mapping[str, Any], blades, z_of_s: np.ndarray, *,
                       arc_convention: str) -> WebPlaneEvidence | None:
    """Compare the web tables of ``structure`` with its web planes on each of ``blades``, the blends to allow for.

    Only planes with ``rotation`` 0 count, at the rows of the web's arc tables that lie inside the plane's own
    ``offset`` table. ``None`` where the file has none.
    """
    anchors, found, webs = _anchors_by_name(structure), [], []
    for web in structure.get("webs") or ():
        host = (web.get("start_nd_arc") or {}).get("anchor") or {}
        plane = (anchors.get(str(host.get("name", web.get("name", "")))) or {}).get("plane_intersection") or {}
        offset, kind = plane.get("offset") or {}, plane.get("plane_type1")
        start, end = _web_start_end(web, anchors)
        if start is None or end is None or not kind or float(kind.get("rotation", 0.0)) != 0.0 or "grid" not in offset:
            continue
        lo, hi = float(offset["grid"][0]), float(offset["grid"][-1])
        rows = [g for g in np.unique(np.concatenate([start[0], end[0]]))
                if max(lo, start[0][0], end[0][0]) <= g <= min(hi, start[0][-1], end[0][-1])]
        for g, z in zip(rows, _grid_to_z(np.asarray(rows), z_of_s)):
            s0, s1 = float(np.interp(g, *start)), float(np.interp(g, *end))
            found.append([_lean(blade, z, s0, s1, arc_convention) for blade in blades])
        webs.append(str(web.get("name", "")))
    if not found:
        return None
    a = np.asarray(found)   # (row, blend, (twist, lean from the suction side, lean from the pressure side))
    rms = lambda v: np.sqrt(np.mean(np.square(v), axis=0))  # noqa: E731
    misfit = {(sign, side): float(rms(a[:, :, k] - sign * a[:, :, 0]).min())
              for k, side in ((1, "suction"), (2, "pressure")) for sign in (1, -1)}
    return WebPlaneEvidence(misfit, float(rms(np.ptp(a[:, :, 1], axis=1))), len(a), tuple(webs))


class _Plane:
    """One anchor's ``plane_intersection`` in the blade root's frame (R3.23 to R3.25).

    ``x`` points to the suction side, ``y`` to the trailing edge and ``z`` along the pitch axis. After the blade is turned by
    ``rotation`` about ``z`` the plane holds the ``x`` direction, so on the section at ``z`` it is the line
    ``y = at(z)``.
    """

    def __init__(self, who: str, plane: Mapping[str, Any], geo, z_of_s: np.ndarray) -> None:
        kind, offset = plane.get("plane_type1"), _nd_table(plane.get("offset"))
        if not isinstance(kind, Mapping):
            raise ValueError(f"{who} has no plane_type1, the only kind of plane this reader intersects")
        if offset is None:
            raise ValueError(f"{who} has no offset table")
        if str(kind.get("anchor_curve", "reference_axis")) != "reference_axis":
            raise ValueError(f"{who} hangs on the curve {kind['anchor_curve']!r}; this reader knows reference_axis only")
        turn = np.radians(float(kind.get("rotation", 0.0)))
        self.cos, self.sin = float(np.cos(turn)), float(np.sin(turn))
        self.side, self.defines = str(plane.get("side", "both")), tuple(plane.get("defines") or ())
        self.grid = offset[0]
        ends = _grid_to_z(np.asarray(kind.get("anchors_nd_grid", (0.0, 1.0)), float), z_of_s)
        (y0, z0), (y1, z1) = ((float(self.turned(np.array([geo.interpolate(_clip_z(z, geo))[3]]))[0]), float(z)) for z in ends)
        if not z1 > z0:
            raise ValueError(f"{who} is drawn through two points that are not one above the other")
        # the offset is along the normal in the y-z plane, towards the trailing edge
        length = float(np.hypot(y1 - y0, z1 - z0))
        rows = np.unique(np.concatenate([self.grid, z_of_s[(z_of_s[:, 0] > self.grid[0]) & (z_of_s[:, 0] < self.grid[-1]), 0]]))
        z, d = _grid_to_z(rows, z_of_s), np.interp(rows, *offset)
        self._z = z - d * (y1 - y0) / length
        self._y = y0 + (z - z0) * (y1 - y0) / (z1 - z0) + d * (z1 - z0) / length
        if np.any(np.diff(self._z) <= 0.0):
            raise ValueError(f"{who} folds back on itself along the span")

    def turned(self, xy: np.ndarray) -> np.ndarray:
        """windIO's ``y`` after the rotation, of points ``(y, x)``: the kernel's section axes."""
        return self.sin * xy[:, 1] + self.cos * xy[:, 0]

    def at(self, z: float) -> float:
        """The plane's ``y`` at ``z``, in the turned frame."""
        return float(np.interp(z, self._z, self._y))

    def arcs(self, outline: _Outline, z: float) -> list[float]:
        """Arcs where the plane meets the ``outline`` of the section at ``z``."""
        h = self.turned(outline.points) - self.at(z)
        up = h >= 0.0
        i = np.flatnonzero(up[:-1] != up[1:])
        return (outline.arc[i] + (outline.arc[i + 1] - outline.arc[i]) * h[i] / (h[i] - h[i + 1])).tolist()


@dataclass(frozen=True)
class _Outline:
    """A section's outline in the blade root's frame: points ``(y, x)``, their arcs, the nose's arc and the length in metres."""

    points: np.ndarray
    arc: np.ndarray
    nose: float
    length: float


def _outlines(geo, arc_convention: str) -> Callable[[float], _Outline]:
    """``z ->`` the section's :class:`_Outline`, each worked out once: a file's planes are cut at mostly the same rows."""
    known: dict[float, _Outline] = {}

    def at(z: float) -> _Outline:
        key = round(float(z), 9)
        if key not in known:
            chord, twist, pitch, offset, surfaces = geo.interpolate(key)
            x, upper, x_lo, lower = (np.asarray(v, float) for v in side_curves(surfaces))
            pts, arc, nose = section_arc_loop(x, upper, lower, arc_convention=arc_convention, x_lower=x_lo)
            local = np.column_stack([pts[:, 0] - pitch, pts[:, 1]]) * chord
            length = _arc_lengths(x, upper, lower, x_lo)[ARC_CONVENTIONS.index(arc_convention)] * float(chord)
            known[key] = _Outline(_twist_offset(local, geo._placement_twist(twist), offset), arc, float(arc[nose]), length)
        return known[key]

    return at


def _divided(rows: np.ndarray, law) -> tuple[np.ndarray, np.ndarray]:
    """``rows`` with rows added until ``law``, an array of arcs, is straight between neighbours to ``_ROW_DRIFT``.

    A piece is tried at its two thirds, not at its middle: an error that is a cubic in between vanishes at both only
    if it vanishes, while one that changes sign is nothing at the middle. Its largest value is at most 1.3 times the one seen.
    """
    known = {float(g): law(float(g)) for g in rows}
    todo = [(float(a), float(b)) for a, b in zip(rows[:-1], rows[1:])]
    while todo:
        a, b = todo.pop()
        if b - a <= _CLOSEST_ROWS:
            continue
        p, q = a + (b - a) / 3.0, b - (b - a) / 3.0
        at_p, at_q = law(p), law(q)
        off = max(np.abs(at_p - (2.0 * known[a] + known[b]) / 3.0).max(), np.abs(at_q - (known[a] + 2.0 * known[b]) / 3.0).max())
        if off > _ROW_DRIFT:
            known[p], known[q] = at_p, at_q
            todo += [(a, p), (p, q), (q, b)]
    grid = np.array(sorted(known))
    return grid, np.array([known[g] for g in grid])


def _arcs_of_row(row: Mapping[str, Any], who: str, geo, z_of_s: np.ndarray, knots: np.ndarray,
                 outline_at: Callable[[float], _Outline]) -> dict[str, dict[str, list[float]]]:
    """The arc tables one anchor's plane, and its width if the plane gives its middle, define."""
    plane = _Plane(who, row["plane_intersection"], geo, z_of_s)
    lo, hi = float(plane.grid[0]), float(plane.grid[-1])
    middle = plane.defines == ("midpoint_nd_arc",)
    width = _nd_table(row.get("width")) if middle else None
    if middle and width is None:
        raise ValueError(f"{who} gives the middle of a band whose width in metres the file does not give")
    if width is not None:
        lo, hi = max(lo, float(width[0][0])), min(hi, float(width[0][-1]))
        knots = np.concatenate([knots, width[0]])
    wanted: tuple[str, ...] | None = {("both", 2): ("start_nd_arc", "end_nd_arc"), ("suction", 1): plane.defines,
              ("pressure", 1): plane.defines}.get((plane.side, len(plane.defines)))
    if wanted is None or (len(wanted) == 2 and set(plane.defines) != set(wanted)):
        raise ValueError(f"{who} has side {plane.side!r} and defines {list(plane.defines)}: a plane meets each side once, "
                         "so it gives both ends with side 'both', or one arc with one side")

    def law(g: float) -> np.ndarray:
        z = _clip_z(float(_grid_to_z(np.asarray([g]), z_of_s)[0]), geo)
        outline = outline_at(z)
        found = plane.arcs(outline, z)
        suction, pressure = [s for s in found if s <= outline.nose], [s for s in found if s > outline.nose]
        need = {"both": (suction, pressure), "suction": (suction,), "pressure": (pressure,)}[plane.side]
        if any(len(s) != 1 for s in need):
            raise ValueError(
                f"{who} meets the section at z = {z:.4g} m {len(suction)} times on the suction side and {len(pressure)} "
                "times on the pressure side, and it has to meet each side it names once; correct its offset there, or "
                'read the file with anchor_source="arcs"')
        arcs = [s[0] for s in need]
        if width is not None:
            half = 0.5 * float(np.interp(g, *width)) / outline.length
            arcs = [arcs[0] - half, arcs[0] + half]
        return np.clip(arcs, 0.0, 1.0)

    rows = np.unique(np.concatenate([plane.grid, knots, [lo, hi]]))
    grid, values = _divided(rows[(rows >= lo) & (rows <= hi)], law)
    names = ("start_nd_arc", "end_nd_arc") if middle else wanted
    return {name: {"grid": grid.tolist(), "values": values[:, k].tolist()} for k, name in enumerate(names)}


def arcs_from_planes(structure: Mapping[str, Any], geo, z_of_s: np.ndarray, *,
                     arc_convention: str) -> dict[str, Any]:
    """``structure`` with the arcs of every anchor, web and layer that has a ``plane_intersection`` taken from it.

    The plane is intersected with ``geo``'s placed outer mould line at the rows of its offset table and of the outer
    shape, and at more rows until the arcs are straight between them. Side ``both`` gives a web's two feet; one side gives
    one arc, or the middle of a band whose ends are half the anchor's ``width`` to either side along the outline. The
    tables run over the span of the plane's own offset (and of the width). Rows without a plane keep
    their arcs, and anchors that refer to one with a plane follow it. ``structure`` is unchanged.

    Raises
    ------
    ValueError
        Where the file has no plane at all, and for a plane that does not give the arcs it names: of a kind or on a curve
        this reader does not know, with no width beside a middle, or that misses the section or meets a side twice.
    """
    z_of_s = np.asarray(z_of_s, float)
    given = [geo.inputs.get(k) for k in ("chord", "twist", "pitch_axis", "offset", "relative_thickness")]
    rows_z = [np.array([float(s.z) for s in geo.stations])]
    rows_z += [np.asarray(law[0], float) for law in given if isinstance(law, tuple)]
    z = np.unique(np.concatenate(rows_z))
    knots = np.interp(z, z_of_s[:, 1], z_of_s[:, 0])
    out, found, outline_at = dict(structure), False, _outlines(geo, arc_convention)
    for key, kind in (("anchors", "anchor"), ("webs", "web"), ("layers", "layer")):
        rows = []
        for row in structure.get(key) or ():
            if isinstance(row, Mapping) and isinstance(row.get("plane_intersection"), Mapping):
                who = f"the plane_intersection of {kind} {str(row.get('name', ''))!r}"
                row, found = {**row, **_arcs_of_row(row, who, geo, z_of_s, knots, outline_at)}, True
            rows.append(row)
        if key in structure:
            out[key] = rows
    if not found:
        raise ValueError('anchor_source="planes" needs a plane_intersection in the file, and it has none: '
                         'read it with anchor_source="arcs"')
    return out


def names_without_plane(structure: Mapping[str, Any], layers) -> list[str]:
    """The webs, and those of ``layers`` (names), that no plane places: ``anchor_source="planes"`` leaves them on their arcs."""
    anchors = _anchors_by_name(structure)

    def planed(row: Mapping[str, Any]) -> bool:
        hosts = [anchors.get(str(((row.get(h) or {}).get("anchor") or {}).get("name", row.get("name", ""))))
                 for h in ("start_nd_arc", "end_nd_arc")]
        return "plane_intersection" in row or any("plane_intersection" in (h or {}) for h in hosts)

    rows = [*(structure.get("webs") or ()), *(r for r in structure.get("layers") or () if str(r.get("name", "")) in layers)]
    return [str(r.get("name", "")) for r in rows if not planed(r)]


__all__ = ["ANCHOR_SOURCES", "WebPlaneEvidence", "arcs_from_planes", "names_without_plane", "web_plane_evidence"]
