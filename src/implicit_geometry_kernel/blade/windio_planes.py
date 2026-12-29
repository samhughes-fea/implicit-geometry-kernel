"""Whether a windIO file's web tables and web planes describe the same webs.

windIO gives a web's position twice: as arcs of its two feet along the outline (``start_nd_arc``, ``end_nd_arc``)
and as the plane that defines them (``plane_intersection``, a plane fixed in the blade root's frame). The reader
places webs by the arcs. A plane with ``rotation`` 0 leans by the section's twist in the section's own frame, so the
line through the two feet should lean by the twist as well. :func:`web_plane_evidence` compares the two, also with
the two ways the arcs could have been written otherwise: counted from the pressure side's trailing edge, and
with the twist's sign reversed. It decides nothing about how the file is read.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.loft import side_curves
from implicit_geometry_kernel.blade.windio_arc import arc_point
from implicit_geometry_kernel.blade.windio_nd import _anchors_by_name, _grid_to_z, _web_start_end

#: Rows from which the evidence counts: with six on each side a ratio of ``_MISFIT_RATIO`` between two rms misfits is a
#: ratio of 9 of variances, about the 1 % level of an F test (F(6, 6) = 8.5).
_MIN_ROWS = 6
#: How many times smaller the rms misfit of another reading has to be, and how many times the misfit as read has to
#: exceed what the choice of blend between two aerofoils makes of the lean.
_MISFIT_RATIO = 3.0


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


__all__ = ["WebPlaneEvidence", "web_plane_evidence"]
