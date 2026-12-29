"""Refuse a section solid mesh whose elements cover the same material twice (R14 Section 4, BG-293).

The elements of a sound mesh tile the material, so the sum of their areas is the area of
their union. Where two columns of the wall cross, one element lies over another and,
beyond the crossing, a hole opens. Each element can still be the right way round, and the
hole can cancel the overlap in every sum of areas. The union cannot be deceived so: it
counts what is covered twice once.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from implicit_geometry_kernel.geos import Polygon, dumps, lib, loads
from implicit_geometry_kernel.provenance import emit_event

__all__ = ["check_overlaps", "overlap_area"]


def _outlines(mesh: Any) -> list[np.ndarray]:
    """Each element's outline, corner by corner, through the mid-side nodes of a quadratic element."""
    out = []
    for el, kind in zip(mesh.elements, mesh.kinds):
        ids = np.asarray(el, int)
        n = 4 if str(kind).startswith("Q") else 3
        if len(ids) >= 2 * n:
            ids = np.column_stack([ids[:n], ids[n:2 * n]]).ravel()
        out.append(np.asarray(mesh.nodes, float)[ids])
    return out


def _shoelace(p: np.ndarray) -> float:
    q = p - p[0]
    r = np.roll(q, -1, axis=0)
    return 0.5 * float(q[:, 0] @ r[:, 1] - q[:, 1] @ r[:, 0])


def overlap_area(mesh: Any) -> tuple[float, float]:
    """``(area covered more than once, round-off of that area)``, in square metres.

    The round-off is a bound, not a fitted limit. The overlay rounds a point it makes to the
    coordinates' own spacing, which moves a side of length ``l`` over at most ``l`` times
    that spacing, and the union is taken in ``log2`` of the number of elements passes.
    """
    rings = _outlines(mesh)
    if not rings:
        return 0.0, 0.0
    union = loads(lib.unary_union([dumps(Polygon(p)) for p in rings]))
    sides = float(sum(np.linalg.norm(np.roll(p, -1, axis=0) - p, axis=1).sum() for p in rings))
    spacing = float(np.finfo(float).eps * max(np.abs(p).max() for p in rings))
    return sum(_shoelace(p) for p in rings) - float(union.area), (1.0 + np.log2(len(rings))) * spacing * sides


def _worst_pair(rings: list[np.ndarray]) -> tuple[int, int, np.ndarray]:
    """The two elements that share the most area, and the middle of the box both reach into."""
    lo = np.array([p.min(axis=0) for p in rings])
    hi = np.array([p.max(axis=0) for p in rings])
    best = (0.0, 0, 0, rings[0].mean(axis=0))
    for i, p in enumerate(rings):
        near = np.flatnonzero(np.all((lo[i + 1:] < hi[i]) & (hi[i + 1:] > lo[i]), axis=1)) + i + 1
        for j in near:
            shared = loads(lib.intersection(dumps(Polygon(p)), dumps(Polygon(rings[j]))))
            area = float(getattr(shared, "area", 0.0))      # neighbours share a side or a corner, which has none
            if area > best[0]:
                best = (area, i, int(j), 0.5 * (np.maximum(lo[i], lo[j]) + np.minimum(hi[i], hi[j])))
    return best[1], best[2], best[3]


def check_overlaps(mesh: Any, merge: float = 0.0) -> None:
    """Raise ``ValueError`` when elements of a section solid mesh lie over each other.

    Points closer than ``merge`` are one to the mesher, so two columns of a closing trailing
    edge can cross within that length: an overlap of up to its square is not a fault.
    """
    area, round_off = overlap_area(mesh)
    if area <= round_off + merge * merge:
        if area > round_off:
            emit_event("clamp", "mesh.solid.overlaps", "elements cross within the mesher's merging length",
                       area_m2=area, margin_m2=float(round_off + merge * merge - area))
        return
    i, j, c = _worst_pair(_outlines(mesh))
    raise ValueError(
        f"elements of the section solid mesh lie over each other, {area:.3e} m² in all; the worst are in {mesh.region[i]!r} "
        f"and {mesh.region[j]!r} at ({c[0]:.6g}, {c[1]:.6g}). The fault is the mesher's. "
        "Where the layers given are thicker than the section's own skin, give it the skin thickness they add up to (BG-293)")
