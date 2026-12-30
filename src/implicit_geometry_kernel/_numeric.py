"""Exact handling of the degenerate cases of small geometric divisions (decision 0048, plan RB7).

The kernel once wrote ``num / max(den, 1e-30)`` or ``num / (den + 1e-30)`` wherever a
denominator could vanish. Those guards hid the degenerate case behind an arbitrary
epsilon. The helpers here test the case exactly (``den == 0``) and give the answer that
is exact for it, or raise where no answer exists.

It also holds the measure of a layer offset from a curve or a surface
(:func:`offset_measure`, :func:`offset_moments`): one law that the strip integrals,
the section jet, the surface patch and the mesh's node records all use, so it sits
where every layer may import it. For the same reason it holds where a spar cap that stops in a
web ends on the skin (:func:`feet_where_it_stops`, BG-317), which the section's split, the shell
graph's cap runs and the check of those runs share.
"""

from __future__ import annotations

import re
from collections.abc import Sequence

import numpy as np
from numpy.typing import ArrayLike, NDArray

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL


def segment_param(num: ArrayLike, den: ArrayLike, *, clamp: bool = True) -> NDArray[np.float64]:
    """Foot parameter ``num / den`` of a point on segments, ``0`` on a zero-length segment.

    Parameters
    ----------
    num : array_like
        ``(p - a) . (b - a)`` for each point and segment.
    den : array_like
        ``|b - a|^2`` for each segment, broadcastable against ``num``.
    clamp : bool, optional
        Clip the result to ``[0, 1]`` (the closest point of the segment). Default True.

    Returns
    -------
    ndarray
        The parameter. A zero-length segment is the single point ``a``, which is its own
        closest point, so ``0`` is exact there.
    """
    num = np.asarray(num, dtype=float)
    den = np.asarray(den, dtype=float)
    out = np.zeros(np.broadcast_shapes(num.shape, den.shape))
    np.divide(num, den, out=out, where=den > 0.0)
    if clamp:
        np.clip(out, 0.0, 1.0, out=out)
    return out


def unit_rows(v: ArrayLike, *, what: str = "vector") -> NDArray[np.float64]:
    """Each row of ``v`` (last axis) divided by its length; a zero-length row raises.

    Parameters
    ----------
    v : array_like
        Vectors along the last axis.
    what : str, optional
        Name of the vectors, for the error message.

    Returns
    -------
    ndarray
        Unit vectors, the shape of ``v``.

    Raises
    ------
    ValueError
        If any row has zero length: it has no direction.
    """
    v = np.asarray(v, dtype=float)
    length = np.linalg.norm(v, axis=-1, keepdims=True)
    if np.any(length == 0.0):
        bad = np.argwhere(length[..., 0] == 0.0)
        raise ValueError(f"zero-length {what} at index {tuple(int(i) for i in bad[0])}: it has no direction")
    return v / length


def offset_measure(q: ArrayLike, trace: ArrayLike, det: ArrayLike = 0.0) -> NDArray[np.float64]:
    """Length or area at offset ``q`` per unit of the reference: ``det(1 - q S)``.

    A point at offset ``q`` along the normal of a curve or a surface with shape
    operator ``S`` has the measure ``det(1 - q S) = 1 - q tr S + q^2 det S`` times the
    reference's (R7.24, R11.21): shorter inside a turn, longer outside it.

    Parameters
    ----------
    q : array_like
        Offset along the normal, metres.
    trace : array_like
        ``tr S`` in 1/m: the signed curvature ``kappa`` of a curve, or ``2 H`` (twice
        the mean curvature) of a surface, positive where the reference turns towards
        its normal.
    det : array_like, optional
        ``det S`` in 1/m^2: zero for a curve (the default), the Gaussian curvature
        ``K`` for a surface.

    Returns
    -------
    ndarray
        The ratio, broadcast over the inputs; 1 on the reference itself.
    """
    z = np.asarray(q, float)
    return np.asarray(1.0 - np.asarray(trace, float) * z + np.asarray(det, float) * z * z, float)


def offset_moments(lo: ArrayLike, hi: ArrayLike, trace: ArrayLike, det: ArrayLike = 0.0, *,
                   order: int = 0) -> tuple[NDArray[np.float64], ...]:
    """Moments through a layer of the offset measure: ``int q^k det(1 - q S) dq``.

    The integrals from ``lo`` to ``hi`` of ``q^k (1 - q tr S + q^2 det S)`` for
    ``k = 0 .. order``, in closed form. ``k = 0`` is the layer's area (curve) or volume
    (surface) per unit of the reference; ``k = 1`` and ``2`` weight its first and second
    moments about the reference.

    Parameters
    ----------
    lo, hi : array_like
        The layer's two faces as offsets along the normal, metres.
    trace, det : array_like
        ``tr S`` and ``det S`` as :func:`offset_measure` takes them.
    order : int, optional
        Highest power ``k``. Default 0.

    Returns
    -------
    tuple of ndarray
        ``order + 1`` arrays, broadcast over the inputs.
    """
    a, b = np.asarray(lo, float), np.asarray(hi, float)
    tr, dt = np.asarray(trace, float), np.asarray(det, float)
    power = [(b ** (k + 1) - a ** (k + 1)) / (k + 1) for k in range(order + 3)]  # int q^k dq
    return tuple(np.asarray(power[k] - tr * power[k + 1] + dt * power[k + 2], float) for k in range(order + 1))


_NUMBER = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")


def parse_number(text: str) -> float | None:
    """The finite decimal number ``text`` spells, or ``None`` if it spells none.

    Parameters
    ----------
    text : str
        One token of a data file (a coordinate, a count).

    Returns
    -------
    float or None
        The number; ``None`` for a header word, a label or ``nan``/``inf``, which no
        coordinate file means as a coordinate. The test is explicit, so a parser skips
        exactly the tokens that are not numbers and nothing else.
    """
    token = text.strip()
    return float(token) if _NUMBER.fullmatch(token) else None


def _to_polyline(points: np.ndarray, line: np.ndarray) -> np.ndarray:
    """The shortest vector from each point to an open polyline."""
    a, along = line[:-1], np.diff(line, axis=0)
    p = points[:, None, :]
    t = segment_param(np.sum((p - a) * along, axis=2), np.sum(along * along, axis=1))
    gaps = a + t[:, :, None] * along - p
    return gaps[np.arange(len(points)), np.linalg.norm(gaps, axis=2).argmin(axis=1)]


def _stops_in(cap: np.ndarray, web: np.ndarray, thickness: float) -> bool:
    """Whether a cap, given from its end inwards, stops in a web: its end is in the web's thickness and the cap goes across it."""
    gaps = _to_polyline(cap, web)
    off = np.linalg.norm(gaps, axis=1)
    outside = np.nonzero(off > 0.5 * thickness + _TOL.coincident)[0]
    if not outside.size or outside[0] == 0:
        return False
    if off[0] <= _TOL.coincident or gaps[0] @ gaps[outside[0]] <= 0.0:
        return True  # it reaches the web's mid-line, or ends past it
    # it ends short of the mid-line: straight on, it would meet it within the web's thickness
    heading = (cap[0] - cap[1]) / np.linalg.norm(cap[0] - cap[1])
    return bool(off[0] ** 2 <= thickness * float(gaps[0] @ heading))


def feet_where_it_stops(cap: np.ndarray, points: np.ndarray, host_points: np.ndarray,
                        webs: Sequence[tuple[np.ndarray, float]]) -> tuple[np.ndarray | None, np.ndarray | None]:
    """The web feet the first and last pair of a cap's bond stand for, ``None`` where the cap does not stop in a web (BG-317).

    A cap's end is paired with the skin square to the skin. Where the skin slants across a web
    that pair is off the web's foot, by the cap's depth times the tangent of the slant, on
    either side of it, though the cap stops in the web: its place on the skin is the foot.
    ``cap`` is the cap's mid-line, ``points`` and ``host_points`` the bond's pairs, and ``webs``
    each web's mid-line and thickness. The cap stops in a web when its own end is within half
    the web's thickness of the web's mid-line and the cap goes across the web there. One that
    runs on past the web's face, or turns to lie along the web at a round nose, does not.
    """
    line = cap[:, :2]
    feet: list[np.ndarray | None] = [None, None]
    for e in (0, -1):
        tip = points[e, :2]
        inwards = next((c for c in (line, line[::-1]) if np.linalg.norm(c[0] - tip) <= _TOL.coincident), None)
        if inwards is None or not webs:
            continue
        mid, thickness = min(((m[:, :2], w) for m, w in webs), key=lambda it: np.linalg.norm(_to_polyline(tip[None], it[0])))
        if _stops_in(inwards, mid, thickness):
            ends = mid[[0, -1]]  # the web's foot on the cap's side is the one nearer the cap
            feet[e] = ends[int(np.linalg.norm(_to_polyline(ends, line), axis=1).argmin())]
    return feet[0], feet[1]


def only_past_the_foot(host_points: np.ndarray, feet: tuple[np.ndarray | None, np.ndarray | None]) -> bool:
    """Whether a bond runs from a web's foot to the projection of a cap's end that stops in that web: no cap is there (BG-317)."""
    return any(foot is not None and np.linalg.norm(host_points[other, :2] - foot) <= _TOL.gap
               for foot, other in zip(feet, (-1, 0)))


__all__ = [
    "ROUNDOFF_STEP",
    "feet_where_it_stops",
    "offset_measure",
    "offset_moments",
    "only_past_the_foot",
    "outer_graph",
    "parse_number",
    "segment_param",
    "unit_rows",
]


#: x steps at or below this are round-off repeats of one point, dropped when a curve is
#: tabulated as y(x) (the value the aerofoil tables have always used)
ROUNDOFF_STEP = 1e-14


def outer_graph(curve: np.ndarray, outer: float) -> np.ndarray:
    """A curve in the plane as a y(x) table: x increasing, one y per x.

    Where the curve's x never decreases, the table is the curve itself (with
    repeated x dropped), so an aerofoil drawn that way is stored exactly as before
    BG-184. Where it turns back, each x in the stretch it turns back over takes the
    outermost of the curve's crossings there: the largest y for an upper side
    (``outer=1``), the smallest for a lower side (``outer=-1``). Sorting the samples
    by x instead would interleave the branches and fold the outline (BG-184).

    Parameters
    ----------
    curve : ndarray, shape (n, 2)
        Points ``(x, y)`` in the order they are drawn.
    outer : float
        ``1.0`` keeps the largest y where the curve turns back, ``-1.0`` the smallest.

    Returns
    -------
    ndarray, shape (m, 2)
        The table, x strictly increasing (steps above :data:`ROUNDOFF_STEP`).
    """
    c = np.asarray(curve, float)
    x, y = c[:, 0], c[:, 1]
    dx = np.diff(x)
    if np.all(dx >= 0.0):
        keep = np.concatenate([[True], dx > ROUNDOFF_STEP])
        return c[keep]
    back = np.flatnonzero(dx < 0.0)
    touched = np.concatenate([back, back + 1])
    lo, hi = float(x[touched].min()), float(x[touched].max())
    # the curve is single-valued in x outside [lo, hi]: it passes x < lo once on the way
    # out and x > hi once on the way in
    grid = np.unique(x[(x >= lo) & (x <= hi)])
    xa, xb, ya, yb = x[:-1], x[1:], y[:-1], y[1:]
    seg_lo, seg_hi = np.minimum(xa, xb), np.maximum(xa, xb)
    live = (seg_hi >= lo) & (seg_lo <= hi)
    xa, xb, ya, yb, seg_lo, seg_hi = xa[live], xb[live], ya[live], yb[live], seg_lo[live], seg_hi[live]
    best = np.full(grid.size, -np.inf)
    step = 512
    for k in range(0, grid.size, step):
        g = grid[k:k + step, None]
        inside = (g >= seg_lo) & (g <= seg_hi)
        span = xb - xa
        flat = span == 0.0
        t = np.where(flat, 0.0, (g - xa) / np.where(flat, 1.0, span))
        yy = np.where(flat, np.maximum(outer * ya, outer * yb), outer * (ya + t * (yb - ya)))
        best[k:k + step] = np.max(np.where(inside, yy, -np.inf), axis=1)
    env = np.column_stack([grid, outer * best])
    table = np.vstack([c[x < lo], env, c[x > hi]])
    table = table[np.argsort(table[:, 0], kind="stable")]
    keep = np.concatenate([[True], np.diff(table[:, 0]) > ROUNDOFF_STEP])
    return table[keep]
