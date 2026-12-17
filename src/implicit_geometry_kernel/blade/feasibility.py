"""Feasibility margins of a blade section, signed and in metres (decision 0033, rule 7).

A section that cannot be built is refused, never folded. Each limit the section
builder refuses on is given here as a signed margin in metres: positive is the
room left, negative is how far past the limit the request is. A design loop reads
the same number as a constraint, and a caller can see which limit bites before
building the cut. The margins are measured on the outer mould line and the
blade's own gauges, so they exist where the cut does not.

Limits (``FeasibilityMargin.limit``):

``skin_closure``
    The largest circle inside the outer mould line, radius minus the thickest skin
    gauge. Negative: the inward offset of the skin is empty, the skin closes the
    section everywhere (``InfeasibleSectionGeometry`` from the section builder).
``web_intercept``
    For each web, the length of its line between the two skin inner faces: the line
    between the outer-mould-line points at its feet, less each side's skin depth
    along the line (``t / |n . d|`` for the surface normal ``n`` and web direction
    ``d``, exact where the surface is straight across the foot), on whichever of the
    web's two faces is shorter. Negative: the web does not fit between the skins and
    the layout resolution drops it or refuses.
``web_gap``
    For each pair of neighbouring webs, the clear distance between their faces: the
    smaller of the two feet's chordwise distances less half of each web's thickness.
    Negative: the webs overlap.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np

from implicit_geometry_kernel._numeric import segment_param

from implicit_geometry_kernel.contract.errors import InfeasibleSectionGeometry

#: the limits :func:`feasibility_margins` measures
LIMITS = ("skin_closure", "web_intercept", "web_gap")


@dataclass(frozen=True)
class FeasibilityMargin:
    """One limit at one span position.

    ``margin_m`` is signed, in metres: positive is room left, negative is how far
    past the limit the request is. ``where`` names the member (a web, a pair of
    webs, or ``"section"``).
    """

    limit: str
    z: float
    margin_m: float
    where: str = "section"

    @property
    def feasible(self) -> bool:
        """True where the margin is not negative."""
        return self.margin_m >= 0.0


@dataclass(frozen=True)
class FeasibilityMargins:
    """The margins of one section (:func:`feasibility_margins`)."""

    z: float
    margins: tuple[FeasibilityMargin, ...]

    def __iter__(self):
        return iter(self.margins)

    def __len__(self) -> int:
        return len(self.margins)

    @property
    def worst(self) -> FeasibilityMargin | None:
        """The smallest margin, or ``None`` when there is none."""
        return min(self.margins, key=lambda m: m.margin_m) if self.margins else None

    @property
    def feasible(self) -> bool:
        """True when no margin is negative."""
        return all(m.feasible for m in self.margins)

    def of(self, limit: str) -> tuple[FeasibilityMargin, ...]:
        """The margins of one limit."""
        if limit not in LIMITS:
            raise ValueError(f"unknown limit {limit!r}; one of {LIMITS}")
        return tuple(m for m in self.margins if m.limit == limit)

    def as_array(self) -> np.ndarray:
        """The margins in order, metres (a design loop's constraint vector)."""
        return np.array([m.margin_m for m in self.margins], dtype=float)


# --- geometry on the outer mould line -----------------------------------------------------


def _polyline(x: np.ndarray, upper: np.ndarray, lower: np.ndarray, chord: float) -> np.ndarray:
    """Closed outline in metres: suction side TE to LE, pressure side LE to TE."""
    up = np.column_stack([x, upper])[::-1]
    lo = np.column_stack([x, lower])[1:]
    return np.vstack([up, lo]) * float(chord)


def _distance_to_outline(points: np.ndarray, outline: np.ndarray) -> np.ndarray:
    """Distance from each point to the closed outline's segments."""
    a = outline
    b = np.roll(outline, -1, axis=0)
    ab = b - a
    len2 = np.einsum("ij,ij->i", ab, ab)
    p = points[:, None, :]
    t = segment_param(np.einsum("kij,ij->ki", p - a[None], ab), len2[None])
    foot = a[None] + t[..., None] * ab[None]
    return np.min(np.linalg.norm(p - foot, axis=2), axis=1)


def inscribed_radius(x, upper, lower, chord: float, *, n: int = 401) -> float:
    """Radius of the largest circle inside the outline, metres.

    The centre is searched on the mid-line between the two surfaces (the medial
    axis of a section whose thickness varies slowly), then refined by golden-section
    search on the best interval. Exact for a circle and for a slab.
    """
    x = np.asarray(x, float)
    upper = np.asarray(upper, float)
    lower = np.asarray(lower, float)
    outline = _polyline(x, upper, lower, chord)

    def radius(xs: np.ndarray) -> np.ndarray:
        mid = 0.5 * (np.interp(xs, x, upper) + np.interp(xs, x, lower))
        pts = np.column_stack([xs, mid]) * float(chord)
        return _distance_to_outline(pts, outline)

    xs = np.linspace(float(x[0]), float(x[-1]), int(n))
    r = radius(xs)
    i = int(np.argmax(r))
    lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]
    g = 0.5 * (np.sqrt(5.0) - 1.0)
    for _ in range(40):
        a = hi - g * (hi - lo)
        b = lo + g * (hi - lo)
        ra, rb = radius(np.array([a, b]))
        if ra >= rb:
            hi = b
        else:
            lo = a
    return float(max(r[i], radius(np.array([0.5 * (lo + hi)]))[0]))


def _surface_point_and_normal(x, y, frac: float, chord: float, side: str):
    """OML point (metres) at chord fraction ``frac`` on one side and the unit inward normal."""
    eps = 1e-4
    f0 = float(np.clip(frac - eps, x[0], x[-1]))
    f1 = float(np.clip(frac + eps, x[0], x[-1]))
    p = np.array([frac, float(np.interp(frac, x, y))]) * chord
    tangent = (np.array([f1, float(np.interp(f1, x, y))]) - np.array([f0, float(np.interp(f0, x, y))])) * chord
    tangent /= max(float(np.linalg.norm(tangent)), 1e-300)
    normal = np.array([-tangent[1], tangent[0]])  # left of LE -> TE: +y
    if side == "suction":
        normal = -normal  # into the section from the suction side
    return p, normal


def _scalar_gauge(value, z: float) -> float:
    v = value(z) if callable(value) else value
    arr = np.atleast_1d(np.asarray(v, dtype=float))
    return float(np.max(arr)) if arr.size else 0.0


def _web_gauges(geo, z: float, n: int) -> list[float]:
    v = geo._web(z) if callable(geo._web) else geo._web
    arr = np.atleast_1d(np.asarray(v, dtype=float))
    if arr.size == 1:
        return [float(arr[0])] * n
    return [float(t) for t in arr[:n]] + [float(arr[-1])] * max(0, n - arr.size)


def _web_feet(geo, z: float, chord: float, pitch: float, x, upper, lower):
    """Each live web's ``(suction, pressure)`` chord fractions, as the section builder places it."""
    from implicit_geometry_kernel.blade.loft.loft_cut import _tilted_feet

    layout = geo._layout_at(z)
    fracs = tuple(float(f) for f in getattr(layout, "web_chord_fracs", ()) or ())
    feet = geo._web_feet_at(z)
    pitch_m = geo._pitch_metres_at(z)
    if pitch_m is not None and pitch_m and isinstance(pitch_m[0], tuple):
        feet = tuple((float(pitch) + float(a) / chord, float(pitch) + float(b) / chord) for a, b in pitch_m)
    tilt = geo._web_tilts_at(z)
    if feet is None and tilt is not None and any(abs(float(v)) > 1e-12 for v in tilt):
        if len(tilt) == 1 and len(fracs) != 1:
            tilt = tuple([tilt[0]] * len(fracs))
        feet = _tilted_feet(fracs, tilt, x, upper, lower, getattr(geo, "web_tilt_anchor", "chord"))
    if feet is None:
        offsets = None
        if pitch_m is not None:
            offsets = [(float(xm) + pitch * chord) for xm in pitch_m]
        elif getattr(geo, "web_offsets", None) is not None:
            offsets = [float(v) for v in geo.web_offsets]
        elif getattr(geo, "_web_x_from_pitch", None) is not None:
            offsets = [(float(xm) + pitch * chord) for xm in geo._web_x_from_pitch]
        if offsets is not None:
            fracs = tuple(v / chord for v in offsets)
        feet = tuple((f, f) for f in fracs)
    graph_webs = getattr(getattr(geo, "region_graph", None), "webs", ()) or ()
    absent = {int(w.index) for w in graph_webs if not w.active(z)}
    return [(i, (float(a), float(b))) for i, (a, b) in enumerate(feet) if i not in absent]


def _intercept(x, upper, lower, fs: float, fp: float, chord: float, t_skin: float) -> float:
    """Length of the line between the feet ``fs``, ``fp`` inside the two skins, metres."""
    lo, hi = float(x[0]), float(x[-1])
    if not (lo <= fs <= hi and lo <= fp <= hi):
        return -2.0 * t_skin
    ps, ns = _surface_point_and_normal(x, upper, fs, chord, "suction")
    pp, n_p = _surface_point_and_normal(x, lower, fp, chord, "pressure")
    d = pp - ps
    length = float(np.linalg.norm(d))
    if length <= 0.0:
        return -2.0 * t_skin
    d /= length
    depth = t_skin / max(abs(float(ns @ d)), 1e-12) + t_skin / max(abs(float(n_p @ d)), 1e-12)
    return length - depth


# --- the margins --------------------------------------------------------------------------


def feasibility_margins(geo, z: float) -> FeasibilityMargins:
    """Signed feasibility margins, metres, of the blade's section at span ``z``.

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    z : float
        Span position, inside the stations.

    Returns
    -------
    FeasibilityMargins
        ``skin_closure`` once, ``web_intercept`` per live web (``where`` is
        ``shear_web_<i>``) and ``web_gap`` per pair of neighbouring webs. See the
        module notes for what each measures. Nothing here builds the cut, so the
        margins exist (and are negative) where ``section_at`` refuses.
    """
    z = float(z)
    chord, _twist, pitch, _offset, (x, upper, lower) = geo.interpolate(z)
    chord = float(chord)
    pitch = float(pitch)
    x = np.asarray(x, float)
    upper = np.asarray(upper, float)
    lower = np.asarray(lower, float)
    t_skin = _scalar_gauge(geo._skin, z)
    out: list[FeasibilityMargin] = [
        FeasibilityMargin("skin_closure", z, inscribed_radius(x, upper, lower, chord) - t_skin),
    ]
    webs = _web_feet(geo, z, chord, pitch, x, upper, lower)
    gauges = _web_gauges(geo, z, max((i for i, _ in webs), default=-1) + 1)
    for i, (fs, fp) in webs:
        half = 0.5 * gauges[i] / chord
        margin = min(_intercept(x, upper, lower, fs + k * half, fp + k * half, chord, t_skin)
                     for k in (-1.0, 1.0))
        out.append(FeasibilityMargin("web_intercept", z, margin, f"shear_web_{i}"))
    order = sorted(webs, key=lambda w: w[1][0] + w[1][1])
    for (i, (as_, ap)), (j, (bs, bp)) in zip(order, order[1:]):
        clear = min(abs(bs - as_), abs(bp - ap)) * chord - 0.5 * (gauges[i] + gauges[j])
        out.append(FeasibilityMargin("web_gap", z, clear, f"shear_web_{i}|shear_web_{j}"))
    return FeasibilityMargins(z, tuple(out))


def check_feasible(geo, z: float) -> FeasibilityMargins:
    """:func:`feasibility_margins`, refusing a section with a negative margin.

    Raises
    ------
    InfeasibleSectionGeometry
        Naming the worst limit, with ``limit``, ``margin_m``, ``where`` and ``z`` set.
    """
    margins = feasibility_margins(geo, z)
    worst = margins.worst
    if worst is not None and not worst.feasible:
        raise InfeasibleSectionGeometry(
            f"section at z = {worst.z:g} m fails {worst.limit} at {worst.where} by "
            f"{-worst.margin_m:.4g} m",
            limit=worst.limit, margin_m=worst.margin_m, where=worst.where, z=worst.z,
        )
    return margins


def feasibility_along_span(geo, zs: Sequence[float]) -> list[FeasibilityMargins]:
    """:func:`feasibility_margins` at each ``z`` of ``zs``."""
    return [feasibility_margins(geo, float(z)) for z in zs]


__all__ = [
    "LIMITS",
    "FeasibilityMargin",
    "FeasibilityMargins",
    "check_feasible",
    "feasibility_along_span",
    "feasibility_margins",
    "inscribed_radius",
]
