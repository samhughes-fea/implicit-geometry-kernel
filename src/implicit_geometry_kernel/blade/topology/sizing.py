"""In-plane size field ``h`` on skin-mid / web polylines (CSG viz first).

Pinned keys stay put. Counts follow ``h``; this module does not author ``n_chord``.
"""
from __future__ import annotations

import numpy as np

from implicit_geometry_kernel._numeric import unit_rows

H_MAX_OVER_C = 0.04
EPS_OVER_C = 0.0015
H_MIN_OVER_T = 0.125
KAPPA_FLOOR = 1e-12


def station_live_thickness(cut) -> float:
    """Thinnest live skin or web gauge at the station (caps are partitions)."""
    ts = [
        float(w.thickness)
        for w in cut.walls
        if w.kind in ("skin", "web") and float(w.thickness) > 0.0
    ]
    return min(ts) if ts else 0.0


def size_field_h(kappa, chord: float, t: float) -> np.ndarray:
    """``h = max(h_min, min(h_max, sagitta))`` at each sample.

    ``t/4`` is the wall-meta quadtree ``min_cell``, not a midline spacing cap.
    Putting it in ``min(...)`` forces ~1 mm nodes and swamps sagitta / ``h_max``.
    """
    kappa = np.asarray(kappa, float)
    c = max(float(chord), 1e-12)
    t = max(float(t), 0.0)
    h_max = H_MAX_OVER_C * c
    h_sagitta = np.sqrt(8.0 * (EPS_OVER_C * c) / np.maximum(kappa, KAPPA_FLOOR))
    h_min = t * H_MIN_OVER_T if t > 0.0 else 0.0
    return np.maximum(h_min, np.minimum(h_max, h_sagitta))


def polyline_kappa(pts: np.ndarray) -> np.ndarray:
    """Discrete curvature ``|dθ|/ds`` at vertices of an open polyline."""
    xy = np.asarray(pts, float)[:, :2]
    n = len(xy)
    kap = np.zeros(n)
    if n < 3:
        return kap
    dxy = np.diff(xy, axis=0)
    seg = np.linalg.norm(dxy, axis=1)
    tang = unit_rows(dxy, what="polyline segment")
    cross = tang[:-1, 0] * tang[1:, 1] - tang[:-1, 1] * tang[1:, 0]
    dot = np.clip(np.sum(tang[:-1] * tang[1:], axis=1), -1.0, 1.0)
    dtheta = np.arctan2(cross, dot)
    ds = 0.5 * (seg[:-1] + seg[1:])
    kap[1:-1] = np.abs(dtheta) / ds
    kap[0] = kap[1]
    kap[-1] = kap[-2]
    return kap


#: Arc length, as a fraction of chord, over which the sizing curvature is measured.
KAPPA_WINDOW = 0.02


def window_kappa(pts: np.ndarray, window: float) -> np.ndarray:
    """Curvature at each point as the tangent turn over ``window`` metres of arc, divided by it.

    A nose of radius well above ``window`` gives its true curvature. A single
    kinked vertex (a midline offset step, a polyline glitch) gives only its
    angle over ``window``, not over one tiny segment, so it does not shrink the
    mesh there.
    """
    xy = np.asarray(pts, float)[:, :2]
    d = np.diff(xy, axis=0)
    seg = np.linalg.norm(d, axis=1)
    keep = seg > 1e-15
    if keep.sum() < 2:
        return np.zeros(len(xy))
    s = np.concatenate([[0.0], np.cumsum(seg)])
    mid = 0.5 * (s[:-1] + s[1:])[keep]
    theta = np.unwrap(np.arctan2(d[keep, 1], d[keep, 0]))
    half = 0.5 * float(window)
    lo = np.clip(s - half, mid[0], mid[-1])
    hi = np.clip(s + half, mid[0], mid[-1])
    turn = np.abs(np.interp(hi, mid, theta) - np.interp(lo, mid, theta))
    return np.divide(turn, hi - lo, out=np.zeros_like(turn), where=hi - lo > 1e-12)


#: How fast the local edge may grow along a run, per metre of arc (graded sizing).
GRADING = 0.25


#: A turn of this many degrees at one vertex is a corner of the outline, not a sample of a curve.
_CORNER_TURN = 30.0


def _past_a_corner(pts: np.ndarray, stub: float) -> tuple[int, int]:
    """The first and last vertex of an open run without an end piece past a corner that is at most ``stub`` metres long."""
    xy = np.asarray(pts, float)[:, :2]
    skip = []
    for side in (xy, xy[::-1]):
        d = np.diff(side, axis=0)
        at = np.cumsum(np.linalg.norm(d, axis=1))
        found = 0
        for i in range(1, int(np.count_nonzero(at <= stub)) + 1):
            if i < len(d) and np.any(d[i - 1]) and np.any(d[i]):
                turn = np.arctan2(d[i - 1, 0] * d[i, 1] - d[i - 1, 1] * d[i, 0], d[i - 1] @ d[i])
                found = i if abs(np.degrees(turn)) > _CORNER_TURN else found
        skip.append(found)
    return skip[0], len(xy) - 1 - skip[1]


def graded_edge(pts: np.ndarray, h: float, chord: float | None, stub: float = 0.0) -> np.ndarray:
    """Target edge at each point of an open run: ``h``, or the sagitta edge where shorter, graded.

    On a skin run (``chord`` given) the local edge is the smaller of ``h`` and
    ``sqrt(8 EPS_OVER_C c / kappa)``, with ``kappa`` from :func:`window_kappa`.
    It then grows by at most :data:`GRADING` per metre of arc away from each
    short edge, so a nose or trailing-edge corner refines its neighbourhood and
    not the whole run. Both shell meshers use this rule.

    ``stub``, in metres, is the longest end piece past a corner that is left out
    of the curvature: the half of a blunt face too low for a closing wall of its
    own (R9 Section 3.3). A turn onto it is a corner, which one chord may cut by
    at most ``stub``, and no edge length makes it smooth.
    """
    pts = np.asarray(pts, float)
    edge = np.full(len(pts), float(h))
    if chord is None or chord <= 0.0 or len(pts) < 3:
        return edge
    seg = np.linalg.norm(np.diff(pts[:, :2], axis=0), axis=1)
    a, b = _past_a_corner(pts, float(stub)) if stub > 0.0 else (0, len(pts) - 1)
    kap = np.zeros(len(pts))
    if b - a >= 2:
        kap[a:b + 1] = window_kappa(pts[a:b + 1], KAPPA_WINDOW * float(chord))
    with np.errstate(divide="ignore"):
        sag = np.where(kap > KAPPA_FLOOR,
                       np.sqrt(8.0 * EPS_OVER_C * float(chord) / np.maximum(kap, KAPPA_FLOOR)), np.inf)
    edge = np.minimum(edge, sag)
    for i in range(1, len(edge)):  # grade forwards, then backwards
        edge[i] = min(edge[i], edge[i - 1] + GRADING * seg[i - 1])
    for i in range(len(edge) - 2, -1, -1):
        edge[i] = min(edge[i], edge[i + 1] + GRADING * seg[i])
    return edge


def edge_measure(pts: np.ndarray, h: float, chord: float | None) -> np.ndarray:
    """``W`` at each point: how many :func:`graded_edge` edges fit from the run start to it.

    ``W[-1]`` is the run's edge count before rounding; equal steps in ``W``
    give the node spacing.
    """
    pts = np.asarray(pts, float)
    if len(pts) < 2:
        return np.zeros(len(pts))
    seg = np.linalg.norm(np.diff(pts[:, :2], axis=0), axis=1)
    density = 1.0 / graded_edge(pts, h, chord)
    return np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * seg)])


def resample_open_h(pts: np.ndarray, chord: float, t: float) -> np.ndarray:
    """Arc-length resample with local spacing ``≈ h``. Endpoints are kept."""
    pts = np.asarray(pts, float)
    if len(pts) == 0:
        return np.zeros((2, 3))
    if pts.ndim != 2:
        raise ValueError("points must be (n, d)")
    if pts.shape[1] == 2:
        pts = np.column_stack([pts, np.zeros(len(pts))])
    if len(pts) == 1:
        return np.repeat(pts[:1], 2, axis=0)
    seg = np.linalg.norm(np.diff(pts[:, :2], axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    if s[-1] <= 1e-15:
        out = np.repeat(pts[:1], 2, axis=0)
        out[-1] = pts[-1]
        return out
    h = size_field_h(polyline_kappa(pts), chord, t)
    if np.any(h <= 0.0):
        raise ValueError("the size field has a non-positive target length")
    inv = 1.0 / h
    weight = np.concatenate([[0.0], np.cumsum(0.5 * (inv[:-1] + inv[1:]) * seg)])
    n = max(2, int(np.ceil(float(weight[-1]) - 1e-12)) + 1)
    u = np.linspace(0.0, float(weight[-1]), n)
    out = np.empty((n, pts.shape[1]))
    for d in range(pts.shape[1]):
        out[:, d] = np.interp(u, weight, pts[:, d])
    out[0] = pts[0]
    out[-1] = pts[-1]
    return out
