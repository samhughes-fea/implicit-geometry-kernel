"""Frames along the blade reference axis and their Darboux vector (initial curvature and twist).

The reference axis is the line through every section's pitch-axis point,
``r(z) = (offset_x(z), offset_y(z), z)``: straight for a plain blade, bent by
prebend and sweep offsets. Each section lies in a plane of constant ``z``;
its chord direction is turned by the section's placement twist.

At each requested ``z`` the frame ``R = [e1 e2 e3]`` has ``e3`` the unit
tangent of the axis, ``e1`` the chord direction (leading edge to trailing
edge, as placed) projected normal to ``e3``, and ``e2 = e3 x e1``. Its rate of
change along the axis arc length ``s`` defines the Darboux vector

``kappa_0 = axial(R^T dR/ds)``,

the initial curvature and twist of a geometrically exact beam, in the frame
itself: ``kappa_0[2]`` is the twist rate (rad/m) and ``kappa_0[0:2]`` the
bending curvatures (1/m). Geometry only (decision 0001).

Derivatives are central differences of ``h`` metres taken inside the
station bay that holds ``z``, so a kink of a piecewise-linear law at a
station is not smeared across it; a linear law within a bay is
differentiated to round-off.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np


@dataclass(frozen=True)
class AxisFrames:
    """Frames and Darboux vectors along the reference axis.

    Attributes
    ----------
    z:
        Span positions, ``(n,)``.
    point:
        Axis point ``r(z)``, ``(n, 3)``.
    frame:
        ``(n, 3, 3)``, rows ``e1`` (chord direction), ``e2``, ``e3`` (axis tangent).
    kappa:
        Darboux vector in the frame, ``(n, 3)``: bending curvatures about
        ``e1`` and ``e2`` (1/m) and the twist rate about ``e3`` (rad/m).
    ds_dz:
        Axis arc length per unit z, ``(n,)``.
    """

    z: np.ndarray
    point: np.ndarray
    frame: np.ndarray
    kappa: np.ndarray
    ds_dz: np.ndarray


def _state(geo, z: float) -> tuple[np.ndarray, np.ndarray]:
    _, twist, _, offset, _ = geo.interpolate(float(z))
    placed = geo._placement_twist(float(twist)) if hasattr(geo, "_placement_twist") else float(twist)
    tau = np.radians(placed)
    point = np.array([float(offset[0]), float(offset[1]), float(z)])
    chord = np.array([np.cos(tau), -np.sin(tau), 0.0])  # the local +x (towards the TE) as placed
    return point, chord


def _frame(point_m, point_p, chord, h2: float) -> np.ndarray:
    t = (point_p - point_m) / h2
    e3 = t / np.linalg.norm(t)
    e1 = chord - (chord @ e3) * e3
    e1 = e1 / np.linalg.norm(e1)
    return np.stack([e1, np.cross(e3, e1), e3])


def reference_axis_frames(geo, zs: Sequence[float], *, h: float | None = None) -> AxisFrames:
    """Frames and Darboux vectors of the blade reference axis at ``zs``.

    Parameters
    ----------
    geo:
        A blade (``BladeGeometry``).
    zs:
        Span positions inside the blade.
    h:
        Difference step in metres (default: 1e-4 of the blade length, and at
        most a quarter of the bay holding each ``z``).
    """
    zst = np.asarray([s.z for s in geo.stations], float)
    zq = np.asarray(zs, float).ravel()
    if zq.size and (zq.min() < zst[0] - 1e-12 or zq.max() > zst[-1] + 1e-12):
        raise ValueError("zs must lie inside the blade's stations")
    length = float(zst[-1] - zst[0])
    base = 1e-4 * length if h is None else float(h)
    n = zq.size
    point = np.empty((n, 3))
    frame = np.empty((n, 3, 3))
    kappa = np.empty((n, 3))
    ds_dz = np.empty(n)
    for i, z in enumerate(zq):
        k = int(np.clip(np.searchsorted(zst, z, side="right") - 1, 0, zst.size - 2))
        lo, hi = float(zst[k]), float(zst[k + 1])
        step = min(base, 0.25 * (hi - lo))
        zc = float(np.clip(z, lo + 2 * step, hi - 2 * step)) if hi - lo > 4 * step else 0.5 * (lo + hi)
        # Frames at zc - step and zc + step, each from its own central difference.
        samples = {}
        for off in (-2, -1, 0, 1, 2):
            samples[off] = _state(geo, zc + off * step)
        f_m = _frame(samples[-2][0], samples[0][0], samples[-1][1], 2 * step)
        f_p = _frame(samples[0][0], samples[2][0], samples[1][1], 2 * step)
        p0, c0 = _state(geo, float(z))
        pm, _ = _state(geo, max(lo, float(z) - step))
        pp, _ = _state(geo, min(hi, float(z) + step))
        f0 = _frame(pm, pp, c0, (min(hi, float(z) + step) - max(lo, float(z) - step)))
        dz_ds = 1.0 / np.linalg.norm((samples[1][0] - samples[-1][0]) / (2 * step))
        d_frame = (f_p.T - f_m.T) / (2 * step) * dz_ds  # dR/ds, columns e1 e2 e3
        w = f0 @ d_frame  # R^T dR/ds with R = f0.T
        w = 0.5 * (w - w.T)
        kappa[i] = (w[2, 1], w[0, 2], w[1, 0])
        point[i], frame[i], ds_dz[i] = p0, f0, 1.0 / dz_ds
    return AxisFrames(zq.copy(), point, frame, kappa, ds_dz)


__all__ = ["AxisFrames", "reference_axis_frames"]
