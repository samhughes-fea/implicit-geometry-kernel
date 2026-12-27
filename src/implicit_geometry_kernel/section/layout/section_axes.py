"""
Chord-frame reference stations for structural family B (single-band caps).

Pitching-axis and max-thickness loci are geometric only — not elastic/shear axes.
"""

from __future__ import annotations

import numpy as np

from implicit_geometry_kernel.sdf import AirfoilSDF


def pitch_axis_x_from_le(airfoil: AirfoilSDF, fraction: float) -> float:
    """Chordwise x at ``fraction * chord`` measured from the leading edge.

    Uses ``airfoil.leading_edge[0]`` as LE x when available; otherwise falls back
    to ``min(vertices[:,0])``.
    """
    le = getattr(airfoil, "leading_edge", None)
    le_x = float(le[0]) if le is not None else float(np.min(airfoil.vertices[:, 0]))
    return le_x + float(fraction) * float(airfoil.chord)

#: share below the largest thickness of the samples that place the maximum (R5.13)
_NEAR_MAXIMUM = 0.02


def max_thickness_chord_x(airfoil: AirfoilSDF, n_points: int = 200) -> float:
    """Chord station where the vertical thickness is maximal (R5.13).

    The outline is a polygon, so its largest thickness is at a vertex, and which one
    changes from section to section where the thickness is nearly level: a cap centred
    there moved along a tapered blade in jumps (SG-048). The maximum is that of the
    cubic fitted by least squares to the samples within 2 % of the largest. Each has
    its height above that level as its weight, so a sample enters and leaves with none
    and the station moves smoothly with the section.
    """
    x, t = (np.asarray(q, float) for q in airfoil.thickness_distribution(n_points=n_points))
    i = int(np.argmax(t))
    if not t[i] > 0.0:
        return float(x[i])
    weight = np.maximum(t / t[i] - (1.0 - _NEAR_MAXIMUM), 0.0)
    # the run of samples about the largest (an outline can come near it again elsewhere)
    below = np.flatnonzero(weight[:i] <= 0.0)
    above = np.flatnonzero(weight[i:] <= 0.0)
    lo = int(below[-1]) + 1 if below.size else 0
    hi = i + int(above[0]) if above.size else len(t)
    if hi - lo < 5:
        return float(x[i])   # a peak the samples do not resolve
    scale = float(x[hi - 1] - x[lo])
    u = (x[lo:hi] - x[i]) / scale
    c = np.polynomial.polynomial.polyfit(u, t[lo:hi] / t[i], 3, w=np.sqrt(weight[lo:hi]))
    # the cubic's maximum: the root of c1 + 2 c2 u + 3 c3 u^2 where it curves down, in the
    # form that holds as c3 goes to nothing
    under = c[2] * c[2] - 3.0 * c[1] * c[3]
    if not (under > 0.0 and c[2] < 0.0):
        return float(x[i])
    top = float(c[1] / (-c[2] + np.sqrt(under)))
    return float(x[i]) + scale * top if u[0] <= top <= u[-1] else float(x[i])
