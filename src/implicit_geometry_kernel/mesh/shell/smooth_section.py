"""Smooth section curves for the partition mesher (decision 0017, plan item L4b).

With ``section_curve="spline"`` the partition mesher puts every station node on
a smooth curve instead of the section's polyline mid-lines:

* the skin loop at each station is one closed C2 spline through the loop's own
  vertices (:class:`~implicit_geometry_kernel.sdf.shapes.smooth_curve.SmoothCurve`),
  split only at corners such as a sharp trailing edge, so it stays smooth
  across partition boundaries;
* each web or stringer mid-line is a spline through its own vertices (a
  straight web is a line), continued along its end tangent;
* each web foot is the point where the two curves meet, found by Newton's
  method on the two stacked signed-distance fields with their analytic
  gradients (:func:`~implicit_geometry_kernel.sdf.solve.intersect_fields`).

The loop's spline is checked knot by knot (leave one out); a loop too sparse to
spline without inventing shape raises :class:`UnderSampledSection`, or warns
with ``sampling="flag"``.
"""

from __future__ import annotations

import warnings
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.section_curves import (
    CurveSampling,
    SmoothCurve,
    foot_on_both,
    member_curve,
    ring_curve,
)

#: Values of ``section_curve``.
SECTION_CURVES = ("polyline", "spline")


class UnderSampledSection(ValueError):
    """A section loop's points are too sparse to spline (leave-one-out check failed)."""


def check_curve(curve: SmoothCurve, *, rtol: float, sampling: str, where: str) -> CurveSampling:
    """Leave-one-out check of ``curve``: raise or warn when a knot is off by more than the tolerance."""
    if sampling not in ("raise", "flag"):
        raise ValueError(f'section_sampling must be "raise" or "flag", got {sampling!r}')
    report = curve.sampling(rtol=rtol)
    if not report.ok:
        s, err = report.worst
        msg = (f"{where}: the section loop is too sparse to spline; dropping the knot at s = {s:.4g} m "
               f"moves the curve {err:.3g} m (tolerance {report.tolerance:.3g} m). Give the section more "
               f"points, raise section_rtol, or pass section_sampling=\"flag\"")
        if sampling == "raise":
            raise UnderSampledSection(msg)
        warnings.warn(msg, stacklevel=3)
    return report


def station_ring_points(graph: Any) -> np.ndarray:
    """The skin loop's vertices of a section's shell graph, in loop order, as one closed ring."""
    from implicit_geometry_kernel.mesh.shell.partition_mesh import _flipped, _graph_signature, _station_loop

    chain = _graph_signature(graph)[0]
    return _station_loop(graph, _flipped(graph), chain, 1.0, 1.0).points


__all__ = [
    "SECTION_CURVES",
    "UnderSampledSection",
    "check_curve",
    "foot_on_both",
    "member_curve",
    "ring_curve",
    "station_ring_points",
]
