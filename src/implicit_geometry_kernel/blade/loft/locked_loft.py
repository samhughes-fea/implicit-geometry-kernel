"""Zone-locked loft of ``ShellGraph`` runs: held counts and shared partition vertices.

Wave 2 already refuses to lerp missing names. This layer stops adjacent independent
resamples from inventing a second copy of each partition edge.

Authored region identity, ``map_vertex``, and figure loft live in
:mod:`implicit_geometry_kernel.blade.topology`. ``shared_loft_names`` stays here
as the Wave 2 event helper; ``write_mid_surfaces`` no longer joins on it alone.
"""

from __future__ import annotations



import numpy as np


LOFTABLE_SURFACES = frozenset({"skin", "web", "core", "insert"})


def arc_resample_open(pts: np.ndarray, n: int) -> np.ndarray:
    """Open polyline resample that keeps both endpoints (``n >= 2``)."""
    pts = np.asarray(pts, float)
    n = max(int(n), 2)
    if len(pts) == 0:
        return np.zeros((n, 3))
    if pts.ndim != 2:
        raise ValueError("points must be (n, d)")
    if np.allclose(pts[0], pts[-1]) and len(pts) > 2:
        pts = pts[:-1]
    if len(pts) == 1:
        out = np.repeat(pts[:1], n, axis=0)
        if out.shape[1] == 2:
            out = np.column_stack([out, np.zeros(n)])
        return out
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    if s[-1] <= 1e-15:
        out = np.repeat(pts[:1], n, axis=0)
        if out.shape[1] == 2:
            out = np.column_stack([out, np.zeros(n)])
        return out
    from implicit_geometry_kernel.blade.loft.span_place import resample_open_many

    out = resample_open_many(pts[None, :, :], n)[0]
    if out.shape[1] == 2:
        out = np.column_stack([out, np.zeros(len(out))])
    return out


__all__ = [
    "LOFTABLE_SURFACES",
    "arc_resample_open",
]
