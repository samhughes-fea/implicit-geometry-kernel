"""Curvature metric tensor for shell-mesh sizing, and element quality measured in it.

A flat element edge ``e`` on a surface deviates from it by about
``|e^T II e| / 8``. Holding that below a chordal tolerance ``eps`` asks for a
length ``sqrt(8 eps / |k(e)|)`` along each direction, which is the metric

``M = sum_i lambda_i d_i d_i^T``, ``lambda_i = max(|k_i| / (8 eps), 1 / h_max^2)``

in the tangent plane, with ``d_i`` the principal directions. An optional
aspect bound ``A`` raises the smaller eigenvalue to at least
``lambda_max / A^2``, so no element is asked to be more than ``A`` times longer
one way than the other. An edge ``e`` has metric length ``sqrt(e^T M e)``; a
mesh that conforms to ``M`` has every edge of metric length near 1.

The chordwise sagitta rule of the partition mesher (R9.4) is this metric
along the chord with ``eps = EPS_OVER_C c``; its span rule the metric along the
span. The metric also sees the mixed (twist) term of ``II``, which turns the
principal directions off ``t`` and ``z``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, ClassVar

import numpy as np

from implicit_geometry_kernel.mesh.shell.fields import surface_tensors


@dataclass(frozen=True)
class CurvatureMetric:
    """Metric tensors at sample points: eigenvalues ``lam`` (``(n, 2)``, 1/m^2) along ``d1``, ``d2`` (``(n, 3)``).

    ``d1``, ``d2`` and :attr:`matrix` are in ``xyz`` (``FIELD_FRAMES``, plan CR14).
    """

    FIELD_FRAMES: ClassVar[dict] = {
        "lam": (None, "scalar", "1/m^2"), "d1": ("xyz", "vector", "1"), "d2": ("xyz", "vector", "1"), "matrix": ("xyz", "tensor", "1/m^2"),
    }

    lam: np.ndarray
    d1: np.ndarray
    d2: np.ndarray

    @property
    def lengths(self) -> np.ndarray:
        """Target edge length along ``d1`` and ``d2``, ``(n, 2)``, metres."""
        return 1.0 / np.sqrt(self.lam)

    @property
    def matrix(self) -> np.ndarray:
        """The metric as a 3x3 tensor on the tangent plane, ``(n, 3, 3)``."""
        return (self.lam[:, 0, None, None] * np.einsum("ni,nj->nij", self.d1, self.d1)
                + self.lam[:, 1, None, None] * np.einsum("ni,nj->nij", self.d2, self.d2))

    def edge_length(self, edges: np.ndarray) -> np.ndarray:
        """Metric length ``sqrt(e^T M e)`` of edge vectors ``(n, 3)`` (one per sample) or ``(n, m, 3)``."""
        e = np.asarray(edges, float)
        if e.ndim == 2:
            e = e[:, None, :]
        a = np.einsum("nmi,ni->nm", e, self.d1)
        b = np.einsum("nmi,ni->nm", e, self.d2)
        out = np.sqrt(self.lam[:, 0, None] * a * a + self.lam[:, 1, None] * b * b)
        return out[:, 0] if np.asarray(edges).ndim == 2 else out


def curvature_metric(tensors: Any, *, eps: float, h_max: float, h_min: float = 0.0,
                     aspect_max: float | None = None) -> CurvatureMetric:
    """The chordal-error metric of :class:`~implicit_geometry_kernel.blade.patch.SurfaceTensors`.

    Parameters
    ----------
    tensors:
        Surface tensors at the sample points.
    eps:
        Chordal tolerance, metres.
    h_max, h_min:
        Longest and shortest target edge, metres.
    aspect_max:
        Largest ratio of target lengths at a point; ``None`` for no bound.
    """
    if eps <= 0.0 or h_max <= 0.0:
        raise ValueError("eps and h_max must be positive")
    k = np.column_stack([np.abs(tensors.k1), np.abs(tensors.k2)])
    lam = np.maximum(k / (8.0 * eps), 1.0 / h_max**2)
    if h_min > 0.0:
        lam = np.minimum(lam, 1.0 / h_min**2)
    if aspect_max is not None:
        if aspect_max < 1.0:
            raise ValueError("aspect_max must be at least 1")
        lam = np.maximum(lam, lam.max(axis=1, keepdims=True) / aspect_max**2)
    return CurvatureMetric(lam, tensors.d1, tensors.d2)


@dataclass(frozen=True)
class MetricQuality:
    """Each element's edges measured in the curvature metric at its centroid.

    ``element`` are the element ids measured (skin, web and stringer
    elements on a patch); ``longest`` and ``shortest`` their longest and
    shortest metric edge (1 is on target); ``aspect`` the ratio of the two,
    which is 1 for an element shaped as the metric asks, however stretched it
    is in metres.
    """

    element: np.ndarray
    longest: np.ndarray
    shortest: np.ndarray
    aspect: np.ndarray


def metric_quality(mesh, geo, *, eps: float, h_max: float, aspect_max: float | None = None,
                   n_t: int = 33) -> MetricQuality:
    """Measure every skin, web and stringer element of ``mesh`` in the curvature metric.

    The metric is :func:`curvature_metric` at each element's (t, z) centroid on
    its partition patch.
    """
    nodes = np.asarray(mesh.nodes, float)
    ids, longest, shortest = [], [], []
    for part in sorted({p for p, s in zip(mesh.partition, mesh.surface) if s in ("skin", "web", "stringer", "trailing_edge_bond")}):
        try:
            smp = surface_tensors(mesh, geo, partition=part, at="centroids", n_t=n_t)
        except ValueError as exc:
            from implicit_geometry_kernel.provenance import emit_event
            emit_event("fallback", "mesh.shell.sizing", "no surface tensors for this partition, so it is left out of the metric quality", error=str(exc))
            continue
        met = curvature_metric(smp.tensors, eps=eps, h_max=h_max, aspect_max=aspect_max)
        for row, i in enumerate(smp.element):
            p = nodes[list(mesh.elements[i])]
            e = np.roll(p, -1, axis=0) - p
            one = CurvatureMetric(met.lam[row:row + 1], met.d1[row:row + 1], met.d2[row:row + 1])
            lengths = one.edge_length(e[None])[0]
            ids.append(int(i))
            longest.append(float(lengths.max()))
            shortest.append(float(lengths.min()))
    lo, sh = np.asarray(longest), np.asarray(shortest)
    return MetricQuality(np.asarray(ids, int), lo, sh, np.divide(lo, sh, out=np.full_like(lo, np.inf), where=sh > 0.0))


__all__ = ["CurvatureMetric", "MetricQuality", "curvature_metric", "metric_quality"]
