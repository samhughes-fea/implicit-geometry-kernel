"""Design rates of labelled regions from the field alone, by Hadamard's formula (decision 0056, R4.36).

The region of label ``v`` in a labelled field is ``{G_v < 0}`` with the membership
function

    G_v = max(phi, -mu)  where the label is v,     G_v = max(phi, +mu)  elsewhere,

``phi`` the field and ``mu`` its label margin (``FieldSample.margin``): the region's
boundary is part zero set of ``phi`` and part label line ``{mu = 0}``. When a design
parameter ``p`` moves the field, a boundary point moves along the outward normal at

    V_n = -(dG_v/dp) / |grad G_v| ,

and the integral of any ``f`` over the region changes by the boundary integral of
``f V_n`` (Hadamard). Nothing is integrated over an area and no region is rebuilt:
the boundary is located once on a grid, and ``dG_v/dp`` is read at its points from the
fields at ``p - h`` and ``p + h``.

Comes in: three field trees (at ``p``, ``p + h`` and ``p - h``) and a box. Goes out: a
:class:`LabelRates`. Imports nothing from ``section`` or ``blade`` (decision 0002).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.sdf.analysis.gradient import GradientUnavailable, field_gradient
from implicit_geometry_kernel.sdf.analysis.labels import margin_gradient
from implicit_geometry_kernel.sdf.nodes import SDFNode

#: Spacing of a central difference over its length scale where round-off and truncation balance: the cube root of the unit round-off.
_DIFFERENCE = float(np.finfo(float).eps ** (1.0 / 3.0))


@dataclass(frozen=True)
class LabelRates:
    """``d/dp`` of the area and moments of every labelled region of a field.

    Attributes
    ----------
    labels : tuple of int
        The labels found inside the field's solid, ascending.
    area : numpy.ndarray
        ``(n_labels,)``: ``d/dp`` of each region's area.
    first : numpy.ndarray
        ``(n_labels, 2)``: ``d/dp`` of the integrals of ``x`` and of ``y``.
    second : numpy.ndarray
        ``(n_labels, 3)``: ``d/dp`` of the integrals of ``y^2``, ``x^2`` and ``x y``
        (second moments about the origin's axes).
    length : numpy.ndarray
        ``(n_labels,)``: the length of each region's boundary as located on the grid.
    gradient_method : str
        ``"analytic"``, or ``"difference"`` when the tree holds a node with no declared
        gradient and ``|grad G_v|`` was a central difference.
    """

    labels: tuple[int, ...]
    area: np.ndarray
    first: np.ndarray
    second: np.ndarray
    length: np.ndarray
    gradient_method: str = "analytic"

    def of(self, label: int) -> dict[str, Any]:
        """The rates of one label: ``area``, ``first``, ``second`` and ``length``."""
        i = self.labels.index(int(label))
        return {"area": float(self.area[i]), "first": self.first[i], "second": self.second[i],
                "length": float(self.length[i])}


def _membership(phi: np.ndarray, meta: np.ndarray, margin: Any, label: int, cap: float) -> np.ndarray:
    mu = np.minimum(np.asarray(margin, float), cap)
    return np.maximum(phi, np.where(meta == label, -mu, mu))


def _segments(xs: np.ndarray, ys: np.ndarray, G: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Mid-points ``(k, 2)`` and lengths ``(k,)`` of the zero contour of grid values, by marching triangles."""
    X, Y = np.meshgrid(xs, ys, indexing="xy")
    P = np.stack([X, Y], axis=-1)
    quad = [(slice(None, -1), slice(None, -1)), (slice(None, -1), slice(1, None)),
            (slice(1, None), slice(1, None)), (slice(1, None), slice(None, -1))]
    mids, lens = [], []
    for tri in ((0, 1, 2), (0, 2, 3)):
        p = [P[quad[c]].reshape(-1, 2) for c in tri]
        g = [G[quad[c]].ravel() for c in tri]
        for odd in range(3):
            a, b, c = odd, (odd + 1) % 3, (odd + 2) % 3
            hit = ((g[a] < 0.0) != (g[b] < 0.0)) & ((g[a] < 0.0) != (g[c] < 0.0))
            if not hit.any():
                continue
            ga, gb, gc = g[a][hit], g[b][hit], g[c][hit]
            pa, pb, pc = p[a][hit], p[b][hit], p[c][hit]
            e0 = pa + (ga / (ga - gb))[:, None] * (pb - pa)
            e1 = pa + (ga / (ga - gc))[:, None] * (pc - pa)
            mids.append(0.5 * (e0 + e1))
            lens.append(np.linalg.norm(e1 - e0, axis=1))
    if not mids:
        return np.zeros((0, 2)), np.zeros(0)
    return np.vstack(mids), np.concatenate(lens)


def _at(node: SDFNode, pts: np.ndarray, label: int, cap: float) -> np.ndarray:
    s = node.evaluate(pts)
    return _membership(s.phi, s.meta, s.margin, label, cap)


def _analytic_norm(node: SDFNode, pts: np.ndarray, label: int, cap: float) -> np.ndarray:
    phi, g_phi = field_gradient(node, pts)
    mu, g_mu = margin_gradient(node, pts)
    signed = np.where(node.evaluate(pts).meta == label, -1.0, 1.0)
    label_line = signed * np.minimum(mu, cap) > phi
    return np.linalg.norm(np.where(label_line[:, None], signed[:, None] * g_mu, g_phi), axis=1)


def _difference_norm(node: SDFNode, pts: np.ndarray, label: int, cap: float, eps: float) -> np.ndarray:
    g = np.zeros((len(pts), 2))
    for d in (0, 1):
        o = np.zeros(3)
        o[d] = eps
        g[:, d] = (_at(node, pts + o, label, cap) - _at(node, pts - o, label, cap)) / (2.0 * eps)
    return np.linalg.norm(g, axis=1)


def label_rates(node: SDFNode, plus: SDFNode, minus: SDFNode, step: float,
                bounds: tuple[float, float, float, float], *, n: int = 400, z: float = 0.0) -> LabelRates:
    """``d/dp`` of the area and moments of each labelled region, by Hadamard on the field's own boundaries.

    Parameters
    ----------
    node : implicit_geometry_kernel.sdf.SDFNode
        The labelled field at the parameter value ``p``.
    plus, minus : implicit_geometry_kernel.sdf.SDFNode
        The same tree built at ``p + step`` and ``p - step``, with the same labels.
    step : float
        The parameter step ``h``.
    bounds : tuple of float
        ``(x_min, x_max, y_min, y_max)`` of a box that holds the solid.
    n : int, optional
        Grid cells along the longer side of the box (default 400). The boundary is
        located to second order in the cell size, which must resolve the thinnest
        region.
    z : float, optional
        The plane of the points (default 0).

    Returns
    -------
    LabelRates
        Rates of area, first and second moments per label, and the boundary lengths.

    Notes
    -----
    The rates of the regions add up to the rates of the solid, since the label
    lines cancel in the sum. A label present at ``p`` and absent at ``p + step`` or
    ``p - step`` is a change of topology, across which no rate is defined; its
    membership there is positive everywhere and the difference is still formed, so
    check the labels of the three fields when a parameter can remove a member.
    """
    x0, x1, y0, y1 = (float(b) for b in bounds)
    h = max(x1 - x0, y1 - y0) / int(n)
    xs = np.linspace(x0, x1, max(int(np.ceil((x1 - x0) / h)), 2) + 1)
    ys = np.linspace(y0, y1, max(int(np.ceil((y1 - y0) / h)), 2) + 1)
    X, Y = np.meshgrid(xs, ys, indexing="xy")
    grid = np.column_stack([X.ravel(), Y.ravel(), np.full(X.size, float(z))])
    cap = float(np.hypot(x1 - x0, y1 - y0))
    s = node.evaluate(grid)
    labels = tuple(int(v) for v in np.unique(s.meta[s.phi < 0.0]))
    area, first, second, length = [], [], [], []
    method = "analytic"
    for label in labels:
        G = _membership(s.phi, s.meta, s.margin, label, cap).reshape(X.shape)
        mid, ds = _segments(xs, ys, G)
        if not len(ds):
            area.append(0.0)
            first.append((0.0, 0.0))
            second.append((0.0, 0.0, 0.0))
            length.append(0.0)
            continue
        pts = np.column_stack([mid, np.full(len(mid), float(z))])
        if method == "analytic":
            try:
                norm = _analytic_norm(node, pts, label, cap)
            except GradientUnavailable:
                method = "difference"
        if method == "difference":
            norm = _difference_norm(node, pts, label, cap, _DIFFERENCE * cap)
        rate = (_at(plus, pts, label, cap) - _at(minus, pts, label, cap)) / (2.0 * float(step))
        ok = norm > 0.0
        v = np.zeros(len(ds))
        v[ok] = -rate[ok] / norm[ok] * ds[ok]
        x, y = mid[:, 0], mid[:, 1]
        area.append(float(v.sum()))
        first.append((float((x * v).sum()), float((y * v).sum())))
        second.append((float((y * y * v).sum()), float((x * x * v).sum()), float((x * y * v).sum())))
        length.append(float(ds.sum()))
    return LabelRates(labels, np.array(area), np.array(first).reshape(-1, 2), np.array(second).reshape(-1, 3),
                      np.array(length), method)


__all__ = ["LabelRates", "label_rates"]
