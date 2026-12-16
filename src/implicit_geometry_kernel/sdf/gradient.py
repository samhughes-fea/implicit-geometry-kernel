"""Analytic in-plane gradients of SDF trees (decision 0048, plan row RB5).

:func:`field_gradient` returns ``phi`` and ``grad phi`` in ``(x, y)`` at fixed ``z``
for a node tree, from closed forms: a primitive's gradient is the unit vector from
its closest boundary point (or its constant normal), and each combinator applies its
own rule (``min``/``max`` take the active child's gradient, an offset keeps it, a
shell multiplies it by ``sign(phi)``, a rotation turns it back, a mean averages it).

Where the gradient does not exist (the exact centre of a circle, a point where two
children of a ``min`` tie with different gradients, a medial point of a polygon) a
one-sided value is returned: the active child's (the left one on a tie) or, at a
primitive's singular point, ``NaN``. No difference quotient is used anywhere.

A node whose field the kernel cannot see (an undeclared callable, a field offset by
an arbitrary function) raises :class:`GradientUnavailable`; declare its gradient with
:func:`declare_gradient`. Imports nothing from ``section`` or ``blade`` (decision 0002).
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
from numba import njit

from implicit_geometry_kernel.sdf.nodes.base import SDFNode
from implicit_geometry_kernel.sdf.nodes.csg import Intersect, Offset, Rotate, Shell, Slab, Subtract, Union
from implicit_geometry_kernel.sdf.nodes.lofted import LoftedPolygonSDF
from implicit_geometry_kernel.sdf.nodes.primitives import (
    Box,
    CallableField,
    Capsule,
    Circle,
    HalfPlane,
    OrientedBox,
    Polygon,
    RoundedBox,
)
from implicit_geometry_kernel.sdf.nodes.span import ComplementNode, LawOffsetNode, MaxNode, SpanIntervalNode
from implicit_geometry_kernel.sdf.nodes.tagged import (
    CallableSDF,
    FieldOffsetNode,
    MidSurfaceNode,
    PolylineBandSDF,
    PriorityUnionNode,
    TagNode,
    TrimNode,
)

_DECLARED = "_igk_gradient"
GradientFn = Callable[[np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray]]


class GradientUnavailable(NotImplementedError):
    """The tree holds a node whose gradient the kernel cannot form in closed form."""


def declare_gradient(node: Any, fn: GradientFn) -> Any:
    """Give an opaque leaf its analytic gradient; return the node.

    Parameters
    ----------
    node : implicit_geometry_kernel.sdf.SDFNode
        A callable leaf (``CallableField``, ``CallableSDF``).
    fn : collections.abc.Callable
        ``fn(x, y) -> (dphi/dx, dphi/dy)`` on 1-D arrays.

    Returns
    -------
    implicit_geometry_kernel.sdf.SDFNode
        ``node``, now carrying the gradient.
    """
    object.__setattr__(node, _DECLARED, fn)
    return node


@njit(cache=True)
def _closest_on_segments(px, py, ax, ay, bx, by):
    """For each point, the vector from its closest point on the segments to it, and the segment."""
    n, m = px.shape[0], ax.shape[0]
    dx = np.empty(n)
    dy = np.empty(n)
    seg = np.empty(n, np.int64)
    for i in range(n):
        best = np.inf
        for k in range(m):
            ex, ey = bx[k] - ax[k], by[k] - ay[k]
            wx, wy = px[i] - ax[k], py[i] - ay[k]
            ee = ex * ex + ey * ey
            t = 0.0 if ee == 0.0 else min(1.0, max(0.0, (wx * ex + wy * ey) / ee))
            rx, ry = wx - t * ex, wy - t * ey
            d2 = rx * rx + ry * ry
            if d2 < best:
                best = d2
                dx[i], dy[i], seg[i] = rx, ry, k
    return dx, dy, seg


def _unit(dx: np.ndarray, dy: np.ndarray) -> np.ndarray:
    r = np.hypot(dx, dy)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.column_stack([dx / r, dy / r])  # NaN where r == 0: the gradient's singular point


def _polygon_gradient(x: np.ndarray, y: np.ndarray, verts: np.ndarray, phi: np.ndarray) -> np.ndarray:
    v = np.asarray(verts, float)[:, :2]
    if np.allclose(v[0], v[-1]):
        v = v[:-1]
    w = np.roll(v, -1, axis=0)
    dx, dy, seg = _closest_on_segments(x, y, v[:, 0].copy(), v[:, 1].copy(), w[:, 0].copy(), w[:, 1].copy())
    g = _unit(dx, dy) * np.sign(phi)[:, None]
    on = np.hypot(dx, dy) == 0.0
    if np.any(on):  # on the boundary: the edge's outward normal
        area2 = float(np.dot(v[:, 0], w[:, 1]) - np.dot(w[:, 0], v[:, 1]))
        e = w[seg[on]] - v[seg[on]]
        nrm = np.column_stack([e[:, 1], -e[:, 0]]) * (1.0 if area2 > 0.0 else -1.0)
        g[on] = nrm / np.linalg.norm(nrm, axis=1, keepdims=True)
    return g


def _box_gradient(qx: np.ndarray, qy: np.ndarray, hw: float, hh: float) -> np.ndarray:
    """Gradient of the box SDF at local coordinates ``q``."""
    ax, ay = np.abs(qx) - hw, np.abs(qy) - hh
    sx, sy = np.where(qx < 0.0, -1.0, 1.0), np.where(qy < 0.0, -1.0, 1.0)
    out = (ax > 0.0) | (ay > 0.0)
    g = np.zeros((qx.size, 2))
    ox, oy = np.maximum(ax, 0.0), np.maximum(ay, 0.0)
    r = np.hypot(ox, oy)
    with np.errstate(invalid="ignore", divide="ignore"):
        g[out, 0] = (sx * ox / r)[out]
        g[out, 1] = (sy * oy / r)[out]
    inside = ~out
    use_x = ax >= ay
    g[inside & use_x, 0] = sx[inside & use_x]
    g[inside & ~use_x, 1] = sy[inside & ~use_x]
    return g


def _leaf(node: SDFNode, pts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    phi = node.evaluate(pts).phi
    x, y = pts[:, 0], pts[:, 1]
    if isinstance(node, Circle):
        return phi, _unit(x - node.cx, y - node.cy)
    if isinstance(node, HalfPlane):
        nrm = np.array([node.nx, node.ny], float)
        return phi, np.tile(nrm / np.linalg.norm(nrm), (len(x), 1))
    if isinstance(node, Box):
        return phi, _box_gradient(x - node.cx, y - node.cy, node.half_w, node.half_h)
    if isinstance(node, RoundedBox):
        r = node.r
        return phi, _box_gradient(x - node.cx, y - node.cy, node.half_w - r, node.half_h - r)
    if isinstance(node, OrientedBox):
        c, s = np.cos(node.angle), np.sin(node.angle)
        px, py = x - node.cx, y - node.cy
        gl = _box_gradient(c * px + s * py, -s * px + c * py, node.half_w, node.half_h)
        return phi, np.column_stack([c * gl[:, 0] - s * gl[:, 1], s * gl[:, 0] + c * gl[:, 1]])
    if isinstance(node, Capsule):
        ex, ey = node.bx - node.ax, node.by - node.ay
        t = np.clip(((x - node.ax) * ex + (y - node.ay) * ey) / (ex * ex + ey * ey), 0.0, 1.0)
        return phi, _unit(x - node.ax - t * ex, y - node.ay - t * ey)
    if isinstance(node, Polygon):
        return phi, _polygon_gradient(x, y, node._array, phi)
    if isinstance(node, PolylineBandSDF):
        v = node.vertices
        dx, dy, _ = _closest_on_segments(x, y, v[:-1, 0].copy(), v[:-1, 1].copy(), v[1:, 0].copy(), v[1:, 1].copy())
        return phi, _unit(dx, dy)
    if isinstance(node, LoftedPolygonSDF):
        g = np.empty((len(x), 2))
        z = np.round(pts[:, 2], 9)
        for zk in np.unique(z):
            m = z == zk
            g[m] = _polygon_gradient(x[m], y[m], node.polygon_at(float(zk)), phi[m])
        return phi, g
    raise GradientUnavailable(type(node).__name__)


def _pick(samples: list[tuple[np.ndarray, np.ndarray]], take_max: bool) -> tuple[np.ndarray, np.ndarray]:
    phi = np.stack([s[0] for s in samples])
    grad = np.stack([s[1] for s in samples])
    k = np.argmax(phi, axis=0) if take_max else np.argmin(phi, axis=0)
    cols = np.arange(phi.shape[1])
    return phi[k, cols], grad[k, cols]


def _grad(node: SDFNode, pts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    declared = getattr(node, _DECLARED, None)
    if declared is not None:
        gx, gy = declared(pts[:, 0], pts[:, 1])
        return node.evaluate(pts).phi, np.column_stack([np.asarray(gx, float), np.asarray(gy, float)])
    if isinstance(node, (Union, PriorityUnionNode)):
        return _pick([_grad(c, pts) for c in node.children()], take_max=False)
    if isinstance(node, (Intersect, MaxNode, TrimNode)):
        return _pick([_grad(c, pts) for c in node.children()], take_max=True)
    if isinstance(node, Subtract):
        pb, gb = _grad(node.base, pts)
        pc, gc = _grad(node.cutter, pts)
        return _pick([(pb, gb), (-pc, -gc)], take_max=True)
    if isinstance(node, ComplementNode):
        p, g = _grad(node.node, pts)
        return -p, -g
    if isinstance(node, (Offset, LawOffsetNode, TagNode)):
        (child,) = node.children()
        _, g = _grad(child, pts)
        return node.evaluate(pts).phi, g
    if isinstance(node, SpanIntervalNode):
        p, g = _grad(node.node, pts)
        phi = node.evaluate(pts).phi
        g = np.where(np.isfinite(phi)[:, None], g, np.nan)
        return phi, g
    if isinstance(node, Shell):
        p, g = _grad(node.base, pts)
        return node.evaluate(pts).phi, g * np.where(p < 0.0, -1.0, 1.0)[:, None]
    if isinstance(node, Slab):
        p, g = _grad(node.base, pts)
        return _pick([(p, g), (-p - float(node.depth), -g)], take_max=True)
    if isinstance(node, Rotate):
        c, s = np.cos(-float(node.angle)), np.sin(-float(node.angle))
        x, y = pts[:, 0] - float(node.cx), pts[:, 1] - float(node.cy)
        q = np.column_stack([c * x - s * y + float(node.cx), s * x + c * y + float(node.cy), pts[:, 2]])
        p, gq = _grad(node.base, q)
        # phi(p) = base(R^T p): grad = R grad_base, R the rotation by +angle.
        return p, np.column_stack([c * gq[:, 0] + s * gq[:, 1], -s * gq[:, 0] + c * gq[:, 1]])
    if isinstance(node, MidSurfaceNode):
        po, go = _grad(node.outer, pts)
        pc, gc = _grad(node.cavity, pts)
        return 0.5 * (po + pc), 0.5 * (go + gc)
    if isinstance(node, (CallableField, CallableSDF, FieldOffsetNode)):
        raise GradientUnavailable(
            f"{type(node).__name__} has no declared gradient; use sdf.declare_gradient"
        )
    return _leaf(node, pts)


def field_gradient(node: SDFNode, points: Any) -> tuple[np.ndarray, np.ndarray]:
    """``phi`` and its analytic in-plane gradient at points.

    Parameters
    ----------
    node : implicit_geometry_kernel.sdf.SDFNode
        Root of a field tree.
    points : array_like
        Query points, ``(N, 3)`` (``(N, 2)`` is read at ``z = 0``).

    Returns
    -------
    tuple of numpy.ndarray
        ``phi`` ``(N,)`` and ``grad phi`` ``(N, 2)`` in ``(x, y)`` at each point's ``z``.
        ``NaN`` rows mark a primitive's singular point (where no one-sided value
        exists) or a point outside a span interval.

    Raises
    ------
    GradientUnavailable
        If the tree holds an opaque node with no declared gradient.
    """
    pts = np.asarray(points, dtype=np.float64)
    if pts.ndim == 2 and pts.shape[1] == 2:
        pts = np.column_stack([pts, np.zeros(len(pts))])
    if pts.ndim != 2 or pts.shape[1] != 3:
        raise ValueError(f"points must be (N, 3) or (N, 2), got {pts.shape}")
    return _grad(node, pts)


__all__ = ["GradientUnavailable", "declare_gradient", "field_gradient"]
