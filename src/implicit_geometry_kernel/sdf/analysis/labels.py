"""Where a field's labels are contested: label margins, their gradient and ties (decision 0056).

Every :class:`~implicit_geometry_kernel.sdf.nodes.base.FieldSample` carries ``margin``,
the amount in field value by which each point's label wins every combinator that
chose it (R4.35). This module asks two more questions of a tree:

* :func:`margin_gradient` gives the margin's in-plane gradient from the same one-sided
  closed forms as :func:`~implicit_geometry_kernel.sdf.analysis.gradient.field_gradient`,
  with no difference quotient. A label line ``{margin = 0}`` moves with a design
  parameter ``p`` at normal speed ``-(d margin / dp) / |grad margin|``, as a zero set
  does (R13).
* :func:`label_ties` finds the points whose label is decided by less than a
  tolerance, and names the label that would take over (the *rival*): the pairs of
  members that meet there.

Both walk the tree with the rules of ``FieldSample.margin`` and also track which term
binds. A rival of ``NO_FEATURE`` (``-1``) means the point would leave the member for
no sibling's label. Where a point would leave a priority union's winning child for a
child with the same label, the rival is that same label: the margin's rule counts the
exit, so it stays a lower bound.
Imports nothing from ``section`` or ``blade`` (decision 0002).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, NamedTuple

import numpy as np

from implicit_geometry_kernel.sdf.analysis.gradient import _grad
from implicit_geometry_kernel.sdf.nodes import SDFNode
from implicit_geometry_kernel.sdf.nodes import Intersect, Offset, Rotate, Shell, Slab, Subtract, Union
from implicit_geometry_kernel.sdf.nodes import ComplementNode, LawOffsetNode, MaxNode, SpanIntervalNode
from implicit_geometry_kernel.sdf.nodes import FieldOffsetNode, MidSurfaceNode, PriorityUnionNode, TagNode, TrimNode

_NONE = -1


class _Walk(NamedTuple):
    phi: np.ndarray
    meta: np.ndarray
    margin: np.ndarray
    rival: np.ndarray
    grad: np.ndarray | None
    grad_margin: np.ndarray | None


def _leaf(node: SDFNode, pts: np.ndarray, want: bool) -> _Walk:
    s = node.evaluate(pts)
    rival = np.full(s.phi.shape, _NONE, dtype=np.int32)
    g = _grad(node, pts)[1] if want else None
    gm = np.zeros((len(s.phi), 2)) if want else None
    return _Walk(s.phi, s.meta, np.asarray(s.margin), rival, g, gm)


def _keep(node: SDFNode, child: _Walk, pts: np.ndarray, want: bool) -> _Walk:
    """A node that keeps its child's label: its own ``phi``, the child's label data."""
    phi = node.evaluate(pts).phi
    g = _grad(node, pts)[1] if want else None
    return _Walk(phi, child.meta, child.margin, child.rival, g, child.grad_margin)


def _bind(margin, rival, gm, cand, cand_rival, cand_gm, want: bool):
    """Take the candidate term where it is smaller than the margin so far."""
    take = cand < margin
    margin = np.where(take, cand, margin)
    rival = np.where(take, cand_rival, rival).astype(np.int32)
    if want:
        gm = np.where(take[:, None], cand_gm, gm)
    return margin, rival, gm


def _choose(kids: list[_Walk], k: np.ndarray, phi: np.ndarray, sign: float, want: bool) -> _Walk:
    """Label of child ``k``; margin capped by ``sign * (phi_k - phi_j)`` for every other label."""
    cols = np.arange(len(phi))
    P = np.stack([c.phi for c in kids])
    M = np.stack([c.meta for c in kids])
    won = [np.stack([getattr(c, f) for c in kids])[k, cols] for f in ("meta", "margin", "rival")]
    meta, margin, rival = won[0], won[1], won[2]
    G: Any = np.stack([np.asarray(c.grad) for c in kids]) if want else None
    gm: Any = np.stack([np.asarray(c.grad_margin) for c in kids])[k, cols] if want else None
    gk = G[k, cols] if want else None
    for j, c in enumerate(kids):
        cand = np.where(M[j] != meta, sign * (P[k, cols] - P[j]), np.inf)
        cand_gm = sign * (gk - G[j]) if want else None
        margin, rival, gm = _bind(margin, rival, gm, cand, M[j], cand_gm, want)
    g = gk if want else None
    return _Walk(phi, meta.astype(np.int32), margin, rival, g, gm)


def _priority(node: PriorityUnionNode, kids: list[_Walk], want: bool) -> _Walk:
    P = np.stack([c.phi for c in kids])
    M = np.stack([c.meta for c in kids])
    n = P.shape[1]
    cols = np.arange(n)
    inside = P < 0.0
    score = np.where(inside, node.priorities[:, None], np.iinfo(np.int64).min)
    k = np.where(inside.any(axis=0), np.argmax(score, axis=0), np.argmin(P, axis=0))
    out = _choose(kids, k, P.min(axis=0), -1.0, want)  # outside every child: a union
    meta = out.meta
    margin = np.stack([c.margin for c in kids])[k, cols]
    rival = np.stack([c.rival for c in kids])[k, cols]
    G: Any = np.stack([np.asarray(c.grad) for c in kids]) if want else None
    gm: Any = np.stack([np.asarray(c.grad_margin) for c in kids])[k, cols] if want else None
    # Inside child k: leaving it, to the label the union has without k, or entering a
    # child of higher priority with another label.
    rest = P.copy()
    rest[k, cols] = np.inf
    rest_in = rest < 0.0
    rest_score = np.where(rest_in, node.priorities[:, None], np.iinfo(np.int64).min)
    nxt = np.where(rest_in.any(axis=0), np.argmax(rest_score, axis=0), np.argmin(rest, axis=0))
    after = np.where(np.isfinite(rest[nxt, cols]), M[nxt, cols], _NONE)
    margin, rival, gm = _bind(margin, rival, gm, -P[k, cols], after, -G[k, cols] if want else None, want)
    prio = node.priorities[k]
    for j in range(len(kids)):
        higher = (node.priorities[j] > prio) & (M[j] != meta)
        cand = np.where(higher, P[j], np.inf)
        margin, rival, gm = _bind(margin, rival, gm, cand, M[j], G[j] if want else None, want)
    some = np.asarray(inside.any(axis=0))
    margin = np.where(some, margin, out.margin)
    rival = np.where(some, rival, out.rival).astype(np.int32)
    if want:
        gm = np.where(some[:, None], gm, out.grad_margin)
    return _Walk(out.phi, meta, margin, rival, out.grad, gm)


def _walk(node: SDFNode, pts: np.ndarray, want: bool) -> _Walk:
    if isinstance(node, TagNode):
        (child,) = node.children()
        phi = node.evaluate(pts).phi
        n = len(phi)
        g = _grad(child, pts)[1] if want else None
        return _Walk(phi, np.full(n, node.meta_id, dtype=np.int32), np.full(n, np.inf),
                     np.full(n, _NONE, dtype=np.int32), g, np.zeros((n, 2)) if want else None)
    if isinstance(node, (Union, Intersect)):
        a, b = _walk(node.left, pts, want), _walk(node.right, pts, want)
        if isinstance(node, Union):
            k, phi, sign = np.where(a.phi <= b.phi, 0, 1), np.minimum(a.phi, b.phi), -1.0
        else:
            k, phi, sign = np.where(a.phi >= b.phi, 0, 1), np.maximum(a.phi, b.phi), 1.0
        return _choose([a, b], k, phi, sign, want)
    if isinstance(node, MaxNode):
        kids = [_walk(c, pts, want) for c in node.children()]
        if node.meta_from is not None:
            return _keep(node, kids[node.meta_from], pts, want)
        P = np.stack([c.phi for c in kids])
        return _choose(kids, np.argmax(P, axis=0), P.max(axis=0), 1.0, want)
    if isinstance(node, PriorityUnionNode):
        return _priority(node, [_walk(c, pts, want) for c in node.children()], want)
    if isinstance(node, Rotate):
        c, s = np.cos(-float(node.angle)), np.sin(-float(node.angle))
        x, y = pts[:, 0] - float(node.cx), pts[:, 1] - float(node.cy)
        q = np.column_stack([c * x - s * y + float(node.cx), s * x + c * y + float(node.cy), pts[:, 2]])
        w = _walk(node.base, q, want)
        if not want:
            return w
        turn = lambda v: np.column_stack([c * v[:, 0] + s * v[:, 1], -s * v[:, 0] + c * v[:, 1]])  # noqa: E731
        return _Walk(w.phi, w.meta, w.margin, w.rival, turn(w.grad), turn(w.grad_margin))
    keeps = {
        Subtract: "base", Offset: "base", Shell: "base", Slab: "base", TrimNode: "node",
        FieldOffsetNode: "base", MidSurfaceNode: "outer", SpanIntervalNode: "node",
        ComplementNode: "node", LawOffsetNode: "node",
    }
    for cls, attr in keeps.items():
        if isinstance(node, cls):
            return _keep(node, _walk(getattr(node, attr), pts, want), pts, want)
    return _leaf(node, pts, want)


def _points(points: Any) -> np.ndarray:
    pts = np.asarray(points, dtype=np.float64)
    if pts.ndim == 2 and pts.shape[1] == 2:
        pts = np.column_stack([pts, np.zeros(len(pts))])
    if pts.ndim != 2 or pts.shape[1] != 3:
        raise ValueError(f"points must be (N, 3) or (N, 2), got {pts.shape}")
    return pts


def margin_gradient(node: SDFNode, points: Any) -> tuple[np.ndarray, np.ndarray]:
    """The label margin and its analytic in-plane gradient at points.

    Parameters
    ----------
    node : implicit_geometry_kernel.sdf.SDFNode
        Root of a field tree.
    points : array_like
        Query points, ``(N, 3)`` (``(N, 2)`` is read at ``z = 0``).

    Returns
    -------
    tuple of numpy.ndarray
        ``margin`` ``(N,)``, equal to ``node.evaluate(points).margin``, and its gradient
        ``(N, 2)`` in ``(x, y)``: zero where the margin is infinite, one-sided where two
        terms tie (the earlier term's), ``NaN`` where a child's gradient is.

    Raises
    ------
    GradientUnavailable
        If the tree holds an opaque node with no declared gradient.
    """
    w = _walk(node, _points(points), True)
    return w.margin, w.grad_margin  # type: ignore[return-value]


@dataclass(frozen=True)
class LabelTies:
    """Points whose label is decided by no more than a tolerance.

    Attributes
    ----------
    index : numpy.ndarray
        Indices into the query points, ``(K,)``.
    label : numpy.ndarray
        The label each tied point has, ``(K,)``.
    rival : numpy.ndarray
        The label that would take over there, ``(K,)``; ``-1`` where the point would
        leave the member for no sibling's label, the point's own label where the next
        member has the same one.
    margin : numpy.ndarray
        The margin at each tied point, ``(K,)``.
    """

    index: np.ndarray
    label: np.ndarray
    rival: np.ndarray
    margin: np.ndarray

    def pairs(self) -> dict[tuple[int, int], int]:
        """How many tied points each unordered pair of labels has.

        Returns
        -------
        dict
            ``{(low, high): count}`` over the tied points.
        """
        out: dict[tuple[int, int], int] = {}
        for a, b in zip(self.label.tolist(), self.rival.tolist()):
            key = (min(a, b), max(a, b))
            out[key] = out.get(key, 0) + 1
        return out


def label_ties(node: SDFNode, points: Any, tol: float) -> LabelTies:
    """The points whose label wins by no more than ``tol``, with the label that would win next.

    Parameters
    ----------
    node : implicit_geometry_kernel.sdf.SDFNode
        Root of a field tree.
    points : array_like
        Query points, ``(N, 3)`` (``(N, 2)`` is read at ``z = 0``).
    tol : float
        Margin at or below which a label is tied, in field units (metres for
        distance fields). With 1-Lipschitz children, every point within ``tol / 2`` of
        a switch line is tied.

    Returns
    -------
    LabelTies
        The tied points, their labels, rivals and margins.
    """
    if not tol >= 0.0:
        raise ValueError(f"tol must be non-negative, got {tol!r}")
    w = _walk(node, _points(points), False)
    idx = np.nonzero(w.margin <= tol)[0]
    return LabelTies(idx, w.meta[idx], w.rival[idx], w.margin[idx])


__all__ = ["LabelTies", "label_ties", "margin_gradient"]
