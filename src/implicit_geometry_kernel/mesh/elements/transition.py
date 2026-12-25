"""The five-node transition quadrilateral and its ten-node prism (R15).

Where a strip of the shell mesh changes its column count by one in a bay, one
element has three nodes on one station row and two on the next. In the surface's
own parameters the three are in line, so the element is a quadrilateral with a
node on one edge, and its shape functions are a bilinear quadrilateral's with a
hat function on that edge (a transition element). Reference element: the square
``[-1, 1]^2`` with nodes 0..4 at ``(-1, -1)``, ``(0, -1)``, ``(1, -1)``, ``(1, 1)``,
``(-1, 1)``; the three-node side is ``eta = -1``. The prism is that element on the
inner face of a layer row (nodes 0..4) and on its outer face (5..9), linear between.
Provisional (U5).
"""
from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np

__all__ = ["PENTA5_NODES", "PENTAQ10_NODES", "PENTA25_NODES", "penta5_order", "penta5_shape", "penta5_rule",
           "penta5_halves", "penta10_shape", "penta10_rule", "penta10_halves", "pentaq10_shape", "pentaq10_rule",
           "penta25_shape", "penta25_rule"]

#: Reference coordinates ``(xi, eta)`` of the five nodes.
PENTA5_NODES = np.array([(-1.0, -1.0), (0.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)])

_G = 1.0 / np.sqrt(3.0)


def penta5_order(rows: Sequence[float]) -> tuple[int, ...]:
    """Places in a mesh element of the reference nodes 0..4, from its five nodes' rows.

    The shell mesh lists a five-node element along the root-side row and back along
    the tip-side row, and either row may be the one with three nodes. ``rows`` gives
    each node's row (its station ``z`` or index); the result is the element's cyclic
    order starting at the first node of the three-node side, so ``X[list(order)]``
    is in the reference order with the same orientation.
    """
    r = list(rows)
    if len(r) != 5:
        raise ValueError(f"a transition element has five nodes, got {len(r)}")
    for start in range(5):
        side = [r[(start + i) % 5] for i in range(5)]
        if side[0] == side[1] == side[2] and side[3] == side[4] and side[3] != side[0]:
            return tuple((start + i) % 5 for i in range(5))
    raise ValueError("a transition element has three nodes in a row on one row and two on another")


def penta5_shape(xi: float, eta: float) -> tuple[np.ndarray, np.ndarray]:
    """Shape functions ``(5,)`` and their derivatives ``(5, 2)`` at ``(xi, eta)`` (R15.1).

    The derivative in ``xi`` jumps across ``xi = 0``; there the value for
    ``xi > 0`` is given, so integrate each half on its own (:func:`penta5_rule`).
    """
    s = -1.0 if xi < 0.0 else 1.0
    hat, dhat = 1.0 - abs(xi), -s
    n1 = 0.5 * hat * (1.0 - eta)
    d1 = np.array([0.5 * dhat * (1.0 - eta), -0.5 * hat])
    N = np.array([0.25 * (1 - xi) * (1 - eta) - 0.5 * n1, n1, 0.25 * (1 + xi) * (1 - eta) - 0.5 * n1,
                  0.25 * (1 + xi) * (1 + eta), 0.25 * (1 - xi) * (1 + eta)])
    dN = np.array([[-0.25 * (1 - eta) - 0.5 * d1[0], -0.25 * (1 - xi) - 0.5 * d1[1]],
                   d1,
                   [0.25 * (1 - eta) - 0.5 * d1[0], -0.25 * (1 + xi) - 0.5 * d1[1]],
                   [0.25 * (1 + eta), 0.25 * (1 + xi)],
                   [-0.25 * (1 + eta), 0.25 * (1 - xi)]])
    return N, dN


def penta5_rule() -> tuple[np.ndarray, np.ndarray]:
    """Points ``(8, 2)`` and weights ``(8,)``: two by two Gauss points in each half (R15.3).

    Each half is a bilinear quadrilateral, so the rule is exact for the element's
    area on any straight-sided element.
    """
    pts, w = [], []
    for centre in (-0.5, 0.5):
        for a in (-_G, _G):
            for b in (-_G, _G):
                pts.append((centre + 0.5 * a, b))
                w.append(0.5)
    return np.array(pts), np.array(w)


def penta5_halves(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The element's two halves as four-corner quadrilaterals ``(4, d)`` each (R15.2).

    ``X`` holds the five nodes' coordinates in the element's order. The halves are
    ``(0, 1, m, 4)`` and ``(1, 2, 3, m)`` with ``m`` the middle of side 3-4; the
    element's map on each is that quadrilateral's bilinear map, so the element is
    valid exactly when both are.
    """
    X = np.asarray(X, float)
    m = 0.5 * (X[3] + X[4])
    return np.array([X[0], X[1], m, X[4]]), np.array([X[1], X[2], X[3], m])


def penta10_shape(xi: float, eta: float, zeta: float) -> tuple[np.ndarray, np.ndarray]:
    """Shape functions ``(10,)`` and derivatives ``(10, 3)`` of the prism at ``(xi, eta, zeta)`` (R15.4)."""
    N, dN = penta5_shape(xi, eta)
    lo, hi = 0.5 * (1.0 - zeta), 0.5 * (1.0 + zeta)
    return (np.concatenate([N * lo, N * hi]),
            np.vstack([np.column_stack([dN * lo, -0.5 * N]), np.column_stack([dN * hi, 0.5 * N])]))


def penta10_rule() -> tuple[np.ndarray, np.ndarray]:
    """Points ``(16, 3)`` and weights: :func:`penta5_rule` times two Gauss points through the row."""
    pts, w = penta5_rule()
    return (np.array([(x, y, z) for z in (-_G, _G) for x, y in pts]), np.concatenate([w, w]))


def penta10_halves(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The prism's two halves as eight-corner hexahedra ``(8, 3)``: lower face then upper, as :func:`penta5_halves`."""
    X = np.asarray(X, float)
    a0, b0 = penta5_halves(X[:5])
    a1, b1 = penta5_halves(X[5:])
    return np.vstack([a0, a1]), np.vstack([b0, b1])


# ------------------------------------------------------------------ quadratic forms (R15.5 to R15.7)
#: Reference coordinates of the quadratic element's ten nodes: the five of the linear
#: element, then the middles of its sides 0-1, 1-2, 2-3, 3-4, 4-0.
PENTAQ10_NODES = np.array([(-1.0, -1.0), (0.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0),
                           (-0.5, -1.0), (0.5, -1.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0)])

#: Reference coordinates of the quadratic prism's 25 nodes: the five corners of the inner
#: face and of the outer face, the five side middles of each, then the middles of the
#: five edges through the row.
PENTA25_NODES = np.vstack([np.column_stack([PENTAQ10_NODES[:5], np.full(5, -1.0)]),
                           np.column_stack([PENTAQ10_NODES[:5], np.full(5, 1.0)]),
                           np.column_stack([PENTAQ10_NODES[5:], np.full(5, -1.0)]),
                           np.column_stack([PENTAQ10_NODES[5:], np.full(5, 1.0)]),
                           np.column_stack([PENTAQ10_NODES[:5], np.zeros(5)])])

_G3 = (np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)]), np.array([5.0, 8.0, 5.0]) / 9.0)


def _bubbles(xi: Any) -> tuple[Any, Any]:
    """The quadratic bubbles of the two halves of the wide side: one at ``xi = -1/2`` and at ``+1/2``."""
    if np.real(xi) < 0.0:
        return -4.0 * xi * (1.0 + xi), 0.0 * xi
    return 0.0 * xi, 4.0 * xi * (1.0 - xi)


def _hat(xi: Any) -> Any:
    return 1.0 + xi if np.real(xi) < 0.0 else 1.0 - xi


def _pentaq10(xi: Any, eta: Any) -> np.ndarray:
    """(R15.5) at a point whose coordinates may be complex (for the complex step)."""
    # the eight-node quadrilateral on corners 0, 2, 3, 4 with side middles 1, 7, 8, 9
    q = {0: 0.25 * (1 - xi) * (1 - eta) * (-xi - eta - 1), 2: 0.25 * (1 + xi) * (1 - eta) * (xi - eta - 1),
         3: 0.25 * (1 + xi) * (1 + eta) * (xi + eta - 1), 4: 0.25 * (1 - xi) * (1 + eta) * (-xi + eta - 1),
         1: 0.5 * (1 - xi * xi) * (1 - eta), 7: 0.5 * (1 + xi) * (1 - eta * eta),
         8: 0.5 * (1 - xi * xi) * (1 + eta), 9: 0.5 * (1 - xi) * (1 - eta * eta)}
    ba, bb = _bubbles(xi)
    extra = {5: 0.5 * ba * (1 - eta), 6: 0.5 * bb * (1 - eta)}
    N = np.empty(10, dtype=np.result_type(xi, eta, float))
    # an eight-node function's value at the two new nodes, on the wide side: only 0, 1, 2 are not zero there
    at_new = {0: (0.375, -0.125), 1: (0.75, 0.75), 2: (-0.125, 0.375)}
    for i, f in q.items():
        a5, a6 = at_new.get(i, (0.0, 0.0))
        N[i] = f - a5 * extra[5] - a6 * extra[6]
    N[5], N[6] = extra[5], extra[6]
    return N


def _complex_step(f: Any, p: Sequence[float]) -> np.ndarray:
    step = 1e-30
    cols = []
    for d in range(len(p)):
        q = [complex(x) for x in p]
        q[d] += 1j * step
        cols.append(f(*q).imag / step)
    return np.column_stack(cols)


def pentaq10_shape(xi: float, eta: float) -> tuple[np.ndarray, np.ndarray]:
    """Shape functions ``(10,)`` and derivatives ``(10, 2)`` of the quadratic element (R15.5).

    The eight-node quadrilateral on the four corners, whose middle node of the wide
    side is node 1, with a quadratic bubble on each half of that side for nodes 5
    and 6. On ``xi = 0`` the derivative in ``xi`` is the half ``xi > 0``'s.
    """
    return _pentaq10(float(xi), float(eta)).real, _complex_step(_pentaq10, (float(xi), float(eta)))


def pentaq10_rule() -> tuple[np.ndarray, np.ndarray]:
    """Points ``(18, 2)`` and weights: three by three Gauss points in each half (R15.7)."""
    pts, w = [], []
    for centre in (-0.5, 0.5):
        for a, wa in zip(*_G3):
            for b, wb in zip(*_G3):
                pts.append((centre + 0.5 * a, b))
                w.append(0.5 * wa * wb)
    return np.array(pts), np.array(w)


def _penta25(xi: Any, eta: Any, zeta: Any) -> np.ndarray:
    """(R15.6) at a point whose coordinates may be complex."""
    N = np.empty(25, dtype=np.result_type(xi, eta, zeta, float))
    # the twenty-node hexahedron on corners 0, 2, 3, 4 of both faces; its nodes by our numbers
    corner = {0: (-1, -1), 2: (1, -1), 3: (1, 1), 4: (-1, 1)}
    base: dict[int, Any] = {}
    for i, (a, b) in corner.items():
        for off, c in ((0, -1), (5, 1)):
            base[i + off] = 0.125 * (1 + a * xi) * (1 + b * eta) * (1 + c * zeta) * (a * xi + b * eta + c * zeta - 2)
        base[20 + i] = 0.25 * (1 + a * xi) * (1 + b * eta) * (1 - zeta * zeta)
    for off, mid_off, c in ((0, 10, -1), (5, 15, 1)):
        base[1 + off] = 0.25 * (1 - xi * xi) * (1 - eta) * (1 + c * zeta)        # middle of the wide side: node 1
        base[mid_off + 2] = 0.25 * (1 + xi) * (1 - eta * eta) * (1 + c * zeta)   # side 2-3
        base[mid_off + 3] = 0.25 * (1 - xi * xi) * (1 + eta) * (1 + c * zeta)    # side 3-4
        base[mid_off + 4] = 0.25 * (1 - xi) * (1 - eta * eta) * (1 + c * zeta)   # side 4-0
    ba, bb = _bubbles(xi)
    extra = {21: 0.5 * _hat(xi) * (1 - eta) * (1 - zeta * zeta)}                  # the edge through the row at node 1
    for mid_off, c in ((10, -1), (15, 1)):
        extra[mid_off] = 0.25 * ba * (1 - eta) * (1 + c * zeta)                   # side 0-1
        extra[mid_off + 1] = 0.25 * bb * (1 - eta) * (1 + c * zeta)               # side 1-2
    for i, f in base.items():
        N[i] = f
    for x, fx in extra.items():
        px = PENTA25_NODES[x]
        at_x = _penta25_base_at(px)
        for i in base:
            if at_x[i] != 0.0:
                N[i] = N[i] - at_x[i] * fx
        N[x] = fx
    return N


_BASE_AT: dict[tuple[float, float, float], dict[int, float]] = {}


def _penta25_base_at(p: np.ndarray) -> dict[int, float]:
    """The twenty-node hexahedron's functions (by our node numbers) at a new node's place."""
    key = (float(p[0]), float(p[1]), float(p[2]))
    if key not in _BASE_AT:
        xi, eta, zeta = key
        corner = {0: (-1, -1), 2: (1, -1), 3: (1, 1), 4: (-1, 1)}
        out: dict[int, float] = {}
        for i, (a, b) in corner.items():
            for off, c in ((0, -1), (5, 1)):
                out[i + off] = 0.125 * (1 + a * xi) * (1 + b * eta) * (1 + c * zeta) * (a * xi + b * eta + c * zeta - 2)
            out[20 + i] = 0.25 * (1 + a * xi) * (1 + b * eta) * (1 - zeta * zeta)
        for off, mid_off, c in ((0, 10, -1), (5, 15, 1)):
            out[1 + off] = 0.25 * (1 - xi * xi) * (1 - eta) * (1 + c * zeta)
            out[mid_off + 2] = 0.25 * (1 + xi) * (1 - eta * eta) * (1 + c * zeta)
            out[mid_off + 3] = 0.25 * (1 - xi * xi) * (1 + eta) * (1 + c * zeta)
            out[mid_off + 4] = 0.25 * (1 - xi) * (1 - eta * eta) * (1 + c * zeta)
        _BASE_AT[key] = {i: v for i, v in out.items() if abs(v) > 1e-15}
        for i in out:
            _BASE_AT[key].setdefault(i, 0.0)
    return _BASE_AT[key]


def penta25_shape(xi: float, eta: float, zeta: float) -> tuple[np.ndarray, np.ndarray]:
    """Shape functions ``(25,)`` and derivatives ``(25, 3)`` of the quadratic prism (R15.6).

    The twenty-node hexahedron on the four corners of both faces, whose middle nodes
    of the wide sides are nodes 1 and 6, with five more functions: a bubble on each
    half of each wide side (nodes 10, 11, 15, 16) and the edge through the row at
    node 1 (node 21). Each face of its wide side is then the eight-node
    quadrilateral of the twenty-node hexahedron beside it.
    """
    p = (float(xi), float(eta), float(zeta))
    return _penta25(*p).real, _complex_step(_penta25, p)


def penta25_rule() -> tuple[np.ndarray, np.ndarray]:
    """Points ``(54, 3)`` and weights: :func:`pentaq10_rule` times three Gauss points through the row."""
    pts, w = pentaq10_rule()
    return (np.array([(x, y, z) for z in _G3[0] for x, y in pts]),
            np.array([wi * wz for wz in _G3[1] for wi in w]))
