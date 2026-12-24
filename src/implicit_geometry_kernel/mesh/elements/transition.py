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

import numpy as np

__all__ = ["PENTA5_NODES", "penta5_order", "penta5_shape", "penta5_rule", "penta5_halves", "penta10_shape", "penta10_rule",
           "penta10_halves"]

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
