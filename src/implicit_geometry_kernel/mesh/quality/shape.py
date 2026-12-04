"""Shape-function derivatives of the curved 8-node quad and 6-node triangle.

Node order is the corners, then the mid-sides of edges 0-1, 1-2, 2-3 (and
3-0): the S8R / Gmsh / VTK order of
:class:`~implicit_geometry_kernel.mesh.shell.QuadraticShellMesh`.
"""

from __future__ import annotations

import numpy as np


_QUAD8_NODES = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1), (0, -1), (1, 0), (0, 1), (-1, 0)], float)
_TRI6_NODES = np.array([(0, 0), (1, 0), (0, 1), (0.5, 0), (0.5, 0.5), (0, 0.5)], float)
_G = 1.0 / np.sqrt(3.0)
#: Where the Jacobian is sampled: the nodes, the centre and the 2 x 2 Gauss points.
_QUAD8_SAMPLES = np.vstack([_QUAD8_NODES, [(0.0, 0.0)], [(-_G, -_G), (_G, -_G), (_G, _G), (-_G, _G)]])
_TRI6_SAMPLES = np.vstack([_TRI6_NODES, [(1 / 3, 1 / 3)], [(1 / 6, 1 / 6), (2 / 3, 1 / 6), (1 / 6, 2 / 3)]])


def quad8_derivatives(xi: float, eta: float) -> np.ndarray:
    """``(2, 8)`` derivatives of the 8-node serendipity shape functions at ``(xi, eta)``."""
    d = np.empty((2, 8))
    for k, (a, b) in enumerate(_QUAD8_NODES):
        if a != 0.0 and b != 0.0:
            d[0, k] = 0.25 * a * (1 + eta * b) * (2 * xi * a + eta * b)
            d[1, k] = 0.25 * b * (1 + xi * a) * (xi * a + 2 * eta * b)
        elif a == 0.0:
            d[0, k] = -xi * (1 + eta * b)
            d[1, k] = 0.5 * (1 - xi * xi) * b
        else:
            d[0, k] = 0.5 * a * (1 - eta * eta)
            d[1, k] = -eta * (1 + xi * a)
    return d


def tri6_derivatives(xi: float, eta: float) -> np.ndarray:
    """``(2, 6)`` derivatives of the 6-node triangle shape functions at ``(xi, eta)``."""
    l1 = 1.0 - xi - eta
    return np.array([
        [-(4 * l1 - 1), 4 * xi - 1, 0.0, 4 * (l1 - xi), 4 * eta, -4 * eta],
        [-(4 * l1 - 1), 0.0, 4 * eta - 1, -4 * xi, 4 * xi, 4 * (l1 - eta)],
    ])


_QUAD8_D = [quad8_derivatives(*p) for p in _QUAD8_SAMPLES]
_TRI6_D = [tri6_derivatives(*p) for p in _TRI6_SAMPLES]


__all__ = ["quad8_derivatives", "tri6_derivatives"]
