"""P1 Dirichlet solves on a piecewise planar surface."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def stiffness(xyz, tris):
    """Assemble the intrinsic Laplace stiffness matrix from triangle Gram matrices."""
    pts = xyz[tris]
    tangents = pts[:, 1:] - pts[:, :1]
    area = np.linalg.norm(np.cross(tangents[:, 0], tangents[:, 1]), axis=1) / 2
    if np.any(area <= 0):
        raise ValueError("Zero-area triangle on the candidate block")
    gram = tangents @ tangents.transpose(0, 2, 1)
    grad = np.array([[-1, -1], [1, 0], [0, 1]])
    local = area[:, None, None] * (grad @ np.linalg.inv(gram) @ grad.T)
    return coo_matrix(
        (local.ravel(), (np.repeat(tris, 3, axis=1).ravel(), np.tile(tris, 3).ravel())),
        shape=(len(xyz), len(xyz)),
    ).tocsr()


def potential(matrix, boundary, values):
    """Solve scalar or paired Dirichlet data with natural conditions on the other edges."""
    p = np.zeros((matrix.shape[0], *values.shape[1:]))
    p[boundary] = values
    free = np.setdiff1d(np.arange(len(p)), boundary)
    if len(free):
        p[free] = spsolve(matrix[free][:, free], -(matrix @ p)[free])
    return p


def grid_modulus(xyz):
    """Bound span/chord modulus on the supplied triangulated grid, with its four fixed corners."""
    ids = np.arange(xyz.shape[0] * xyz.shape[1]).reshape(xyz.shape[:2])
    a, b, c, d = [v.ravel() for v in (ids[:-1, :-1], ids[:-1, 1:], ids[1:, 1:], ids[1:, :-1])]
    matrix = stiffness(xyz.reshape(-1, 3), np.vstack((np.c_[a, b, c], np.c_[a, c, d])))

    def energy(a, b):
        p = potential(matrix, np.r_[a, b], np.repeat([0.0, 1.0], len(a)))
        return float(p @ (matrix @ p))

    lo, hi = 1 / energy(ids[0], ids[-1]), energy(ids[:, 0], ids[:, -1])
    if not (0 < lo <= hi * (1 + 1e-9) and np.isfinite(hi)):
        raise ValueError(f"Inconsistent reciprocal energy bounds {lo}, {hi}")
    return min(lo, hi), max(lo, hi)
