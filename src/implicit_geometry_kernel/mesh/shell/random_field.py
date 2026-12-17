"""Spatially correlated random fields on a shell mesh: Karhunen-Loeve expansion (plan RB13, R9.25).

:func:`~implicit_geometry_kernel.mesh.node_position_covariance` spreads named scalar
inputs (a thickness, a chord) over the mesh: every node moves together with them. A
manufacturing deviation that varies over the surface, a skin thickness or a waviness
that is correlated over some length and independent far away, is a random *field*.
Its standard representation is the Karhunen-Loeve expansion of a covariance
``C(x, y) = sigma^2 rho(|x - y| / l)``::

    f(x) = sum_k sqrt(lambda_k) xi_k phi_k(x),     xi_k independent, mean 0, variance 1,

with ``(lambda_k, phi_k)`` the eigenpairs of the covariance operator on the surface,
``int C(x, y) phi_k(y) dA(y) = lambda_k phi_k(x)``. :func:`karhunen_loeve` solves it by
the Nystrom method on the nodes with their lumped areas ``w`` as quadrature weights:
the symmetric problem ``W^(1/2) C W^(1/2) v = lambda v``, ``phi = W^(-1/2) v``, so the
modes are orthonormal in the area inner product, ``Phi^T W Phi = I``. The expansion is
truncated where the captured share of the total variance ``sigma^2 A`` reaches
``energy`` (or at ``modes``), and the result says the share it kept.

Geometry only: the field is a scalar on the nodes. What it perturbs (a thickness, a
normal offset of the mid-surface: :meth:`KarhunenLoeve.offset_covariance`), and the
response, are the caller's.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np

__all__ = ["KERNELS", "KarhunenLoeve", "karhunen_loeve", "node_areas", "shell_karhunen_loeve"]

#: Correlation functions ``rho(r)`` of the distance ``r`` in correlation lengths.
KERNELS: dict[str, Any] = {
    "exponential": lambda r: np.exp(-r),
    "squared_exponential": lambda r: np.exp(-0.5 * r * r),
    "matern52": lambda r: (1.0 + np.sqrt(5.0) * r + 5.0 * r * r / 3.0) * np.exp(-np.sqrt(5.0) * r),
}


@dataclass(frozen=True)
class KarhunenLoeve:
    """A truncated Karhunen-Loeve expansion of a correlated field on points (R9.25).

    Attributes
    ----------
    points:
        ``(n, d)`` positions, metres.
    weights:
        ``(n,)`` quadrature weights (lumped areas, m^2; lengths on a line).
    eigenvalues:
        ``(m,)`` ``lambda_k``, largest first, in (field unit)^2 m^2.
    modes:
        ``(n, m)`` ``phi_k`` at the points, ``Phi^T W Phi = I`` (1/m).
    sigma, length, kernel:
        Standard deviation, correlation length (m) and correlation function name.
    total_variance:
        ``sigma^2 sum(w)``, the trace of the covariance operator.
    index:
        ``(n,)`` caller's ids of the points (node numbers for a mesh).
    """

    points: np.ndarray
    weights: np.ndarray
    eigenvalues: np.ndarray
    modes: np.ndarray
    sigma: float
    length: float
    kernel: str
    total_variance: float
    index: np.ndarray

    @property
    def variance_fraction(self) -> float:
        """Share of the total variance the kept modes carry, ``sum(lambda) / (sigma^2 A)``."""
        return float(self.eigenvalues.sum() / self.total_variance)

    def sample(self, xi: Any) -> np.ndarray:
        """The field for standard normal coefficients ``xi``.

        Parameters
        ----------
        xi : array_like
            ``(m,)`` or ``(s, m)`` coefficients, one per mode.

        Returns
        -------
        numpy.ndarray
            ``(n,)`` or ``(s, n)`` field values at the points.
        """
        x = np.asarray(xi, float)
        if x.shape[-1] != self.eigenvalues.size:
            raise ValueError(f"xi needs {self.eigenvalues.size} coefficients per sample, got {x.shape[-1]}")
        return (x * np.sqrt(self.eigenvalues)) @ self.modes.T

    def covariance(self) -> np.ndarray:
        """``(n, n)`` covariance of the truncated field at the points, ``Phi Lambda Phi^T``.

        Returns
        -------
        numpy.ndarray
            The covariance matrix.
        """
        return (self.modes * self.eigenvalues) @ self.modes.T

    def variance(self) -> np.ndarray:
        """``(n,)`` pointwise variance of the truncated field (at most ``sigma^2``).

        Returns
        -------
        numpy.ndarray
            The variance at each point.
        """
        return np.einsum("nk,k,nk->n", self.modes, self.eigenvalues, self.modes)

    def offset_covariance(self, normals: Any) -> np.ndarray:
        """``(n, 3, 3)`` covariance of each point's position when the field offsets it along ``normals``.

        A field ``f`` of normal offsets (metres) moves point ``k`` by ``f_k n_k``, so its
        position covariance is ``Var(f_k) n_k n_k^T``; points ``k`` and ``l`` covary by
        ``C_kl n_k n_l^T``.

        Parameters
        ----------
        normals : array_like
            ``(n, 3)`` unit normals at the points.

        Returns
        -------
        numpy.ndarray
            Per-point ``3 x 3`` covariance.
        """
        nrm = np.asarray(normals, float)
        if nrm.shape != (self.points.shape[0], 3):
            raise ValueError(f"normals must be ({self.points.shape[0]}, 3), got {nrm.shape}")
        return self.variance()[:, None, None] * np.einsum("ni,nj->nij", nrm, nrm)


def karhunen_loeve(points, weights, *, sigma: float, length: float, kernel: str = "squared_exponential",
                   energy: float = 0.95, modes: int | None = None, index=None) -> KarhunenLoeve:
    """Karhunen-Loeve expansion of ``sigma^2 rho(|x - y| / length)`` on weighted points (R9.25).

    Parameters
    ----------
    points : array_like
        ``(n, d)`` positions, metres.
    weights : array_like
        ``(n,)`` positive quadrature weights (areas of the points' shares of the surface).
    sigma : float
        Standard deviation of the field.
    length : float
        Correlation length, metres.
    kernel : str
        One of ``"exponential"``, ``"squared_exponential"``, ``"matern52"``.
    energy : float
        Keep the fewest modes whose eigenvalues reach this share of ``sigma^2 sum(w)``.
    modes : int, optional
        Keep exactly this many modes instead.
    index : array_like, optional
        Ids of the points.

    Returns
    -------
    KarhunenLoeve
        The truncated expansion.

    Raises
    ------
    ValueError
        If a weight is not positive, ``sigma`` or ``length`` is not positive, the kernel
        is unknown, ``energy`` is outside ``(0, 1]``, or the points cannot reach it
        (their discrete operator carries less than ``energy`` of the variance).
    """
    from scipy.linalg import eigh
    from scipy.spatial.distance import cdist

    pts = np.asarray(points, float)
    w = np.asarray(weights, float)
    if pts.ndim != 2 or w.shape != (len(pts),):
        raise ValueError(f"points must be (n, d) and weights (n,), got {pts.shape} and {w.shape}")
    if not np.all(w > 0.0):
        raise ValueError("every weight must be positive")
    if not (sigma > 0.0 and length > 0.0):
        raise ValueError(f"sigma and length must be positive, got {sigma} and {length}")
    if kernel not in KERNELS:
        raise ValueError(f"kernel must be one of {sorted(KERNELS)}, got {kernel!r}")
    if modes is None and not 0.0 < energy <= 1.0:
        raise ValueError(f"energy must be in (0, 1], got {energy}")
    n = len(pts)
    root = np.sqrt(w)
    c = float(sigma) ** 2 * KERNELS[kernel](cdist(pts, pts) / float(length))
    lam, vec = eigh(root[:, None] * c * root[None, :])
    lam, vec = lam[::-1], vec[:, ::-1]
    total = float(sigma) ** 2 * float(w.sum())
    if modes is not None:
        m = int(modes)
        if not 1 <= m <= n:
            raise ValueError(f"modes must be between 1 and {n}, got {modes}")
    else:
        positive = np.cumsum(np.where(lam > 0.0, lam, 0.0))
        reach = np.flatnonzero(positive >= energy * total)
        if reach.size == 0:
            raise ValueError(f"the points carry {positive[-1] / total:.4g} of the variance, below energy {energy}")
        m = int(reach[0]) + 1
    if np.any(lam[:m] <= 0.0):
        raise ValueError(f"only {int(np.sum(lam > 0.0))} modes have a positive eigenvalue; ask for fewer")
    phi = vec[:, :m] / root[:, None]
    ids = np.arange(n) if index is None else np.asarray(index)
    return KarhunenLoeve(pts, w, lam[:m].copy(), phi, float(sigma), float(length), kernel, total, ids)


def node_areas(mesh: Any, *, surfaces: Sequence[str] = ("skin",)) -> tuple[np.ndarray, np.ndarray]:
    """Node numbers on the chosen sheets and the area each stands for (a fan per element, shared equally).

    Parameters
    ----------
    mesh : ShellMesh
        The mesh.
    surfaces : tuple of str
        Surface kinds whose elements count (``mesh.surface``).

    Returns
    -------
    tuple of numpy.ndarray
        ``(ids, areas)``: node numbers and their lumped areas, m^2.

    Raises
    ------
    ValueError
        If no element lies on the chosen sheets.
    """
    nodes = np.asarray(mesh.nodes, float)
    area = np.zeros(len(nodes))
    kinds = set(surfaces)
    count = 0
    for conn, srf in zip(mesh.elements, mesh.surface):
        if srf not in kinds:
            continue
        idx = np.asarray(conn, int)
        p = nodes[idx]
        a = 0.5 * float(np.linalg.norm(np.cross(p[1:-1] - p[0], p[2:] - p[0]).sum(axis=0)))
        area[idx] += a / len(idx)
        count += 1
    if count == 0:
        raise ValueError(f"no element of the mesh lies on a sheet of kind {sorted(kinds)}")
    ids = np.flatnonzero(area > 0.0)
    return ids, area[ids]


def shell_karhunen_loeve(mesh: Any, *, sigma: float, length: float, surfaces: Sequence[str] = ("skin",),
                         kernel: str = "squared_exponential", energy: float = 0.95,
                         modes: int | None = None) -> KarhunenLoeve:
    """Karhunen-Loeve expansion of a correlated field over a shell mesh's sheets (R9.25).

    Distances are straight lines between nodes (R9 Section 6, Limit 10).

    Parameters
    ----------
    mesh : ShellMesh
        The blade's shell mesh.
    sigma, length, kernel, energy, modes
        As :func:`karhunen_loeve`.
    surfaces : tuple of str
        Surface kinds the field lives on (``"skin"``, ``"web"``...).

    Returns
    -------
    KarhunenLoeve
        The expansion; ``index`` holds node numbers.
    """
    ids, w = node_areas(mesh, surfaces=surfaces)
    return karhunen_loeve(np.asarray(mesh.nodes, float)[ids], w, sigma=sigma, length=length, kernel=kernel,
                          energy=energy, modes=modes, index=ids)
