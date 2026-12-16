"""Tolerance propagation: covariance of shell-mesh node positions from covariance of blade inputs.

A blade is built from named scalar inputs :math:`\\mathbf p` (``blade.parameters``:
thicknesses, one station's chord, twist, pitch axis, span position or offset).
Given their covariance :math:`\\boldsymbol\\Sigma_p` (stated manufacturing or
measurement tolerances), the first-order covariance of the positions of nodes
:math:`k` and :math:`l` of a partition mesh made on the nominal blade is

.. math:: \\boldsymbol\\Sigma_{kl} = \\mathbf J_k\\,\\boldsymbol\\Sigma_p\\,\\mathbf J_l^\\mathsf T,
   \\qquad \\mathbf J_k = \\partial\\mathbf X_k/\\partial\\mathbf p \\in \\mathbb R^{3\\times n},

with the columns of :math:`\\mathbf J_k` from :func:`~implicit_geometry_kernel.mesh.shell.morph.node_jacobian`
(frozen topology, R9.19), one per parameter (R9.22). Nothing is sampled: the
mesh is morphed onto two blades per parameter.

Geometry only: the result is the spread of node positions. Carrying it into
stiffness, mass or response is the consumer's chain rule on top.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np

from implicit_geometry_kernel.blade.parameters import parameter_value, with_parameter
from implicit_geometry_kernel.mesh.shell.morph import _MorphPlan


def _check_covariance(cov: np.ndarray) -> None:
    """Square, finite, symmetric and positive semi-definite (as ``section.properties.tolerance``)."""
    if cov.ndim != 2 or cov.shape[0] != cov.shape[1]:
        raise ValueError(f"covariance must be square, got shape {cov.shape}")
    if not np.all(np.isfinite(cov)):
        raise ValueError("covariance must be finite")
    scale = max(float(np.max(np.abs(cov))), 1e-300) if cov.size else 1.0
    if not np.allclose(cov, cov.T, rtol=1e-10, atol=1e-12 * scale):
        raise ValueError("covariance must be symmetric")
    if cov.size and float(np.min(np.linalg.eigvalsh(0.5 * (cov + cov.T)))) < -1e-10 * scale:
        raise ValueError("covariance must be positive semi-definite")


@dataclass(frozen=True)
class NodePositionJacobian:
    """Derivatives of every node position of a mesh with respect to named blade inputs.

    Attributes
    ----------
    parameters:
        Parameter names (``blade.parameters``), in column order.
    point:
        The nominal parameter values, read from the blade.
    nodes:
        ``(n_nodes, 3)`` nominal node positions (the mesh's own).
    matrix:
        ``(n_nodes, 3, len(parameters))`` derivatives ``dX_k / dp_j`` (R9.19).
    """

    parameters: tuple[str, ...]
    point: np.ndarray
    nodes: np.ndarray
    matrix: np.ndarray

    @property
    def n_nodes(self) -> int:
        """Number of nodes."""
        return int(self.matrix.shape[0])

    def column(self, name: str) -> np.ndarray:
        """``(n_nodes, 3)`` derivative of every node in one parameter."""
        try:
            j = self.parameters.index(name)
        except ValueError:
            raise KeyError(name) from None
        return self.matrix[:, :, j].copy()

    def flat(self) -> np.ndarray:
        """``(3 n_nodes, n)`` Jacobian, rows ``x0, y0, z0, x1, ...``."""
        return self.matrix.reshape(-1, self.matrix.shape[2])

    def linearised(self, point: Any) -> np.ndarray:
        """First-order prediction of the node positions at another parameter vector."""
        dp = np.asarray(point, float).reshape(-1) - self.point
        if dp.size != self.point.size:
            raise ValueError(f"{dp.size} values for {self.point.size} parameters")
        return self.nodes + self.matrix @ dp


def node_position_jacobian(
    mesh: Any,
    geo: Any,
    names: Sequence[str],
    *,
    dp: Sequence[float] | float | None = None,
) -> NodePositionJacobian:
    """Jacobian of every node position of ``mesh`` in named inputs of ``geo``.

    ``mesh`` is a partition mesh made on ``geo``. Each column is
    :func:`~implicit_geometry_kernel.mesh.shell.morph.node_jacobian` in one
    input of ``blade.parameters``: the mesh is morphed onto
    ``with_parameter(geo, name, p ± dp)`` with its topology frozen. ``dp`` is a
    step per parameter or one for all (default ``1e-6 * max(1, |p|)``).

    Raises
    ------
    ValueError
        If no names are given, a name repeats or is not a blade input, a step
        is not positive, or the topology changes inside ``p ± dp`` (a partition
        is missing on one of the morphed blades).
    """
    pnames = tuple(str(v) for v in names)
    n = len(pnames)
    if n == 0:
        raise ValueError("names needs at least one parameter")
    if len(set(pnames)) != n:
        raise ValueError("parameter names must be distinct")
    p0 = np.array([parameter_value(geo, nm) for nm in pnames], float)
    if dp is None:
        steps = 1e-6 * np.maximum(1.0, np.abs(p0))
    else:
        steps = np.broadcast_to(np.asarray(dp, float), (n,)).copy()
    if np.any(~(steps > 0.0)):
        raise ValueError("dp must be positive")
    nodes = np.asarray(mesh.nodes, float)
    matrix = np.zeros((len(nodes), 3, n))
    plan = _MorphPlan(mesh, geo)  # the nominal blade is cut once for every column
    for j, (nm, v, h) in enumerate(zip(pnames, p0, steps)):
        plus = plan.apply(with_parameter(geo, nm, float(v + h)))
        minus = plan.apply(with_parameter(geo, nm, float(v - h)))
        matrix[:, :, j] = (plus - minus) / (2.0 * h)
    return NodePositionJacobian(pnames, p0, nodes.copy(), matrix)


@dataclass(frozen=True)
class NodePositionCovariance:
    """First-order covariance of node positions (R9.22).

    The full ``(3 n_nodes, 3 n_nodes)`` matrix is not stored; every block is
    formed on demand from the Jacobian, so a large mesh costs ``O(n_nodes n)``.

    Attributes
    ----------
    jacobian:
        The :class:`NodePositionJacobian` it was propagated through.
    parameter_covariance:
        ``(n, n)`` covariance of the parameters.
    """

    jacobian: NodePositionJacobian
    parameter_covariance: np.ndarray

    @property
    def parameters(self) -> tuple[str, ...]:
        """Parameter names, in column order."""
        return self.jacobian.parameters

    def _node(self, k: int) -> np.ndarray:
        n = self.jacobian.n_nodes
        if not -n <= int(k) < n:
            raise IndexError(f"node {k} out of range for {n} nodes")
        return self.jacobian.matrix[int(k)]

    def cov(self, k: int, l: int | None = None) -> np.ndarray:
        """``(3, 3)`` covariance of node ``k`` (with itself, or with node ``l``)."""
        a = self._node(k)
        b = a if l is None else self._node(l)
        out = a @ self.parameter_covariance @ b.T
        return 0.5 * (out + out.T) if l is None else out

    def covariances(self) -> np.ndarray:
        """``(n_nodes, 3, 3)`` covariance of every node with itself."""
        j = self.jacobian.matrix
        out = np.einsum("kai,ij,kbj->kab", j, self.parameter_covariance, j)
        return 0.5 * (out + np.swapaxes(out, 1, 2))

    def std(self) -> np.ndarray:
        """``(n_nodes, 3)`` standard deviation of each coordinate."""
        j = self.jacobian.matrix
        var = np.einsum("kai,ij,kaj->ka", j, self.parameter_covariance, j)
        return np.sqrt(np.maximum(var, 0.0))

    def radial_std(self) -> np.ndarray:
        """``(n_nodes,)`` root-mean-square displacement, ``sqrt(trace(cov_k))``."""
        return np.sqrt(np.sum(self.std() ** 2, axis=1))

    def std_along(self, directions: Any) -> np.ndarray:
        """``(n_nodes,)`` standard deviation of the displacement along one direction per node.

        ``directions`` is ``(3,)`` (one for all) or ``(n_nodes, 3)``, for example
        the unit normals of the mid-surface; each row is normalised. Rows of
        zero length give zero.
        """
        d = np.asarray(directions, float)
        n = self.jacobian.n_nodes
        d = np.broadcast_to(d, (n, 3)) if d.shape == (3,) else d
        if d.shape != (n, 3):
            raise ValueError(f"directions must be (3,) or ({n}, 3), got {np.shape(directions)}")
        length = np.linalg.norm(d, axis=1)
        u = np.divide(d, length[:, None], out=np.zeros_like(d), where=length[:, None] > 0.0)
        g = np.einsum("ka,kai->ki", u, self.jacobian.matrix)
        var = np.einsum("ki,ij,kj->k", g, self.parameter_covariance, g)
        return np.sqrt(np.maximum(var, 0.0))

    def correlation(self, k: int, l: int, direction_k: Any, direction_l: Any | None = None) -> float:
        """Correlation of the displacements of nodes ``k`` and ``l`` along given directions.

        ``direction_l`` defaults to ``direction_k``. ``nan`` if either is exact.
        """
        uk = np.asarray(direction_k, float).reshape(3)
        ul = uk if direction_l is None else np.asarray(direction_l, float).reshape(3)
        gk, gl = uk @ self._node(k), ul @ self._node(l)
        c = self.parameter_covariance
        sk, sl = float(np.sqrt(max(gk @ c @ gk, 0.0))), float(np.sqrt(max(gl @ c @ gl, 0.0)))
        if sk == 0.0 or sl == 0.0:
            return float("nan")
        return float(gk @ c @ gl) / (sk * sl)

    def full(self, nodes: Sequence[int] | None = None) -> np.ndarray:
        """Covariance of the stacked coordinates of ``nodes`` (all by default), ``(3m, 3m)``.

        Rows are ``x, y, z`` of the first node, then the next. Mind the size on a
        large mesh: pass the nodes you need.
        """
        j = self.jacobian.matrix if nodes is None else self.jacobian.matrix[np.asarray(nodes, int)]
        flat = j.reshape(-1, j.shape[2])
        out = flat @ self.parameter_covariance @ flat.T
        return 0.5 * (out + out.T)

    def variance_shares(self, k: int, direction: Any) -> dict[str, float]:
        """Share of node ``k``'s variance along ``direction`` owed to each parameter.

        They sum to one; with independent parameters each is non-negative,
        while correlated ones can give a negative share.
        """
        u = np.asarray(direction, float).reshape(3)
        g = u @ self._node(k)
        c = self.parameter_covariance
        var = float(g @ c @ g)
        if var <= 0.0:
            return {nm: 0.0 for nm in self.parameters}
        return {nm: float(v / var) for nm, v in zip(self.parameters, g * (c @ g))}


def node_position_covariance(
    mesh: Any,
    geo: Any,
    names: Sequence[str],
    cov: Any,
    *,
    dp: Sequence[float] | float | None = None,
) -> NodePositionCovariance:
    """First-order covariance of the node positions of ``mesh`` from tolerances on inputs of ``geo`` (R9.22).

    ``cov`` is the ``(n, n)`` covariance of the named inputs, or a length-``n``
    vector of variances for independent ones (see
    :func:`~implicit_geometry_kernel.section.properties.tolerance.parameter_covariance`
    and :func:`~implicit_geometry_kernel.section.properties.tolerance.tolerance_std`).
    The Jacobian comes from :func:`node_position_jacobian`. Valid while the
    node positions are close to linear over the tolerance band and the band
    does not change the mesh's topology (R9.19).
    """
    n = len(tuple(names))
    c = np.asarray(cov, float)
    if c.ndim == 1:
        if c.size != n:
            raise ValueError(f"{c.size} variances for {n} parameters")
        if np.any(c < 0.0):
            raise ValueError("variances must be non-negative")
        c = np.diag(c)
    if c.shape != (n, n):
        raise ValueError(f"covariance must be {n} by {n}, got {c.shape}")
    _check_covariance(c)
    jac = node_position_jacobian(mesh, geo, names, dp=dp)
    return NodePositionCovariance(jac, 0.5 * (c + c.T))


__all__ = [
    "NodePositionCovariance",
    "NodePositionJacobian",
    "node_position_covariance",
    "node_position_jacobian",
]
