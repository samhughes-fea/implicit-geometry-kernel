"""In-plane Newton solves on ``SDFNode`` fields (the kernel as a geometry oracle)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

from implicit_geometry_kernel.sdf.analysis.distance import require_zero_set
from implicit_geometry_kernel.sdf.analysis.gradient import field_gradient
from implicit_geometry_kernel.sdf.nodes import SDFNode


@dataclass(frozen=True)
class SolveResult:
    """Projected points, their residual field values, a per-point convergence flag and the gradient method."""
    points: np.ndarray
    residual: np.ndarray
    converged: np.ndarray
    gradient_method: str = "analytic"


def _cap(step: np.ndarray, max_step: float) -> np.ndarray:
    n = np.linalg.norm(step, axis=1, keepdims=True)
    scale = np.minimum(1.0, np.divide(max_step, n, out=np.full_like(n, np.inf), where=n > 0.0))
    return step * scale


@dataclass(frozen=True)
class GeometrySolver:
    """Newton projection on a field's zero set.

    In-plane gradients are analytic (:func:`~implicit_geometry_kernel.sdf.field_gradient`,
    decision 0048). ``gradient="difference"`` selects central differences of step
    ``eps`` (metres) instead, for a tree that holds an opaque callable with no
    declared gradient; the method used is reported on every :class:`SolveResult`.
    The out-of-plane derivative (``plane=False``) is always a difference: the field
    is a distance in each plane only (R4 Limit 8).
    """

    tolerance: float = 1e-6
    max_step: float = 0.02
    iterations: int = 12
    eps: float = 1e-6
    gradient_method: str = "analytic"

    def __post_init__(self) -> None:
        if self.gradient_method not in ("analytic", "difference"):
            raise ValueError(f"gradient_method must be 'analytic' or 'difference', got {self.gradient_method!r}")

    def _phi(self, field: SDFNode, pts: np.ndarray) -> np.ndarray:
        return field.evaluate(pts).phi

    def gradient(self, field: SDFNode, pts: np.ndarray, plane: bool = True) -> np.ndarray:
        """``grad phi`` at points; the ``z`` part is zero when ``plane``.

        Parameters
        ----------
        field : implicit_geometry_kernel.sdf.SDFNode
            The field.
        pts : numpy.ndarray
            Points in xyz, shape ``(n, 3)``.
        plane : bool, optional
            In-plane gradient only (default True); otherwise ``d phi / d z`` is added
            as a central difference (the field is a distance in each plane only).

        Returns
        -------
        numpy.ndarray
            Gradient per point, shape ``(n, 3)``.

        Raises
        ------
        GradientUnavailable
            With ``gradient_method="analytic"``, if the tree holds an opaque node with
            no declared gradient.
        """
        pts = np.asarray(pts, dtype=np.float64)
        n = pts.shape[0]
        g = np.zeros((n, 3))
        if self.gradient_method == "analytic":
            g[:, :2] = field_gradient(field, pts)[1]
            dims_fd: tuple[int, ...] = () if plane else (2,)
        else:
            dims_fd = (0, 1) if plane else (0, 1, 2)
        for d in dims_fd:
            o = np.zeros(3)
            o[d] = self.eps
            g[:, d] = (self._phi(field, pts + o) - self._phi(field, pts - o)) / (2 * self.eps)
        return g

    def project(self, field: SDFNode, pts: np.ndarray, plane: bool = True) -> SolveResult:
        """Move points onto the zero set of ``field`` by damped Newton steps along the gradient.

        Parameters
        ----------
        field : implicit_geometry_kernel.sdf.SDFNode
            The field.
        pts : numpy.ndarray
            Points in xyz, shape ``(n, 3)``.
        plane : bool, optional
            Differentiate in x and y only, so points stay in their ``z`` plane (default
            True).

        Returns
        -------
        SolveResult
            Points, residual ``|phi|`` and a converged flag per point.

        Raises
        ------
        ZeroSetError
            If the tree erodes a field whose zero set is a ``"superset"`` of the
            boundary (decision 0056).
        """
        require_zero_set(field, "GeometrySolver.project")
        p = np.array(pts, dtype=np.float64, copy=True)
        f = self._phi(field, p)
        for _ in range(self.iterations):
            todo = np.abs(f) > self.tolerance
            if not todo.any():
                break
            q = p[todo]
            g = self.gradient(field, q, plane)
            g2 = np.einsum("ij,ij->i", g, g)
            # A zero or undefined gradient has no Newton step: the point stays and is
            # reported as not converged (decision 0048, no guard).
            usable = np.isfinite(g2) & (g2 > 0.0)
            step = np.zeros_like(q)
            step[usable] = -(f[todo][usable] / g2[usable])[:, None] * g[usable]
            step = _cap(step, self.max_step)
            trial = q + step
            ft = self._phi(field, trial)
            better = np.abs(ft) < np.abs(f[todo])
            idx = np.nonzero(todo)[0][better]
            p[idx] = trial[better]
            f[idx] = ft[better]
            if not better.any():
                break
        return SolveResult(p, np.abs(f), np.abs(f) <= self.tolerance, self.gradient_method)

    def intersect(self, a: SDFNode, b: SDFNode, pts: np.ndarray) -> SolveResult:
        """In-plane solve of ``phi_a = phi_b = 0``.

        Parameters
        ----------
        a, b : implicit_geometry_kernel.sdf.SDFNode
            The two fields.
        pts : numpy.ndarray
            Points in xyz, shape ``(n, 3)``.

        Returns
        -------
        SolveResult
            Points, residual ``|phi|`` and a converged flag per point.
        """
        require_zero_set(a, "GeometrySolver.intersect")
        require_zero_set(b, "GeometrySolver.intersect")
        p = np.array(pts, dtype=np.float64, copy=True)
        fa, fb = self._phi(a, p), self._phi(b, p)
        res = np.maximum(np.abs(fa), np.abs(fb))
        for _ in range(self.iterations):
            todo = res > self.tolerance
            if not todo.any():
                break
            q = p[todo]
            ga = self.gradient(a, q)[:, :2]
            gb = self.gradient(b, q)[:, :2]
            det = ga[:, 0] * gb[:, 1] - ga[:, 1] * gb[:, 0]
            ok = np.abs(det) > 1e-12
            dx = np.zeros((q.shape[0], 3))
            dx[ok, 0] = (-fa[todo][ok] * gb[ok, 1] + fb[todo][ok] * ga[ok, 1]) / det[ok]
            dx[ok, 1] = (-fb[todo][ok] * ga[ok, 0] + fa[todo][ok] * gb[ok, 0]) / det[ok]
            dx = _cap(dx, self.max_step)
            trial = q + dx
            ta, tb = self._phi(a, trial), self._phi(b, trial)
            tres = np.maximum(np.abs(ta), np.abs(tb))
            better = ok & (tres < res[todo])
            idx = np.nonzero(todo)[0][better]
            p[idx] = trial[better]
            fa[idx], fb[idx], res[idx] = ta[better], tb[better], tres[better]
            if not better.any():
                break
        return SolveResult(p, res, res <= self.tolerance, self.gradient_method)

    def zero_along(self, field: SDFNode, pts: np.ndarray, dirs: np.ndarray,
                   slope: np.ndarray) -> SolveResult:
        """Find the zero of ``field`` along a ray from each point.

        Parameters
        ----------
        field : implicit_geometry_kernel.sdf.SDFNode
            The field.
        pts : numpy.ndarray
            Points in xyz, shape ``(n, 3)``.
        dirs : numpy.ndarray
            Search direction per point, shape ``(n, 3)``.
        slope : numpy.ndarray
            Derivative of ``phi`` along each direction, held fixed (a chord step), shape
            ``(n,)``.

        Returns
        -------
        SolveResult
            Points, residual and a flag that is set when converged at a non-negative
            step.
        """
        p = np.asarray(pts, dtype=np.float64)
        d = np.asarray(dirs, dtype=np.float64)
        t = np.zeros(p.shape[0])
        s = np.asarray(slope, dtype=np.float64)
        for _ in range(self.iterations):
            phi = self._phi(field, p + t[:, None] * d)
            if np.max(np.abs(phi), initial=0.0) <= self.tolerance:
                break
            t -= phi / s
        out = p + t[:, None] * d
        res = np.abs(self._phi(field, out))
        return SolveResult(out, res, (res <= self.tolerance) & (t >= 0.0), "none")


#: A distance field with its analytic gradient: ``p -> (phi, gradient)``.
GradientField = Callable[[np.ndarray], "tuple[float, np.ndarray]"]


def intersect_fields(a: GradientField, b: GradientField, p0, *, tol: float = 1e-13,
                     max_iter: int = 30) -> tuple[np.ndarray, float]:
    """Newton solve of ``phi_a = phi_b = 0`` in the plane, with analytic gradients.

    The two stacked distance fields of decision 0017: each callable returns its
    signed distance and gradient at a point, so no finite differences are
    taken. Returns ``(point, residual)``, the residual being the larger
    ``|phi|`` at the point. Raises ``ValueError`` when the fields are tangent
    (the two gradients parallel), where the meeting point is not determined.
    """
    p = np.asarray(p0, dtype=np.float64)[:2].copy()
    fa, ga = a(p)
    fb, gb = b(p)
    for _ in range(max_iter):
        jac = np.array([np.asarray(ga, float)[:2], np.asarray(gb, float)[:2]])
        det = float(np.linalg.det(jac))
        if abs(det) < 1e-12:
            raise ValueError("the two fields are tangent here; their meeting point is not determined")
        step = np.linalg.solve(jac, -np.array([fa, fb]))
        p = p + step
        fa, ga = a(p)
        fb, gb = b(p)
        if float(np.linalg.norm(step)) <= tol * max(1.0, float(np.linalg.norm(p))):
            break
    return p, float(max(abs(fa), abs(fb)))
