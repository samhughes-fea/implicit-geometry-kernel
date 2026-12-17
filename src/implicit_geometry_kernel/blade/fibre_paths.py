"""Fibre paths on a partition patch: geodesics and fixed-angle curves (plan W7).

A fibre laid on the loft either follows a **geodesic** of the surface (the path a
straight tow takes with no in-plane bending) or holds a **fixed angle** to a
reference direction (the ply angle of a layup table). Both are curves
``u(s) = (t(s), z(s))`` on a :class:`~implicit_geometry_kernel.blade.patch.PartitionPatch`,
integrated in arc length ``s`` with the first and second fundamental forms of the
patch (R8.24, R8.25):

* geodesic: ``u''^k + Gamma^k_ij u'^i u'^j = 0`` with the Christoffel symbols
  ``Gamma^k_ij = g^kl (x_ij . x_l)``;
* fixed angle: ``x_u u' = cos(a) e_1 + sin(a) e_2`` where ``e_1`` is the
  reference axis projected onto the tangent plane and ``e_2 = n x e_1``.

Every path reports its Darboux frame (R8.30): the geodesic curvature
``kappa_g = T' . (n x T)`` (1/m), the in-plane bending a tow must take to follow
it (zero on a geodesic, and on a fixed-angle path the steering the ply table asks
for); the normal curvature ``kappa_n``, its bending out of the tangent plane; and
the geodesic torsion ``tau_g``, the twist of the surface normal about the tow. All
three, and the tangent, come from the patch's analytic derivatives at each sample,
not from differences of the samples. The angle to the reference axis is reported
along every path. Geometry only (decision 0001): which paths a
fabric can follow, and how it shears to do so, is the materials package's
question.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Sequence

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL


@dataclass(frozen=True)
class FibrePath:
    """A sampled curve on a partition patch.

    Attributes
    ----------
    t, z:
        Patch coordinates of each sample, ``(n,)``.
    points:
        ``(n, 3)`` positions.
    tangent:
        ``(n, 3)`` unit tangents.
    s:
        Arc length from the start, ``(n,)`` metres.
    angle:
        Angle (rad) from the projected reference axis to the tangent, about the
        patch normal, ``(n,)``.
    geodesic_curvature:
        ``kappa_g`` (1/m), ``(n,)``: zero on a geodesic.
    kind:
        ``"geodesic"`` or ``"fixed_angle"``.
    normal_curvature:
        ``kappa_n = II(T, T)`` (1/m), ``(n,)``: the bending of the tow out of the
        tangent plane, positive towards the patch normal (Euler's formula
        ``k1 cos^2 + k2 sin^2`` of the angle from the first principal direction).
    geodesic_torsion:
        ``tau_g = II(T, n x T)`` (1/m), ``(n,)``: the twist of the surface normal about
        the tow, ``(k2 - k1) sin cos`` of that angle; zero along a principal direction.
    """

    t: np.ndarray
    z: np.ndarray
    points: np.ndarray
    tangent: np.ndarray
    s: np.ndarray
    angle: np.ndarray
    geodesic_curvature: np.ndarray
    kind: str
    normal_curvature: np.ndarray
    geodesic_torsion: np.ndarray


def _frame(patch: Any, t: float, z: float, axis: np.ndarray) -> tuple[dict, np.ndarray, np.ndarray, np.ndarray]:
    d = patch.derivatives(t, z)
    n = np.cross(d["x_t"], d["x_z"])
    n = n / np.linalg.norm(n)
    e1 = axis - (axis @ n) * n
    norm = float(np.linalg.norm(e1))
    if norm < 1e-9:
        raise ValueError(f"the reference axis is normal to the patch at (t, z) = ({t:g}, {z:g})")
    e1 = e1 / norm
    return d, n, e1, np.cross(n, e1)


def _param_rate(d: dict, direction: np.ndarray) -> np.ndarray:
    """``u'`` with ``x_u u' = direction`` (direction in the tangent plane)."""
    jac = np.column_stack([d["x_t"], d["x_z"]])
    return np.linalg.lstsq(jac, direction, rcond=None)[0]


def _geodesic_rhs(patch: Any) -> Callable[[np.ndarray], np.ndarray]:
    def rhs(state: np.ndarray) -> np.ndarray:
        t, z, vt, vz = state
        d = patch.derivatives(float(t), float(z))
        xu = (d["x_t"], d["x_z"])
        xuu = ((d["x_tt"], d["x_tz"]), (d["x_tz"], d["x_zz"]))
        g = np.array([[xu[a] @ xu[b] for b in range(2)] for a in range(2)])
        rhs_l = np.array([[[xuu[i][j] @ xu[m] for m in range(2)] for j in range(2)] for i in range(2)])
        gamma = np.einsum("km,ijm->kij", np.linalg.inv(g), rhs_l)
        v = np.array([vt, vz])
        acc = -np.einsum("kij,i,j->k", gamma, v, v)
        return np.array([vt, vz, acc[0], acc[1]])
    return rhs


def _inside(patch: Any, t: float, z: float) -> bool:
    return 0.0 <= t <= 1.0 and float(patch.z[0]) <= z <= float(patch.z[-1])


def _forms(dm: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Unit normals, first forms ``g`` and second forms ``b`` at each sample, ``(n, 3)``, ``(n, 2, 2)``."""
    xt, xz = dm["x_t"], dm["x_z"]
    n = np.cross(xt, xz)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    xu = np.stack([xt, xz], axis=1)                                # (n, 2, 3)
    xuu = np.stack([np.stack([dm["x_tt"], dm["x_tz"]], 1), np.stack([dm["x_tz"], dm["x_zz"]], 1)], 1)
    g = np.einsum("nik,njk->nij", xu, xu)
    b = np.einsum("nijk,nk->nij", xuu, n)
    return n, g, b


def _components(dm: dict, g: np.ndarray, vec: np.ndarray) -> np.ndarray:
    """``alpha`` with ``x_u alpha = vec`` for tangent vectors ``vec`` (normal equations of the 2x3 Jacobian)."""
    xu = np.stack([dm["x_t"], dm["x_z"]], axis=1)
    return np.linalg.solve(g, np.einsum("nik,nk->ni", xu, vec)[..., None])[..., 0]


def _finish(patch: Any, uv: list, axis: np.ndarray, kind: str, *, rates: list | None = None,
            accels: list | None = None, angle: float | None = None) -> FibrePath:
    """Sample the path's Darboux frame analytically (R8.30).

    ``rates`` and ``accels`` are the geodesic integrator's ``u'`` and ``u''`` at each
    sample; ``angle`` (rad) the fixed angle. The tangent, ``kappa_g``, ``kappa_n`` and
    ``tau_g`` come from the patch's derivatives and forms, not from differences of the
    samples.
    """
    uv_a = np.asarray(uv, float)
    t, z = uv_a[:, 0], uv_a[:, 1]
    dm = patch.derivatives_many(t, z)
    pts = dm["x"]
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    n, g, b = _forms(dm)
    xu = np.stack([dm["x_t"], dm["x_z"]], axis=1)
    e1 = axis - (n @ axis)[:, None] * n
    pa = np.linalg.norm(e1, axis=1)
    e1 /= pa[:, None]
    e2 = np.cross(n, e1)
    if angle is not None:
        tan = np.cos(angle) * e1 + np.sin(angle) * e2
        # nabla_T e1 . e2 = (a.n) <S T, e2> / |P a|: the steering that holds the angle
        kg = (n @ axis) / pa * np.einsum("ni,nij,nj->n", _components(dm, g, tan), b, _components(dm, g, e2))
    else:
        v = np.asarray(rates, float)
        acc = np.asarray(accels, float)
        d1 = np.einsum("nik,ni->nk", xu, v)                         # x' = x_u u'
        xuu = np.stack([np.stack([dm["x_tt"], dm["x_tz"]], 1), np.stack([dm["x_tz"], dm["x_zz"]], 1)], 1)
        d2 = np.einsum("nijk,ni,nj->nk", xuu, v, v) + np.einsum("nik,ni->nk", xu, acc)
        speed = np.linalg.norm(d1, axis=1)
        tan = d1 / speed[:, None]
        kg = np.einsum("nk,nk->n", np.cross(d1, d2), n) / speed**3
    angle_s = np.arctan2(np.einsum("ij,ij->i", tan, e2), np.einsum("ij,ij->i", tan, e1))
    alpha = _components(dm, g, tan)
    beta = _components(dm, g, np.cross(n, tan))
    kn = np.einsum("ni,nij,nj->n", alpha, b, alpha)
    tg = np.einsum("ni,nij,nj->n", alpha, b, beta)
    return FibrePath(t, z, pts, tan, s, angle_s, kg, kind, kn, tg)


def _check_start(patch: Any, t0: float, z0: float) -> None:
    if not _inside(patch, t0, z0):
        raise ValueError(f"start (t, z) = ({t0:g}, {z0:g}) is outside the patch")


def _default_step(patch: Any) -> float:
    g = np.asarray(patch.grid, float)
    extent = max(float(np.ptp(g[..., 0])), float(np.ptp(g[..., 1])), float(np.ptp(g[..., 2])))
    return extent / 400.0


def geodesic_path(patch: Any, t0: float, z0: float, angle_deg: float, *,
                  axis: Sequence[float] = (0.0, 0.0, 1.0), step: float | None = None,
                  max_length: float | None = None) -> FibrePath:
    """The geodesic from ``(t0, z0)`` that starts at ``angle_deg`` from the projected ``axis``.

    Integrated by fourth-order Runge-Kutta in arc length (step ``step`` metres,
    default 1/400 of the patch's extent) until it leaves the patch or reaches
    ``max_length`` (R8.24).
    """
    _check_start(patch, t0, z0)
    ax = np.asarray(axis, float)
    h = float(step) if step is not None else _default_step(patch)
    d, _n, e1, e2 = _frame(patch, t0, z0, ax)
    a = np.radians(float(angle_deg))
    v = _param_rate(d, np.cos(a) * e1 + np.sin(a) * e2)
    state = np.array([t0, z0, v[0], v[1]], float)
    rhs = _geodesic_rhs(patch)
    uv = [state[:2].copy()]
    rates = [state[2:].copy()]
    accels = [rhs(state)[2:]]
    limit = float("inf") if max_length is None else float(max_length)
    s = 0.0
    while s + h <= limit + _TOL.coincident:
        k1 = rhs(state)
        k2 = rhs(state + 0.5 * h * k1)
        k3 = rhs(state + 0.5 * h * k2)
        k4 = rhs(state + h * k3)
        nxt = state + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        if not _inside(patch, float(nxt[0]), float(nxt[1])):
            break
        state, s = nxt, s + h
        uv.append(state[:2].copy())
        rates.append(state[2:].copy())
        accels.append(rhs(state)[2:])
    return _finish(patch, uv, ax, "geodesic", rates=rates, accels=accels)


def fixed_angle_path(patch: Any, t0: float, z0: float, angle_deg: float, *,
                     axis: Sequence[float] = (0.0, 0.0, 1.0), step: float | None = None,
                     max_length: float | None = None) -> FibrePath:
    """The curve from ``(t0, z0)`` that holds ``angle_deg`` to the projected ``axis`` (R8.25).

    Integrated by fourth-order Runge-Kutta in arc length, as :func:`geodesic_path`.
    """
    _check_start(patch, t0, z0)
    ax = np.asarray(axis, float)
    h = float(step) if step is not None else _default_step(patch)
    a = np.radians(float(angle_deg))

    def rate(u: np.ndarray) -> np.ndarray:
        d, _n, e1, e2 = _frame(patch, float(u[0]), float(u[1]), ax)
        return _param_rate(d, np.cos(a) * e1 + np.sin(a) * e2)

    u = np.array([t0, z0], float)
    uv = [u.copy()]
    limit = float("inf") if max_length is None else float(max_length)
    s = 0.0
    while s + h <= limit + _TOL.coincident:
        try:
            k1 = rate(u)
            k2 = rate(u + 0.5 * h * k1)
            k3 = rate(u + 0.5 * h * k2)
            k4 = rate(u + h * k3)
        except ValueError as exc:
            from implicit_geometry_kernel.provenance import emit_event
            emit_event("stop", "blade.fibre_paths", "the path left its patch and ends here", error=str(exc))
            break
        nxt = u + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        if not _inside(patch, float(nxt[0]), float(nxt[1])):
            break
        u, s = nxt, s + h
        uv.append(u.copy())
    return _finish(patch, uv, ax, "fixed_angle", angle=a)


__all__ = ["FibrePath", "fixed_angle_path", "geodesic_path"]
