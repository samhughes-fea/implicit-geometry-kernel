"""Fibre paths on a partition patch: geodesics and fixed-angle curves (plan W7).

A fibre laid on the loft either follows a **geodesic** of the surface (the path a
straight tow takes with no in-plane bending) or holds a **fixed angle** to a
reference direction (the ply angle of a layup table). Both are curves
``u(s) = (t(s), z(s))`` on a :class:`~implicit_geometry_kernel.blade.patch.PartitionPatch`,
integrated in arc length ``s`` with the first and second fundamental forms of the
patch (R8.24, R8.25):

* geodesic: ``u''^k + Gamma^k_ij u'^i u'^j = 0`` with the Christoffel symbols
  ``Gamma^k_ij = g^kl (x_ij . x_l)``. A ruled patch may have a crease along a station
  (``x_z`` jumps there); the geodesic crosses it with its component along the crease
  unchanged, as on the unfolded surface;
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


def _at(patch: Any, t: float, z: float, bay: int | None = None) -> dict[str, np.ndarray]:
    return {k: v[0] for k, v in patch.derivatives_many(t, z, bay=bay).items()}


def _frame(patch: Any, t: float, z: float, axis: np.ndarray,
           bay: int | None = None) -> tuple[dict, np.ndarray, np.ndarray, np.ndarray]:
    d = _at(patch, t, z, bay)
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


def _geodesic_rhs(patch: Any, bay: int | None = None) -> Callable[[np.ndarray], np.ndarray]:
    def rhs(state: np.ndarray) -> np.ndarray:
        t, z, vt, vz = state
        d = _at(patch, float(t), float(z), bay)
        xu = (d["x_t"], d["x_z"])
        xuu = ((d["x_tt"], d["x_tz"]), (d["x_tz"], d["x_zz"]))
        g = np.array([[xu[a] @ xu[b] for b in range(2)] for a in range(2)])
        rhs_l = np.array([[[xuu[i][j] @ xu[m] for m in range(2)] for j in range(2)] for i in range(2)])
        gamma = np.einsum("km,ijm->kij", np.linalg.inv(g), rhs_l)
        v = np.array([vt, vz])
        acc = -np.einsum("kij,i,j->k", gamma, v, v)
        return np.array([vt, vz, acc[0], acc[1]])
    return rhs


def _rk4(rhs: Callable[[np.ndarray], np.ndarray], state: np.ndarray, h: float) -> np.ndarray:
    k1 = rhs(state)
    k2 = rhs(state + 0.5 * h * k1)
    k3 = rhs(state + 0.5 * h * k2)
    k4 = rhs(state + h * k3)
    return state + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)


def across_station(before: dict, after: dict, rate: np.ndarray) -> np.ndarray:
    """``u'`` of geodesics past a crease along a station, ``(n, 2)``, from ``u'`` before it.

    The crease runs along ``x_t``, which both sides share. Unfolded about it the
    surface is smooth, so the tangent keeps its component along the crease and the
    size of the one across it. ``before`` and ``after`` are the patch's derivatives on
    each side (``PartitionPatch.derivatives_many`` with ``bay``).
    """
    xt, xz = after["x_t"], after["x_z"]
    size = np.linalg.norm(xt, axis=1)
    e = xt / size[:, None]
    tan = rate[:, :1] * before["x_t"] + rate[:, 1:] * before["x_z"]
    along = np.einsum("ij,ij->i", tan, e)
    across = np.linalg.norm(tan - along[:, None] * e, axis=1)
    lean = np.einsum("ij,ij->i", xz, e)
    vz = np.sign(rate[:, 1]) * across / np.linalg.norm(xz - lean[:, None] * e, axis=1)
    return np.column_stack([(along - vz * lean) / size, vz])


def _step_to(rhs: Callable[[np.ndarray], np.ndarray], state: np.ndarray, h: float, z: float) -> tuple[np.ndarray, float]:
    """The part of the step ``h`` that lands on span position ``z``: ``(state, step)``."""
    lo, hi = 0.0, h
    f_lo, f_hi = float(state[1]) - z, float(_rk4(rhs, state, h)[1]) - z
    step, out = hi, state
    for _ in range(60):
        step = hi - f_hi * (hi - lo) / (f_hi - f_lo)
        out = _rk4(rhs, state, step)
        f = float(out[1]) - z
        if abs(f) <= _TOL.solve * max(1.0, abs(z)):
            break
        if (f > 0.0) == (f_hi > 0.0):
            hi, f_hi = step, f
        else:
            lo, f_lo = step, f
    out[1] = z
    return out, step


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
            accels: list | None = None, angle: float | None = None, bays: list | None = None) -> FibrePath:
    """Sample the path's Darboux frame analytically (R8.30).

    ``rates`` and ``accels`` are the geodesic integrator's ``u'`` and ``u''`` at each
    sample; ``bays`` the bay of a ruled patch each sample is read in; ``angle`` (rad) the
    fixed angle. The tangent, ``kappa_g``, ``kappa_n`` and
    ``tau_g`` come from the patch's derivatives and forms, not from differences of the
    samples.
    """
    uv_a = np.asarray(uv, float)
    t, z = uv_a[:, 0], uv_a[:, 1]
    dm = patch.derivatives_many(t, z, bay=bays)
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
    ``max_length`` (R8.24). On a patch ruled between stations a step ends on each station
    it crosses, where the path is carried over the crease as on the unfolded surface.
    """
    _check_start(patch, t0, z0)
    ax = np.asarray(axis, float)
    h = float(step) if step is not None else _default_step(patch)
    zk = np.asarray(patch.z, float)
    ruled = patch.z_interp == "linear"
    bay = int(np.clip(np.searchsorted(zk, z0, side="right") - 1, 0, zk.size - 2)) if ruled else None
    a = np.radians(float(angle_deg))

    def start(k: int | None) -> np.ndarray:
        d, _n, e1, e2 = _frame(patch, t0, z0, ax, k)
        return _param_rate(d, np.cos(a) * e1 + np.sin(a) * e2)

    v = start(bay)
    if bay and v[1] < 0.0 and z0 <= zk[bay]:  # it leaves a station inboard: that bay's tangent plane
        bay -= 1
        v = start(bay)
    state = np.array([t0, z0, v[0], v[1]], float)
    rhs = _geodesic_rhs(patch, bay)
    uv = [state[:2].copy()]
    rates = [state[2:].copy()]
    accels = [rhs(state)[2:]]
    bays = [bay]
    limit = float("inf") if max_length is None else float(max_length)
    s = 0.0
    while s + h <= limit + _TOL.coincident:
        nxt, taken = _rk4(rhs, state, h), h
        crease = None
        if bay is not None:  # the next station of a ruled patch, where x_z jumps
            k = bay + 1 if nxt[1] > state[1] else bay
            if 0 < k < zk.size - 1 and (nxt[1] - zk[k]) * (state[1] - zk[k]) < 0.0:
                nxt, taken = _step_to(rhs, state, h, float(zk[k]))
                crease = 2 * k - 1 - bay  # the bay on the station's other side
        if not _inside(patch, float(nxt[0]), float(nxt[1])):
            break
        state, s = nxt, s + taken
        if crease is not None:
            sides = [patch.derivatives_many(state[0], state[1], bay=k) for k in (bay, crease)]
            state = np.concatenate([state[:2], across_station(sides[0], sides[1], state[None, 2:])[0]])
            bay, rhs = crease, _geodesic_rhs(patch, crease)
        uv.append(state[:2].copy())
        rates.append(state[2:].copy())
        accels.append(rhs(state)[2:])
        bays.append(bay)
    return _finish(patch, uv, ax, "geodesic", rates=rates, accels=accels, bays=bays if ruled else None)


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
