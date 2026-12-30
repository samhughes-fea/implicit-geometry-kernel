"""Smooth partition patches x(t, z) with analytic derivatives and curvature (decision 0017).

A :class:`PartitionPatch` rebuilds one partition of the shell (a skin partition
or a web) as a smooth surface from its run at a list of span stations:

* across the partition, each station's run is splined through its own points
  by normalised arc length ``t`` (not-a-knot cubic, C2), sampled at ``n_t``
  values of ``t``, and those samples are splined again in ``t``;
* along the span, each of those ``t`` rows is a PCHIP law in ``z`` (C1), checked
  for station density like any PCHIP law (decision 0014).

From the patch the kernel evaluates ``x``, ``x_t``, ``x_z``, ``x_tt``, ``x_tz``
and ``x_zz`` analytically (no finite differences), and from them the unit
normal, the principal curvatures ``k1 <= k2`` with their directions, and a
kind tag. :meth:`PartitionPatch.closest` projects points onto the patch by
Newton's method on (t, z), so the signed distance and its gradient (the normal)
near the surface come from the same analytic derivatives, and
:meth:`PartitionPatch.distance` adds the distance's Hessian from the principal
curvatures at the foot
(:func:`~implicit_geometry_kernel.sdf.shapes.smooth_curve.distance_hessian`).

Accuracy is set by the run's own points: on a circular section the interior
curvature is within about 0.1 % of the mid-surface radius. Near a partition end,
a vertex the section inserted on a chord (a cap edge or web foot) can move the
end curvature by several per cent.

Sign convention: the normal is ``x_t x x_z`` normalised; a curvature is positive
when the surface bends towards the normal.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, ClassVar, Sequence

import numpy as np

from implicit_geometry_kernel._numeric import offset_measure
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.sdf import distance_hessian
from implicit_geometry_kernel.structure import PchipLaw, SamplingReport, pchip_slopes
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL

CURVATURE_KINDS = ("FLAT", "SINGLY", "DOUBLY", "UMBILIC")
"""Surface kinds by principal curvature, the values of ``SurfaceTensors.kind``."""


def _spline_second(t: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Knot second derivatives of the not-a-knot cubic spline through ``(t, y)`` (C2).

    Not-a-knot ends keep the curvature at a partition's ends instead of forcing
    it to zero. ``y`` may be ``(n, m)``: each column is splined. Two knots give a
    line, three a parabola.
    """
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    n = len(t)
    m = np.zeros_like(y)
    if n < 3:
        return m
    h = np.diff(t)
    d = np.diff(y, axis=0) / (h[:, None] if y.ndim == 2 else h)
    if n == 3:
        m[:] = 2.0 * (d[1] - d[0]) / (h[0] + h[1])
        return m
    a = np.zeros((n, n))
    rhs = np.zeros_like(y)
    a[0, 0], a[0, 1], a[0, 2] = h[1], -(h[0] + h[1]), h[0]
    a[-1, -3], a[-1, -2], a[-1, -1] = h[-1], -(h[-2] + h[-1]), h[-2]
    for k in range(1, n - 1):
        a[k, k - 1] = h[k - 1]
        a[k, k] = 2.0 * (h[k - 1] + h[k])
        a[k, k + 1] = h[k]
        rhs[k] = 6.0 * (d[k] - d[k - 1])
    return np.linalg.solve(a, rhs)


def _chord(geo: Any, z: float, pts: np.ndarray) -> float:
    """The blade's chord at ``z``, the length the cut's tolerance is a share of; the run's extent without one."""
    interpolate = getattr(geo, "interpolate", None)
    if interpolate is not None:
        return float(interpolate(z)[0])
    return float(np.max(np.ptp(pts, axis=0)))


def bowed_seconds(t: np.ndarray, y: np.ndarray, bow: float) -> np.ndarray:
    """Second derivatives ``(edge, end, ...)`` of the cubic spline through ``(t, y)`` with no edge bowing more than ``bow`` (BG-308).

    A spline through points that crowd round a corner beside a long straight edge
    overshoots the edge far, as on a pinched blunt trailing edge. An edge whose spline would leave it
    by more than ``bow`` is kept straight, and the points on either side get splines of
    their own, until no curved edge bows more than that. A straight edge is the cut's
    own outline, which is within the cut's tolerance of the true curve, so keeping one
    straight never puts the curve further from the blade than the cut is. The test
    ``(|m_k| + |m_{k+1}|) h^2 / (9 sqrt 3)`` bounds the spline's offset from the edge's
    chord all along it, an S-shaped edge too (``|a^3 - a| <= 2 / (3 sqrt 3)`` on
    ``0 <= a <= 1``). With ``bow`` infinite this is the plain spline of :func:`_spline_second`.
    """
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    n = len(t)
    m = np.zeros((max(n - 1, 0), 2) + y.shape[1:])
    todo = [(0, n - 1)]
    while todo:
        i, j = todo.pop()
        if j - i < 2:
            continue
        mm = _spline_second(t[i:j + 1], y[i:j + 1])
        h = np.diff(t[i:j + 1])
        size = np.linalg.norm(mm.reshape(j - i + 1, -1), axis=1)
        off = (size[:-1] + size[1:]) * h * h / (9.0 * np.sqrt(3.0))
        k = int(np.argmax(off))
        if off[k] <= bow:
            m[i:j, 0], m[i:j, 1] = mm[:-1], mm[1:]
            continue
        todo += [(i, i + k), (i + k + 1, j)]
    return m


def bowed_eval(t: np.ndarray, y: np.ndarray, m: np.ndarray, tq: np.ndarray, order: int = 0) -> np.ndarray:
    """Value (``order`` 0), first or second derivative at ``tq`` of the spline of :func:`bowed_seconds`."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    tq = np.atleast_1d(np.asarray(tq, float))
    k = np.clip(np.searchsorted(t, tq, side="right") - 1, 0, len(t) - 2)
    h = (t[k + 1] - t[k])[:, None]
    a = ((t[k + 1] - tq)[:, None]) / h
    b = ((tq - t[k])[:, None]) / h
    m0, m1 = m[k, 0], m[k, 1]
    if order == 0:
        return a * y[k] + b * y[k + 1] + ((a**3 - a) * m0 + (b**3 - b) * m1) * h * h / 6.0
    if order == 1:
        return (y[k + 1] - y[k]) / h + (-(3 * a * a - 1) * m0 + (3 * b * b - 1) * m1) * h / 6.0
    return a * m0 + b * m1


def _spline_eval(t: np.ndarray, y: np.ndarray, m: np.ndarray, tq: float, order: int) -> np.ndarray:
    """Natural cubic spline (value, first or second derivative) at one ``tq``."""
    n = len(t)
    k = int(np.clip(np.searchsorted(t, tq, side="right") - 1, 0, n - 2))
    h = t[k + 1] - t[k]
    a = (t[k + 1] - tq) / h
    b = (tq - t[k]) / h
    if order == 0:
        return a * y[k] + b * y[k + 1] + ((a**3 - a) * m[k] + (b**3 - b) * m[k + 1]) * h * h / 6.0
    if order == 1:
        return (y[k + 1] - y[k]) / h + (-(3 * a * a - 1) * m[k] + (3 * b * b - 1) * m[k + 1]) * h / 6.0
    return a * m[k] + b * m[k + 1]


def _spline_operator(t: np.ndarray) -> np.ndarray:
    """``(n, n)`` matrix taking knot values to knot second derivatives of :func:`_spline_second`.

    The not-a-knot spline is linear in its values, so applying it to the
    identity gives the operator once per knot vector.
    """
    t = np.asarray(t, float)
    return _spline_second(t, np.eye(t.size))


def _spline_eval_many(t: np.ndarray, y: np.ndarray, m: np.ndarray, tq: np.ndarray, order: int) -> np.ndarray:
    """:func:`_spline_eval` at many points, each with its own column.

    ``y`` and ``m`` are ``(n_knots, n_points, 3)``: column ``j`` is the spline
    used for ``tq[j]``. Returns ``(n_points, 3)``.
    """
    n = len(t)
    tq = np.asarray(tq, float)
    j = np.arange(tq.size)
    k = np.clip(np.searchsorted(t, tq, side="right") - 1, 0, n - 2)
    h = (t[k + 1] - t[k])[:, None]
    a = ((t[k + 1] - tq) / h[:, 0])[:, None]
    b = ((tq - t[k]) / h[:, 0])[:, None]
    y0, y1, m0, m1 = y[k, j], y[k + 1, j], m[k, j], m[k + 1, j]
    if order == 0:
        return a * y0 + b * y1 + ((a**3 - a) * m0 + (b**3 - b) * m1) * h * h / 6.0
    if order == 1:
        return (y1 - y0) / h + (-(3 * a * a - 1) * m0 + (3 * b * b - 1) * m1) * h / 6.0
    return a * m0 + b * m1


def _bay_of(zq: np.ndarray, zk: np.ndarray, bay: Any) -> np.ndarray:
    """The bay of knots ``zk`` each ``zq`` is read from: ``bay``, or the one outboard of a knot."""
    if bay is not None:
        return np.broadcast_to(np.clip(np.asarray(bay, int), 0, zk.size - 2), np.shape(zq))
    return np.clip(np.searchsorted(zk, zq, side="right") - 1, 0, zk.size - 2)


def _hermite_rows(zq: np.ndarray, zk: np.ndarray, vk: np.ndarray, dk: np.ndarray, order: int,
                  bay: Any = None) -> np.ndarray:
    """Cubic Hermite through knots ``zk`` for many rows at once.

    ``vk`` and ``dk`` are ``(n_knots, n_rows)`` values and slopes; ``zq`` lies
    inside the knots. Returns ``(n_rows, len(zq))``. Same formulas as the span
    laws' PCHIP evaluation.
    """
    k = _bay_of(zq, zk, bay)
    h = (zk[k + 1] - zk[k])[:, None]
    s = ((zq - zk[k]) / h[:, 0])[:, None]
    y0, y1 = vk[k], vk[k + 1]
    m0, m1 = dk[k] * h, dk[k + 1] * h
    if order == 0:
        s2, s3 = s * s, s * s * s
        out = (2 * s3 - 3 * s2 + 1) * y0 + (s3 - 2 * s2 + s) * m0 + (-2 * s3 + 3 * s2) * y1 + (s3 - s2) * m1
    elif order == 1:
        s2 = s * s
        out = ((6 * s2 - 6 * s) * y0 + (3 * s2 - 4 * s + 1) * m0 + (-6 * s2 + 6 * s) * y1 + (3 * s2 - 2 * s) * m1) / h
    else:
        out = ((12 * s - 6) * y0 + (6 * s - 4) * m0 + (-12 * s + 6) * y1 + (6 * s - 2) * m1) / (h * h)
    return out.T


def _linear_rows(zq: np.ndarray, zk: np.ndarray, vk: np.ndarray, order: int, bay: Any = None) -> np.ndarray:
    """Piecewise-linear rows in z (ruled bays), ``(n_rows, len(zq))``; zero second derivative."""
    k = _bay_of(zq, zk, bay)
    h = (zk[k + 1] - zk[k])[:, None]
    if order == 2:
        return np.zeros((vk.shape[1], zq.size))
    slope = (vk[k + 1] - vk[k]) / h
    if order == 1:
        return slope.T
    return (vk[k] + slope * (zq - zk[k])[:, None]).T


class _LinearRow:
    """Linear interpolation in z with its piecewise derivatives (ruled bays)."""

    def __init__(self, z: np.ndarray, values: np.ndarray) -> None:
        self.z, self.values = np.asarray(z, float), np.asarray(values, float)

    def at(self, z: float) -> float:
        return float(np.interp(z, self.z, self.values))

    def derivative(self, z, order: int = 1) -> np.ndarray:
        zz = np.asarray(z, float)
        if order == 2:
            return np.zeros(zz.shape)
        k = np.clip(np.searchsorted(self.z, zz, side="right") - 1, 0, self.z.size - 2)
        return (self.values[k + 1] - self.values[k]) / (self.z[k + 1] - self.z[k])


def _dedupe(pts: np.ndarray) -> np.ndarray:
    keep = np.concatenate([[True], np.linalg.norm(np.diff(pts, axis=0), axis=1) > 1e-12])
    return pts[keep]


@dataclass(frozen=True)
class SurfacePoint:
    """Analytic surface data at one (t, z).

    ``kind`` is ``FLAT`` (both curvatures within ``tol``), ``SINGLY`` (one),
    ``UMBILIC`` (equal and non-zero) or ``DOUBLY``. Curvatures within the
    tolerance are reported as exactly zero.
    """

    t: float
    z: float
    x: np.ndarray
    x_t: np.ndarray
    x_z: np.ndarray
    normal: np.ndarray
    k1: float
    k2: float
    d1: np.ndarray
    d2: np.ndarray
    theta: float
    kind: str


@dataclass(frozen=True)
class PatchDistance:
    """Signed distance from a partition patch with its analytic gradient and Hessian.

    ``phi`` is positive on the normal's side; ``gradient`` is the unit normal
    at the foot ``(t, z)``; ``hessian`` is ``(3, 3)``, zero along the normal,
    ``-k_i / (1 - k_i phi)`` along each principal direction. Vectors and the
    Hessian are in the kernel's Cartesian order (``FIELD_FRAMES``, plan CR14).
    """

    FIELD_FRAMES: ClassVar[dict] = {"gradient": ("xyz", "vector", "1"), "hessian": ("xyz", "tensor", "1/m")}

    phi: float
    gradient: np.ndarray
    hessian: np.ndarray
    t: float
    z: float


@dataclass(frozen=True)
class SurfaceTensors:
    """The first and second fundamental forms and what follows from them, at many points.

    All arrays share the leading point axis ``n``. The 2x2 tensors are in the
    patch's own coordinates (t, z), so ``first`` is the metric of the (t, z)
    parametrisation and ``second`` is measured along the patch normal
    ``x_t x x_z`` (decision 0017). A curvature is positive when the surface
    bends towards ``normal``.

    ``FIELD_FRAMES`` says each array's frame and kind (plan CR14): points,
    tangents, the normal and the principal directions are in ``xyz``; ``first``,
    ``second`` and ``shape`` are in the patch parameters ``(t, z)``, not a frame.

    Attributes
    ----------
    t, z:
        Patch coordinates of each point, ``(n,)``.
    x, x_t, x_z:
        Point and tangents, ``(n, 3)``, metres and metres per unit t or z.
    normal:
        Unit normal ``x_t x x_z`` normalised, ``(n, 3)``.
    first:
        First fundamental form ``[[x_t.x_t, x_t.x_z], [x_t.x_z, x_z.x_z]]``, ``(n, 2, 2)``.
    second:
        Second fundamental form ``[[x_tt.n, x_tz.n], [x_tz.n, x_zz.n]]``, ``(n, 2, 2)``.
    shape:
        Shape operator (Weingarten map) ``first^-1 second``, ``(n, 2, 2)``, 1/m.
    k1, k2:
        Principal curvatures, ``k1 <= k2``, 1/m (not rounded to zero).
    d1, d2:
        Unit principal directions in the kernel's Cartesian order ``xyz``, ``(n, 3)``.
    mean, gaussian:
        Mean curvature ``H = (k1 + k2) / 2`` (1/m) and Gaussian curvature ``K = k1 k2`` (1/m^2).
    area_element:
        ``sqrt(det first)``: area per unit t per unit z, m^2.
    """

    FIELD_FRAMES: ClassVar[dict] = {
        "t": (None, "scalar", "1"), "z": (None, "scalar", "m"), "x": ("xyz", "point", "m"),
        "x_t": ("xyz", "vector", "m"), "x_z": ("xyz", "vector", "1"), "normal": ("xyz", "vector", "1"),
        "first": (None, "parametric", "mixed"), "second": (None, "parametric", "mixed"), "shape": (None, "parametric", "mixed"),
        "k1": (None, "scalar", "1/m"), "k2": (None, "scalar", "1/m"), "d1": ("xyz", "vector", "1"), "d2": ("xyz", "vector", "1"),
        "mean": (None, "scalar", "1/m"), "gaussian": (None, "scalar", "1/m^2"), "area_element": (None, "scalar", "m"),
    }

    t: np.ndarray
    z: np.ndarray
    x: np.ndarray
    x_t: np.ndarray
    x_z: np.ndarray
    normal: np.ndarray
    first: np.ndarray
    second: np.ndarray
    shape: np.ndarray
    k1: np.ndarray
    k2: np.ndarray
    d1: np.ndarray
    d2: np.ndarray
    mean: np.ndarray
    gaussian: np.ndarray
    area_element: np.ndarray

    def __len__(self) -> int:
        return int(self.t.size)

    def normal_curvature(self, direction) -> np.ndarray:
        """Normal curvature along tangent ``direction`` (``(3,)`` or ``(n, 3)``), 1/m.

        The direction is projected onto each tangent plane and normalised;
        Euler's formula ``k1 cos^2 a + k2 sin^2 a`` in terms of the angle ``a``
        from ``d1``.
        """
        v = np.broadcast_to(np.asarray(direction, float), self.x.shape)
        v = v - np.einsum("ij,ij->i", v, self.normal)[:, None] * self.normal
        v = v / np.linalg.norm(v, axis=1, keepdims=True)
        c = np.einsum("ij,ij->i", v, self.d1)
        s = np.einsum("ij,ij->i", v, self.d2)
        return self.k1 * c * c + self.k2 * s * s

    def area_ratio(self, zeta) -> np.ndarray:
        """Area of the parallel surface at ``zeta`` per unit area here: ``det(1 - zeta S) = 1 - 2 H zeta + K zeta^2``.

        ``zeta`` (metres, scalar or ``(n,)``) is measured along ``normal``.
        """
        return offset_measure(zeta, 2.0 * self.mean, self.gaussian)

    def offset(self, zeta) -> "SurfaceTensors":
        """The tensors of the parallel surface ``x + zeta normal`` at the same (t, z).

        Through the shifter ``mu = 1 - zeta S`` (Weingarten): the tangents become
        ``x_b mu^b_a``, the first form ``mu^T I mu`` and the second ``II mu``; the
        normal is unchanged while ``det mu > 0``, that is while ``zeta`` stays
        inside every radius of curvature. Use it for the outer mould line
        (``zeta = +-t/2``) or a cap stack's mid-plane (its eccentricity). Nodes
        never move (decision 0004): this only reports geometry.

        The check is local. Whether the offset meets another part of the blade
        (the other skin near a thin trailing edge) is global: see
        :func:`~implicit_geometry_kernel.blade.medial_radii` (R11.22).

        Raises
        ------
        ValueError
            If ``det mu <= 0`` at some point (the offset passes a centre of curvature).
        """
        z = np.broadcast_to(np.asarray(zeta, float), self.t.shape)
        mu = np.eye(2)[None] - z[:, None, None] * self.shape
        if np.any(np.linalg.det(mu) <= 0.0):
            raise ValueError("the offset passes a centre of curvature (det(1 - zeta S) <= 0)")
        xt = mu[:, 0, 0, None] * self.x_t + mu[:, 1, 0, None] * self.x_z
        xz = mu[:, 0, 1, None] * self.x_t + mu[:, 1, 1, None] * self.x_z
        first = np.einsum("nji,njk,nkl->nil", mu, self.first, mu)
        second = np.einsum("nij,njk->nik", self.second, mu)
        second = 0.5 * (second + np.swapaxes(second, 1, 2))
        return _tensors_from_forms(self.t, self.z, self.x + z[:, None] * self.normal, xt, xz, self.normal,
                                   first, second)


def _tensors_from_forms(t, z, x, xt, xz, n, first, second) -> SurfaceTensors:
    """:class:`SurfaceTensors` from the tangents, normal and both fundamental forms."""
    shape = np.linalg.solve(first, second)
    vals, vecs = np.linalg.eig(shape)
    vals, vecs = np.real(vals), np.real(vecs)
    order = np.argsort(vals, axis=1)
    k = np.take_along_axis(vals, order, axis=1)
    uv = np.take_along_axis(vecs, order[:, None, :], axis=2)
    dirs = []
    for i in range(2):
        v = uv[:, 0, i, None] * xt + uv[:, 1, i, None] * xz
        dirs.append(v / np.linalg.norm(v, axis=1, keepdims=True))
    det = first[:, 0, 0] * first[:, 1, 1] - first[:, 0, 1] ** 2
    return SurfaceTensors(
        t=t, z=z, x=x, x_t=xt, x_z=xz, normal=n, first=first, second=second, shape=shape,
        k1=k[:, 0], k2=k[:, 1], d1=dirs[0], d2=dirs[1],
        mean=0.5 * (k[:, 0] + k[:, 1]), gaussian=k[:, 0] * k[:, 1],
        area_element=np.sqrt(np.maximum(det, 0.0)),
    )


def surface_tensors(d: dict, t, z) -> SurfaceTensors:
    """:class:`SurfaceTensors` from patch derivatives (the keys of :meth:`PartitionPatch.derivatives_many`)."""
    xt, xz = np.atleast_2d(d["x_t"]), np.atleast_2d(d["x_z"])
    n = np.cross(xt, xz)
    n = n / np.linalg.norm(n, axis=1, keepdims=True)

    def dot(a, b):
        return np.einsum("ij,ij->i", a, b)

    e, f, g = dot(xt, xt), dot(xt, xz), dot(xz, xz)
    l, m, nn = dot(np.atleast_2d(d["x_tt"]), n), dot(np.atleast_2d(d["x_tz"]), n), dot(np.atleast_2d(d["x_zz"]), n)
    first = np.stack([np.stack([e, f], -1), np.stack([f, g], -1)], -2)
    second = np.stack([np.stack([l, m], -1), np.stack([m, nn], -1)], -2)
    tt, zz = np.broadcast_arrays(np.asarray(t, float), np.asarray(z, float))
    return _tensors_from_forms(tt.ravel().copy(), zz.ravel().copy(), np.atleast_2d(d["x"]), xt, xz, n, first, second)


class PartitionPatch:
    """One partition (skin run or web) as a smooth surface over (t, z).

    Parameters
    ----------
    geo:
        A blade (``BladeGeometry``).
    name:
        The run name on ``section_at(z).shell_graph()``: a loop partition, a web, or a
        branch (a stringer or the trailing-edge bond).
    zs:
        Increasing span stations where the run exists. PCHIP along z needs dense
        stations: each ``t`` row is checked and too-sparse stations raise
        ``UnderSampledSpanLaw`` unless ``sampling="flag"``.
    n_t:
        Samples across the partition (default 33).
    rtol:
        Station-density tolerance as a fraction of the patch's in-plane extent
        (the larger of its x and y ranges).
    curvature_tol:
        Curvatures below this magnitude (1/m) are exactly zero and set the kind.
    z_interp:
        ``"pchip"`` or ``"linear"`` along the span; default: the blade's own
        ``span_interp``. A linear patch is ruled between stations (zero
        spanwise curvature inside a bay) and is not density-checked.
    sampling : str, optional
        ``"raise"`` (default) raises ``UnderSampledSpanLaw`` on stations too sparse for
        PCHIP; ``"flag"`` records the reports on :attr:`sampling` instead.
    """

    def __init__(
        self,
        geo,
        name: str,
        zs: Sequence[float],
        *,
        n_t: int = 33,
        rtol: float = 5e-3,
        sampling: str = "raise",
        curvature_tol: float = 1e-6,
        z_interp: str | None = None,
    ) -> None:
        z = np.asarray([float(v) for v in zs])
        if z.ndim != 1 or z.size < 2 or np.any(np.diff(z) <= 0.0):
            raise ValueError("zs must be two or more increasing span stations")
        self.name = str(name)
        self.z = z
        self.t = np.linspace(0.0, 1.0, int(n_t))
        self.curvature_tol = float(curvature_tol)
        self.z_interp = str(z_interp or getattr(geo, "span_interp", "linear"))
        if self.z_interp not in ("linear", "pchip"):
            raise ValueError("z_interp must be 'linear' or 'pchip'")
        grid = np.empty((self.t.size, z.size, 3))
        for j, zj in enumerate(z):
            graph = geo.section_at(float(zj)).shell_graph()
            runs = {r.name: r for r in (*graph.loop, *graph.webs, *getattr(graph, "branches", ()))}
            if self.name not in runs:
                raise ValueError(f"run {self.name!r} is not on the shell graph at z = {zj:g}")
            pts = _dedupe(np.asarray(runs[self.name].points, float)[:, :2])
            tt = run_t(pts)
            # no edge may bow off the cut by more than the cut's own tolerance (BG-308)
            bow = _TOL.fidelity * _chord(geo, float(zj), pts)
            grid[:, j, :2] = bowed_eval(tt, pts, bowed_seconds(tt, pts, bow), self.t)
            grid[:, j, 2] = float(zj)
        self.grid = grid
        self.sampling: list[SamplingReport] = []
        self._rows: list[tuple] = []
        extent = float(max(np.ptp(grid[..., 0]), np.ptp(grid[..., 1]), 1e-12))
        for i in range(self.t.size):
            laws: list[Any] = []
            for c in (0, 1):
                values = grid[i, :, c]
                if self.z_interp == "linear":
                    laws.append(_LinearRow(z, values))
                    continue
                law = PchipLaw(
                    z.tolist(), values.tolist(), name=f"{self.name} t={self.t[i]:.3f} {'xy'[c]}",
                    rtol=0.0, atol=rtol * extent, sampling=sampling,
                )
                self.sampling.append(law.sampling)
                laws.append(law)
            self._rows.append((laws[0], laws[1]))
        # Knot values and slopes of every row, for evaluation at many points at once.
        self._vk = grid[:, :, :2].transpose(1, 0, 2).reshape(z.size, -1)  # (n_z, n_t * 2)
        self._dk: np.ndarray | None = None
        if self.z_interp == "pchip":
            self._dk = np.column_stack([pchip_slopes(z, self._vk[:, r]) for r in range(self._vk.shape[1])])
        self._t_op = _spline_operator(self.t)

    @property
    def sampling_ok(self) -> bool:
        """True when every t row passed the station-density check."""
        return all(r.ok for r in self.sampling)

    def _columns(self, zq: np.ndarray, order: int, bay: Any = None) -> np.ndarray:
        """``(n_t, len(zq), 3)`` z-derivative ``order`` of the t rows at each ``zq`` (inside the stations)."""
        if self._dk is not None:
            rows = _hermite_rows(zq, self.z, self._vk, self._dk, order, bay)
        else:
            rows = _linear_rows(zq, self.z, self._vk, order, bay)
        out = np.empty((self.t.size, zq.size, 3))
        out[..., :2] = rows.reshape(self.t.size, 2, zq.size).transpose(0, 2, 1)
        out[..., 2] = zq if order == 0 else (1.0 if order == 1 else 0.0)
        return out

    def derivatives_many(self, t, z, *, bay: Any = None) -> dict[str, np.ndarray]:
        """:meth:`derivatives` at many points at once: each value is ``(n, 3)``.

        ``t`` and ``z`` broadcast to one shape and are flattened; they are
        clipped to the patch as in :meth:`derivatives`.

        Parameters
        ----------
        t, z : array_like
            Parameters as in :meth:`derivatives`, broadcast together and flattened.
        bay : int or array_like of int, optional
            Read the span laws of the bay between stations ``bay`` and ``bay + 1``, one
            for all points or one per point. The
            span derivatives of a ruled patch have two values at a station, one on each
            side; the default takes the outboard one.

        Returns
        -------
        dict
            The keys of :meth:`derivatives`, each ``(n, 3)``.
        """
        tt, zz = np.broadcast_arrays(np.asarray(t, float), np.asarray(z, float))
        tq = np.clip(tt.ravel(), 0.0, 1.0)
        zq = np.clip(zz.ravel(), self.z[0], self.z[-1])
        c0, c1, c2 = (self._columns(zq, k, bay) for k in (0, 1, 2))
        op = self._t_op
        m0, m1, m2 = (np.einsum("ik,kjc->ijc", op, c) for c in (c0, c1, c2))
        return {
            "x": _spline_eval_many(self.t, c0, m0, tq, 0),
            "x_t": _spline_eval_many(self.t, c0, m0, tq, 1),
            "x_tt": _spline_eval_many(self.t, c0, m0, tq, 2),
            "x_z": _spline_eval_many(self.t, c1, m1, tq, 0),
            "x_tz": _spline_eval_many(self.t, c1, m1, tq, 1),
            "x_zz": _spline_eval_many(self.t, c2, m2, tq, 0),
        }

    def derivatives(self, t: float, z: float) -> dict[str, np.ndarray]:
        """``x``, ``x_t``, ``x_z``, ``x_tt``, ``x_tz``, ``x_zz`` at (t, z), analytic.

        Parameters
        ----------
        t, z : float
            Chord-length parameter in ``[0, 1]`` across the partition and span position
            in metres; clipped to the patch.

        Returns
        -------
        dict
            Each value ``(3,)`` in xyz.
        """
        return {k: v[0] for k, v in self.derivatives_many(float(t), float(z)).items()}

    def points(self, ts: Sequence[float], z: float) -> np.ndarray:
        """``(len(ts), 3)`` points ``x(t, z)`` at one span position.

        Parameters
        ----------
        ts : collections.abc.Sequence of float
            Parameters across the partition, in ``[0, 1]``.
        z : float
            Span position in metres.

        Returns
        -------
        ndarray, 3)
            Points in xyz.
        """
        tq = np.asarray(ts, float).ravel()
        if tq.size == 0:
            return np.zeros((0, 3))
        return self.derivatives_many(tq, np.full(tq.size, float(z)))["x"]

    def __call__(self, t: float, z: float) -> np.ndarray:
        """Point ``x(t, z)`` in the blade frame, metres."""
        return self.derivatives(t, z)["x"]

    def tensors(self, t, z) -> SurfaceTensors:
        """:class:`SurfaceTensors` at many (t, z): fundamental forms, shape operator, H, K, area element.

        ``t`` and ``z`` broadcast and are flattened, and are clipped to the
        patch as in :meth:`derivatives`. Curvatures are not rounded to zero:
        :meth:`surface_many` applies ``curvature_tol`` and the kind tags.

        Parameters
        ----------
        t, z : array_like
            Parameters as in :meth:`derivatives`, broadcast together and flattened.

        Returns
        -------
        SurfaceTensors
            One entry per flattened point.
        """
        return surface_tensors(self.derivatives_many(t, z), t, z)

    def _rule(self, knots: np.ndarray, order: int) -> tuple[np.ndarray, np.ndarray]:
        """Gauss-Legendre points and weights on every interval between ``knots``."""
        g, w = np.polynomial.legendre.leggauss(order)
        a, b = knots[:-1, None], knots[1:, None]
        return (0.5 * (a + b) + 0.5 * (b - a) * g).ravel(), (0.5 * (b - a) * w).ravel()

    def _span(self, z0: float | None, z1: float | None) -> np.ndarray:
        za = self.z[0] if z0 is None else float(z0)
        zb = self.z[-1] if z1 is None else float(z1)
        if not (self.z[0] <= za < zb <= self.z[-1]):
            raise ValueError("need z0 < z1 inside the patch's stations")
        inner = self.z[(self.z > za) & (self.z < zb)]
        return np.concatenate([[za], inner, [zb]])

    def area(self, z0: float | None = None, z1: float | None = None, *, order: int = 4) -> float:
        """Surface area of the patch between ``z0`` and ``z1`` (default: all of it), m^2.

        Gauss-Legendre with ``order`` points on every spline interval in t and
        every station bay in z, where the patch is a smooth polynomial piece.

        Parameters
        ----------
        z0, z1 : float, optional
            Span range in metres (default the whole patch).
        order : int, optional
            Gauss–Legendre points per interval (default 4).

        Returns
        -------
        float
            Area in m^2.
        """
        tq, tw = self._rule(self.t, order)
        zq, zw = self._rule(self._span(z0, z1), order)
        T, Z = np.meshgrid(tq, zq, indexing="ij")
        st = self.tensors(T.ravel(), Z.ravel())
        return float((st.area_element.reshape(T.shape) * np.outer(tw, zw)).sum())

    def gauss_bonnet(self, z0: float | None = None, z1: float | None = None, *, order: int = 6) -> float:
        """Gauss-Bonnet residual of the patch between ``z0`` and ``z1``, radians.

        The patch over ``[0, 1] x [z0, z1]`` is a disc, so

        ``integral(K dA) + boundary integral(k_g ds) + sum(corner turns) = 2 pi``.

        Each term uses only first and second derivatives, so the residual
        checks that the analytic tangents, normals and second derivatives
        agree with each other (Gauss's theorema egregium in integral form). A
        smooth patch gives a residual at the level of the quadrature error;
        a fold, a flipped normal or an inconsistent derivative does not.

        Parameters
        ----------
        z0, z1 : float, optional
            Span range in metres (default the whole patch).
        order : int, optional
            Gauss–Legendre points per interval (default 6).

        Returns
        -------
        float
            Residual in radians; zero up to quadrature error for a consistent smooth
            patch.
        """
        tq, tw = self._rule(self.t, order)
        zk = self._span(z0, z1)
        zq, zw = self._rule(zk, order)
        za, zb = float(zk[0]), float(zk[-1])
        T, Z = np.meshgrid(tq, zq, indexing="ij")
        st = self.tensors(T.ravel(), Z.ravel())
        total = float(((st.gaussian * st.area_element).reshape(T.shape) * np.outer(tw, zw)).sum())

        def edge(t, z, dkey, ddkey, sign, w):
            d = self.derivatives_many(t, z)
            n = np.cross(d["x_t"], d["x_z"])
            n = n / np.linalg.norm(n, axis=1, keepdims=True)
            g1, g2 = sign * d[dkey], d[ddkey]
            kg = np.einsum("ij,ij->i", g2, np.cross(n, g1)) / np.einsum("ij,ij->i", g1, g1)
            return float((kg * w).sum())

        total += edge(tq, np.full(tq.size, za), "x_t", "x_tt", 1.0, tw)
        total += edge(np.ones(zq.size), zq, "x_z", "x_zz", 1.0, zw)
        total += edge(tq, np.full(tq.size, zb), "x_t", "x_tt", -1.0, tw)
        total += edge(np.zeros(zq.size), zq, "x_z", "x_zz", -1.0, zw)
        corners = self.derivatives_many([0.0, 1.0, 1.0, 0.0], [za, za, zb, zb])
        xt, xz = corners["x_t"], corners["x_z"]
        n = np.cross(xt, xz)
        n = n / np.linalg.norm(n, axis=1, keepdims=True)
        tangents_in = [-xz[0], xt[1], xz[2], -xt[3]]
        tangents_out = [xt[0], xz[1], -xt[2], -xz[3]]
        for k in range(4):
            a, b = tangents_in[k], tangents_out[k]
            total += float(np.arctan2(np.cross(a, b) @ n[k], a @ b))
        return total - 2.0 * np.pi

    def surface_many(self, t, z) -> dict[str, np.ndarray]:
        """Normal, principal curvatures and directions, theta and kind at many points.

        Vectorised :meth:`at`: ``t`` and ``z`` broadcast and are flattened.
        Returns ``x``, ``x_t``, ``x_z``, ``normal``, ``d1``, ``d2`` (each
        ``(n, 3)``), ``k1``, ``k2``, ``theta`` (``(n,)``) and ``kind``
        (``(n,)`` object array of ``blade.CURVATURE_KINDS``).

        Parameters
        ----------
        t, z : array_like
            Parameters as in :meth:`derivatives`, broadcast together and flattened.

        Returns
        -------
        dict
            The keys listed above.
        """
        st = self.tensors(t, z)
        tol = self.curvature_tol
        k = np.column_stack([st.k1, st.k2])
        k = np.where(np.abs(k) < tol, 0.0, k)
        z0, z1 = k[:, 0] == 0.0, k[:, 1] == 0.0
        kind = np.full(k.shape[0], "DOUBLY", dtype=object)
        kind[np.abs(k[:, 0] - k[:, 1]) < tol] = "UMBILIC"
        kind[z0 | z1] = "SINGLY"
        kind[z0 & z1] = "FLAT"
        tu = st.x_t / np.linalg.norm(st.x_t, axis=1, keepdims=True)
        theta = np.arctan2(np.einsum("ij,ij->i", np.cross(tu, st.d1), st.normal), np.einsum("ij,ij->i", tu, st.d1))
        theta = np.where((kind == "FLAT") | (kind == "UMBILIC"), 0.0, theta)
        return {"x": st.x, "x_t": st.x_t, "x_z": st.x_z, "normal": st.normal, "k1": k[:, 0], "k2": k[:, 1],
                "d1": st.d1, "d2": st.d2, "theta": theta, "kind": kind}

    def at(self, t: float, z: float) -> SurfacePoint:
        """Normal, principal curvatures and directions, and kind at (t, z).

        Parameters
        ----------
        t, z : float
            Chord-length parameter in ``[0, 1]`` across the partition and span position
            in metres; clipped to the patch.

        Returns
        -------
        SurfacePoint
            Surface data at ``(t, z)``.
        """
        s = self.surface_many(float(t), float(z))
        return SurfacePoint(float(t), float(z), s["x"][0], s["x_t"][0], s["x_z"][0], s["normal"][0],
                            float(s["k1"][0]), float(s["k2"][0]), s["d1"][0], s["d2"][0],
                            float(s["theta"][0]), str(s["kind"][0]))

    def closest(self, point: Sequence[float], *, t0: float = 0.5, z0: float | None = None,
                tol: float = 1e-12, max_iter: int = 50) -> tuple[float, float, float]:
        """Newton projection of ``point`` onto the patch: ``(t, z, signed distance)``.

        The distance is positive on the normal's side. The gradient of the
        distance at ``point`` is the unit normal at the foot.

        Parameters
        ----------
        point : collections.abc.Sequence of float
            Point in xyz.
        t0 : float, optional
            Starting ``t`` (default 0.5).
        z0 : float, optional
            Starting ``z`` (default the point's own z, clipped to the patch).
        tol : float, optional
            Step size at which Newton stops (default 1e-12).
        max_iter : int, optional
            Iteration limit (default 50).

        Returns
        -------
        tuple of float
            ``(t, z, signed distance)``.
        """
        p = np.asarray(point, float)
        t = float(t0)
        z = float(np.clip(p[2] if z0 is None else z0, self.z[0], self.z[-1]))
        for _ in range(max_iter):
            d = self.derivatives(t, z)
            r = d["x"] - p
            g = np.array([r @ d["x_t"], r @ d["x_z"]])
            h = np.array([
                [d["x_t"] @ d["x_t"] + r @ d["x_tt"], d["x_t"] @ d["x_z"] + r @ d["x_tz"]],
                [d["x_t"] @ d["x_z"] + r @ d["x_tz"], d["x_z"] @ d["x_z"] + r @ d["x_zz"]],
            ])
            step = np.linalg.solve(h, -g)
            t_new = float(np.clip(t + step[0], 0.0, 1.0))
            z_new = float(np.clip(z + step[1], self.z[0], self.z[-1]))
            done = abs(t_new - t) < tol and abs(z_new - z) < tol * max(1.0, abs(z))
            t, z = t_new, z_new
            if done:
                break
        sp = self.at(t, z)
        return t, z, float((p - sp.x) @ sp.normal)

    def distance(self, point: Sequence[float], *, t0: float = 0.5, z0: float | None = None) -> PatchDistance:
        """Signed distance from ``point`` with its gradient and Hessian, all analytic (decision 0017).

        The foot is found by :meth:`closest`; the Hessian follows from the
        principal curvatures and directions there. Valid where the foot is
        inside the patch (not clamped to an edge) and the point is nearer
        than the centres of curvature.

        Parameters
        ----------
        point : collections.abc.Sequence of float
            Point in xyz.
        t0, z0 : float, optional
            Starting foot for :meth:`closest`.

        Returns
        -------
        PatchDistance
            Distance, gradient and Hessian at ``point``.
        """
        t, z, phi = self.closest(point, t0=t0, z0=z0)
        sp = self.at(t, z)
        # Exact curvatures (not the zero-snapped ones) keep the Hessian smooth.
        d = self.derivatives(t, z)
        xt, xz = d["x_t"], d["x_z"]
        first = np.array([[xt @ xt, xt @ xz], [xt @ xz, xz @ xz]])
        second = np.array([[d["x_tt"] @ sp.normal, d["x_tz"] @ sp.normal], [d["x_tz"] @ sp.normal, d["x_zz"] @ sp.normal]])
        vals, vecs = np.linalg.eig(np.linalg.solve(first, second))
        vals, vecs = np.real(vals), np.real(vecs)
        dirs = [vecs[0, i] * xt + vecs[1, i] * xz for i in range(2)]
        # Principal directions are orthogonal in 3D; orthonormalise against round-off.
        e1 = dirs[0] / np.linalg.norm(dirs[0])
        e2 = np.cross(sp.normal, e1)
        hess = distance_hessian(sp.normal, [float(vals[0]), float(vals[1])], [e1, e2], phi)
        return PatchDistance(phi, sp.normal.copy(), hess, t, z)


__all__ = ["CURVATURE_KINDS", "PartitionPatch", "PatchDistance", "SurfacePoint", "SurfaceTensors", "surface_tensors"]
