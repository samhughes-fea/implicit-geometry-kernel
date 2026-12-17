"""Exact area moments of regions bounded by smooth closed curves (Green's theorem).

A polygon through points of a smooth boundary has area and second moments
with an error of second order in the point spacing. A C2 cubic spline through
the same points converges at fourth order, and its moments are exact: each
segment is a cubic, so every Green's-theorem integrand is a polynomial of
degree at most 11 in the segment parameter, which six-point Gauss-Legendre
integrates exactly.

With the boundary run anticlockwise (holes clockwise):

``A = 1/2 oint (x dy - y dx)``, ``int x dA = oint x^2/2 dy``,
``int y dA = -oint y^2/2 dx``, ``int x^2 dA = oint x^3/3 dy``,
``int y^2 dA = -oint y^3/3 dx``, ``int x y dA = oint x^2 y/2 dy``.

:class:`SecondMomentTensor` packages the centroidal second moments as a
symmetric tensor with its principal values and axes. NumPy only.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, ClassVar, Mapping, Protocol, Sequence

import numpy as np

_G6, _W6 = np.polynomial.legendre.leggauss(6)
_U = 0.5 * (_G6 + 1.0)  # on [0, 1]
_WU = 0.5 * _W6


class ClosedCurve(Protocol):
    """A closed planar curve made of polynomial pieces of degree at most 3."""

    def segments(self) -> int:
        """Number of polynomial segments."""

    def evaluate(self, segment: np.ndarray, u: np.ndarray, order: int = 0) -> np.ndarray:
        """Point (``order`` 0) or derivative in ``u`` (1) on ``segment`` at local ``u`` in ``[0, 1]``."""


class ClosedSpline:
    """A closed loop as C2 cubic spline pieces, split at corners, for exact Green's moments.

    Built on :class:`~implicit_geometry_kernel.sdf.shapes.smooth_curve.SmoothCurve`
    (the section-curve spline): a periodic C2 cubic through the loop's points
    parametrised by chord length, or, where the loop turns by more than
    ``corner_deg`` at a point (a sharp trailing edge, a cut corner), one
    not-a-knot cubic run between each pair of corners, so the corner stays a
    corner. ``points`` need not repeat the first point. Segment ``k`` is the
    ``k``-th knot interval, run in the order of the points, with local
    parameter ``u`` in ``[0, 1]``. Collinear interior points are not knots.
    """

    def __init__(self, points: Sequence[Sequence[float]], *, corner_deg: float = 30.0) -> None:
        from implicit_geometry_kernel.sdf.shapes.smooth_curve import SmoothCurve

        p = np.asarray(points, float)
        if p.ndim != 2 or len(p) < 3:
            raise ValueError("a closed spline needs at least three distinct points")
        try:
            curve = SmoothCurve(p[:, :2], closed=True, corner_deg=corner_deg)
        except ValueError as exc:
            raise ValueError("a closed spline needs at least three distinct points") from exc
        seg = curve.segments()
        self.curve = curve
        self.h = seg["s1"] - seg["s0"]
        self._y0, self._y1, self._m0, self._m1 = seg["y0"], seg["y1"], seg["m0"], seg["m1"]
        #: The knots, in order (each segment's start point).
        self.points = self._y0

    def segments(self) -> int:
        return len(self.h)

    def evaluate(self, segment: np.ndarray, u: np.ndarray, order: int = 0) -> np.ndarray:
        """Point (``order`` 0) or derivative in ``u`` (1) on ``segment`` at ``u``; broadcasts, last axis 2."""
        k = np.asarray(segment, int)
        u = np.asarray(u, float)
        h = self.h[k][..., None]
        y0, y1, m0, m1 = self._y0[k], self._y1[k], self._m0[k], self._m1[k]
        a, b = (1.0 - u)[..., None], u[..., None]
        if order == 0:
            return a * y0 + b * y1 + ((a**3 - a) * m0 + (b**3 - b) * m1) * h * h / 6.0
        # d/du = h d/ds
        return (y1 - y0) + (-(3 * a * a - 1) * m0 + (3 * b * b - 1) * m1) * h * h / 6.0


class PolygonCurve:
    """A closed polygon as a curve of straight segments (for comparison and cut lines)."""

    def __init__(self, points: Sequence[Sequence[float]]) -> None:
        p = np.asarray(points, float)[:, :2]
        if len(p) > 1 and np.allclose(p[0], p[-1]):
            p = p[:-1]
        self.points = p

    def segments(self) -> int:
        return len(self.points)

    def evaluate(self, segment: np.ndarray, u: np.ndarray, order: int = 0) -> np.ndarray:
        k = np.asarray(segment, int)
        y0, y1 = self.points[k], self.points[(k + 1) % len(self.points)]
        u = np.asarray(u, float)[..., None]
        return y0 + u * (y1 - y0) if order == 0 else (y1 - y0) + 0.0 * u


def raw_moments(curves: Any) -> np.ndarray:
    """``(A, int x, int y, int x^2, int y^2, int x y)`` over the region the curves bound.

    Each curve adds its signed contribution: anticlockwise loops add, clockwise
    loops (holes) subtract. Exact for polynomial segments of degree at most 3.
    """
    items: Sequence[Any] = curves if isinstance(curves, (list, tuple)) else [curves]
    acc = np.zeros(6)
    for c in items:
        n = c.segments()
        k = np.repeat(np.arange(n), _U.size)
        u = np.tile(_U, n)
        w = np.tile(_WU, n)
        p = c.evaluate(k, u, 0)
        dp = c.evaluate(k, u, 1)
        x, y, dx, dy = p[:, 0], p[:, 1], dp[:, 0], dp[:, 1]
        acc += np.array([
            0.5 * np.sum(w * (x * dy - y * dx)),
            np.sum(w * 0.5 * x * x * dy),
            -np.sum(w * 0.5 * y * y * dx),
            np.sum(w * x**3 / 3.0 * dy),
            -np.sum(w * y**3 / 3.0 * dx),
            np.sum(w * 0.5 * x * x * y * dy),
        ])
    return acc


@dataclass(frozen=True)
class SecondMomentTensor:
    """Centroidal second moments of area as a symmetric tensor, with principal axes.

    In the (x, y) basis, ``matrix = [[Iyy, Ixy], [Ixy, Ixx]] = int (r - c)(r - c)^T dA``
    with the kernel's names: ``Ixx = int (y - c_y)^2 dA``, ``Iyy = int (x - c_x)^2 dA``,
    ``Ixy = int (x - c_x)(y - c_y) dA``.

    ``centroid`` and ``matrix`` are in-plane components in ``xyz``
    (``FIELD_FRAMES``, plan CR14): ``frames.typed_field(t, "matrix").to("B")``
    gives the tensor in B order, whatever the names ``Ixx`` and ``Iyy`` mean there.

    Attributes
    ----------
    area, centroid:
        Area (m^2) and centroid ``(c_x, c_y)`` (m).
    matrix:
        The 2x2 tensor above, m^4.
    """

    FIELD_FRAMES: ClassVar[dict] = {"centroid": ("xyz", "point", "m"), "matrix": ("xyz", "tensor", "m^4")}

    area: float
    centroid: np.ndarray
    matrix: np.ndarray

    @classmethod
    def from_raw(cls, raw: Any) -> "SecondMomentTensor":
        """From ``(A, int x, int y, int x^2, int y^2, int x y)``."""
        a, sx, sy, sxx, syy, sxy = (float(v) for v in raw)
        if a <= 0.0:
            raise ValueError("the region has no positive area")
        cx, cy = sx / a, sy / a
        ixx, iyy, ixy = syy - sy * sy / a, sxx - sx * sx / a, sxy - sx * sy / a
        return cls(a, np.array([cx, cy]), np.array([[iyy, ixy], [ixy, ixx]]))

    @classmethod
    def from_properties(cls, props: Mapping[str, float]) -> "SecondMomentTensor":
        """From a properties dict with ``area``, ``cx``, ``cy``, ``Ixx``, ``Iyy``, ``Ixy``."""
        return cls(float(props["area"]), np.array([float(props["cx"]), float(props["cy"])]),
                   np.array([[float(props["Iyy"]), float(props["Ixy"])], [float(props["Ixy"]), float(props["Ixx"])]]))

    @property
    def Ixx(self) -> float:  # noqa: N802 - the kernel's name
        return float(self.matrix[1, 1])

    @property
    def Iyy(self) -> float:  # noqa: N802
        return float(self.matrix[0, 0])

    @property
    def Ixy(self) -> float:  # noqa: N802
        return float(self.matrix[0, 1])

    @property
    def principal(self) -> np.ndarray:
        """Principal second moments, ascending, m^4."""
        return np.linalg.eigvalsh(self.matrix)

    @property
    def axes(self) -> np.ndarray:
        """Unit principal axes as columns, matching :attr:`principal`, first axis with x >= 0."""
        _, v = np.linalg.eigh(self.matrix)
        return v * np.where(v[0] < 0.0, -1.0, 1.0)

    @property
    def angle(self) -> float:
        """Angle from +x to the axis of the smaller principal value, radians in (-pi/2, pi/2]."""
        v = self.axes[:, 0]
        ang = float(np.arctan2(v[1], v[0]))
        return ang - np.pi if ang > np.pi / 2 else ang

    def rotated(self, theta: float) -> "SecondMomentTensor":
        """The same tensor in axes turned by ``theta`` radians anticlockwise: ``Q^T J Q``.

        Parameters
        ----------
        theta : float
            Angle in radians, anticlockwise.

        Returns
        -------
        SecondMomentTensor
            The tensor in the turned axes.
        """
        c, s = np.cos(theta), np.sin(theta)
        q = np.array([[c, -s], [s, c]])
        return SecondMomentTensor(self.area, q.T @ self.centroid, q.T @ self.matrix @ q)

    def as_properties(self) -> dict[str, float]:
        """The kernel's property names: ``area``, ``cx``, ``cy``, ``Ixx``, ``Iyy``, ``Ixy``.

        Returns
        -------
        dict
            The six values.
        """
        return {"area": self.area, "cx": float(self.centroid[0]), "cy": float(self.centroid[1]),
                "Ixx": self.Ixx, "Iyy": self.Iyy, "Ixy": self.Ixy}


def exact_second_moments(loops: Sequence[Sequence[Sequence[float]]], *, smooth: bool = True,
                         corner_deg: float = 30.0) -> SecondMomentTensor:
    """Second-moment tensor of the region bounded by ``loops`` (outer anticlockwise, holes clockwise).

    ``smooth=True`` puts a C2 cubic spline through each loop's points (for
    points sampled from a smooth boundary), split where the loop turns by more
    than ``corner_deg``; ``False`` integrates the polygon itself (the shoelace
    values).

    Parameters
    ----------
    loops : collections.abc.Sequence
        Closed boundary loops of ``(x, y)`` points.
    smooth : bool, optional
        Integrate a C2 spline through each loop (default True).
    corner_deg : float, optional
        Turn angle in degrees that splits the spline (default 30).

    Returns
    -------
    SecondMomentTensor
        Area, first and second moments.
    """
    curves = [ClosedSpline(p, corner_deg=corner_deg) if smooth else PolygonCurve(p) for p in loops]
    return SecondMomentTensor.from_raw(raw_moments(curves))


def moment_sensitivity(curves: Any, velocity: Callable[[np.ndarray], np.ndarray]) -> np.ndarray:
    """Derivative of :func:`raw_moments` for a boundary moving with outward normal velocity ``velocity``.

    Hadamard's formula, ``d/dp int f dA = oint f V_n ds`` for ``f`` = 1, x, y,
    x^2, y^2, xy. ``velocity`` maps boundary points ``(m, 2)`` to ``V_n``
    (``(m,)``), for example
    :func:`~implicit_geometry_kernel.sdf.sensitivity.shape_velocity`. The
    curves are integrated with six Gauss points per segment, so ``V_n`` should
    be smooth along each segment.
    """
    items: Sequence[Any] = curves if isinstance(curves, (list, tuple)) else [curves]
    acc = np.zeros(6)
    for c in items:
        n = c.segments()
        k = np.repeat(np.arange(n), _U.size)
        u = np.tile(_U, n)
        w = np.tile(_WU, n)
        p = c.evaluate(k, u, 0)
        ds = w * np.linalg.norm(c.evaluate(k, u, 1), axis=1)
        vn = np.asarray(velocity(p), float).reshape(-1)
        x, y = p[:, 0], p[:, 1]
        f = np.stack([np.ones_like(x), x, y, x * x, y * y, x * y])
        acc += f @ (vn * ds)
    return acc


def tensor_sensitivity(raw: Any, draw: Any) -> dict[str, Any]:
    """Derivatives of area, centroid and the centroidal tensor from raw moments and their derivatives.

    ``raw`` and ``draw`` are ``(A, int x, int y, int x^2, int y^2, int xy)``
    and its derivative (:func:`moment_sensitivity`). Returns ``area``,
    ``centroid`` (``(2,)``) and ``matrix`` (``(2, 2)``, as
    :attr:`SecondMomentTensor.matrix`).
    """
    a, sx, sy, sxx, syy, sxy = (float(v) for v in raw)
    da, dsx, dsy, dsxx, dsyy, dsxy = (float(v) for v in draw)
    dcx = (dsx * a - sx * da) / a**2
    dcy = (dsy * a - sy * da) / a**2
    diyy = dsxx - (2 * sx * dsx * a - sx * sx * da) / a**2
    dixx = dsyy - (2 * sy * dsy * a - sy * sy * da) / a**2
    dixy = dsxy - ((dsx * sy + sx * dsy) * a - sx * sy * da) / a**2
    return {"area": da, "centroid": np.array([dcx, dcy]), "matrix": np.array([[diyy, dixy], [dixy, dixx]])}


@dataclass(frozen=True)
class ThinWallTensors:
    """Thin-wall measures of a closed mid-line with wall thickness ``t(s)``.

    Attributes
    ----------
    tensor:
        :class:`SecondMomentTensor` of the wall: ``int t (r - c)(r - c)^T ds`` plus
        ``int t^3/12 nu nu^T ds`` (the wall's own bending), area ``int t ds``.
    enclosed_area:
        Area inside the mid-line, m^2.
    ds_over_t:
        ``oint ds / t``, dimensionless.
    bredt:
        ``4 A^2 / oint(ds / t)``, the torsion constant of a homogeneous single
        cell (m^4); geometric, multiply by a shear modulus downstream.
    """

    tensor: SecondMomentTensor
    enclosed_area: float
    ds_over_t: float
    bredt: float


def thin_wall_tensors(midline: Sequence[Sequence[float]], thickness: Any, *, smooth: bool = True) -> ThinWallTensors:
    """Thin-wall tensors of a closed mid-line (anticlockwise) with thickness ``thickness``.

    ``thickness`` is a number (metres) or an array with one value per mid-line
    point (linear between points along each segment).
    """
    curve: ClosedSpline | PolygonCurve = ClosedSpline(midline) if smooth else PolygonCurve(midline)
    n = curve.segments()
    tk = np.broadcast_to(np.asarray(thickness, float), (n,)) if np.ndim(thickness) == 0 else np.asarray(thickness, float)[:n]
    k = np.repeat(np.arange(n), _U.size)
    u = np.tile(_U, n)
    w = np.tile(_WU, n)
    p = curve.evaluate(k, u, 0)
    dp = curve.evaluate(k, u, 1)
    speed = np.linalg.norm(dp, axis=1)
    t = (1.0 - u) * tk[k] + u * tk[(k + 1) % n]
    ds = w * speed
    area = float(np.sum(t * ds))
    c = np.sum((t * ds)[:, None] * p, axis=0) / area
    r = p - c
    nu = np.column_stack([dp[:, 1], -dp[:, 0]]) / speed[:, None]
    j = np.einsum("i,ij,ik->jk", t * ds, r, r) + np.einsum("i,ij,ik->jk", t**3 / 12.0 * ds, nu, nu)
    enclosed = float(raw_moments(curve)[0])
    dsot = float(np.sum(ds / t))
    return ThinWallTensors(SecondMomentTensor(area, c, j), enclosed, dsot, 4.0 * enclosed**2 / dsot)


__all__ = [
    "ClosedCurve",
    "ClosedSpline",
    "PolygonCurve",
    "SecondMomentTensor",
    "ThinWallTensors",
    "exact_second_moments",
    "moment_sensitivity",
    "raw_moments",
    "tensor_sensitivity",
    "thin_wall_tensors",
]
