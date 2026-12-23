"""Thin-wall integrals of strips: the one place the kernel integrates a wall as a strip.

A strip follows a reference curve ``r(s)`` with left unit normal ``nu`` and signed
curvature ``kappa`` (positive where the curve turns left). It sits at depth ``e(s)``
to the left of the curve and has thickness ``t(s)``, so its points are
``r + q nu`` for ``e - t/2 <= q <= e + t/2`` and its area element is
``(1 - q kappa) dq ds``. With ``M_k`` the integral of ``q^k`` over the thickness, the
strip's area, first and second moments per unit length are (R7.24)::

    area      M_0 - kappa M_1
    first     r (M_0 - kappa M_1) + nu (M_1 - kappa M_2)
    second    r r^T (M_0 - kappa M_1) + (r nu^T + nu r^T)(M_1 - kappa M_2)
              + nu nu^T (M_2 - kappa M_3)

Nothing is dropped: the strip's own second moment through its thickness
(``t^3 / 12``), the curvature term (``kappa t^3 / 12``) and the depth all come from
this one expression. Where the curve has a corner the curvature is concentrated at a
point; there the strips of the two sides are joined by a mitre, which is the same
expression integrated over the turn (:func:`_corner`). A straight strip is the case
``kappa = 0`` between two end faces: a quadrilateral, integrated exactly
(:func:`strip_integrals`); a mitre is the end face on a corner's bisector.

A mid-line with thickness is the case ``e = 0``. A section cut gives one strip per
wall and a section jet one strip per layer at its depth
(``thin_wall_strips()`` on each); both are integrated here.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.integration.green import SecondMomentTensor
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

_G6, _W6 = np.polynomial.legendre.leggauss(6)
_U = 0.5 * (_G6 + 1.0)  # on [0, 1]
_WU = 0.5 * _W6
_G4, _W4 = np.polynomial.legendre.leggauss(4)

#: A corner that turns by more than this is not mitred: its two strips keep square
#: ends (a mitre of a sharper corner is a spike longer than the wall is thick).
MITRE_LIMIT_DEG = 120.0


@dataclass(frozen=True)
class ThinWallIntegrals:
    """Area, centroid and second moments of a set of wall strips, in the plane's coordinates.

    Attributes
    ----------
    area:
        Area of the strips, m^2.
    centroid:
        Centroid ``(x, y)``, m.
    ixx, iyy, ixy:
        Second moments about the centroid, m^4: the integrals of ``y^2``, ``x^2``
        and ``x y``.
    enclosed_area:
        Area inside the mid-line, m^2; ``None`` unless the source is one closed mid-line.
    ds_over_t:
        ``oint ds / t`` along the closed mid-line, dimensionless; else ``None``.
    bredt:
        ``4 A^2 / oint(ds / t)``, the torsion constant of a homogeneous single cell
        (m^4); geometric, multiply by a shear modulus downstream. Else ``None``.
    """

    area: float
    centroid: tuple[float, float]
    ixx: float
    iyy: float
    ixy: float
    enclosed_area: float | None = None
    ds_over_t: float | None = None
    bredt: float | None = None

    @property
    def ixx_origin(self) -> float:
        """Second moment ``int y^2`` about the origin of the coordinates, m^4."""
        return self.ixx + self.area * self.centroid[1] ** 2

    @property
    def iyy_origin(self) -> float:
        """Second moment ``int x^2`` about the origin of the coordinates, m^4."""
        return self.iyy + self.area * self.centroid[0] ** 2

    @property
    def ixy_origin(self) -> float:
        """Product moment ``int x y`` about the origin of the coordinates, m^4."""
        return self.ixy + self.area * self.centroid[0] * self.centroid[1]

    @property
    def tensor(self) -> SecondMomentTensor:
        """The centroidal second moments as a :class:`SecondMomentTensor` (principal axes, rotation)."""
        return SecondMomentTensor(self.area, np.array(self.centroid, float),
                                  np.array([[self.iyy, self.ixy], [self.ixy, self.ixx]], float))


def _left(v: np.ndarray) -> np.ndarray:
    """The vectors ``v`` turned a quarter turn to the left."""
    return np.stack([-v[..., 1], v[..., 0]], axis=-1)


def _moments(lo: np.ndarray, hi: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """``M_0 .. M_3``: the integrals of ``q^k`` from ``lo`` to ``hi``."""
    return hi - lo, (hi**2 - lo**2) / 2.0, (hi**3 - lo**3) / 3.0, (hi**4 - lo**4) / 4.0


def _density(r: np.ndarray, nu: np.ndarray, kappa: np.ndarray, lo: np.ndarray, hi: np.ndarray,
             ds: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    """Area, first moment and second moment (about the origin) of strip samples of weight ``ds``."""
    m0, m1, m2, m3 = _moments(lo, hi)
    c0, c1, c2 = (m0 - kappa * m1) * ds, (m1 - kappa * m2) * ds, (m2 - kappa * m3) * ds
    first = (c0[:, None] * r + c1[:, None] * nu).sum(0)
    rn = np.einsum("i,ij,ik->jk", c1, r, nu)
    second = np.einsum("i,ij,ik->jk", c0, r, r) + rn + rn.T + np.einsum("i,ij,ik->jk", c2, nu, nu)
    return float(c0.sum()), first, second


def _corner(v: np.ndarray, u1: np.ndarray, u2: np.ndarray, lo: float, hi: float) -> tuple[float, np.ndarray, np.ndarray]:
    """What a mitre adds to two square-ended strips that meet at ``v``, turning from ``u1`` to ``u2``.

    At offset ``q`` to the left the mitred corner is ``v + q m / cos(theta / 2)`` (``m``
    the bisector of the two left normals), and each side's square end stops at
    ``v + q n_i``: the mitre adds a piece of signed length ``-q tan(theta / 2)`` to each
    side, which removes the overlap inside the turn and fills the gap outside it.
    """
    n1, n2 = _left(u1), _left(u2)
    cross = float(u1[0] * u2[1] - u1[1] * u2[0])
    half = 0.5 * float(np.arctan2(cross, float(u1 @ u2)))
    if abs(2.0 * half) > np.radians(MITRE_LIMIT_DEG) or half == 0.0:
        return 0.0, np.zeros(2), np.zeros((2, 2))
    m = (n1 + n2) / np.linalg.norm(n1 + n2)
    tan, cos = float(np.tan(half)), float(np.cos(half))
    q = 0.5 * (hi + lo) + 0.5 * (hi - lo) * _G4
    w = 0.5 * (hi - lo) * _W4 * (-q * tan)  # signed length of each added piece
    area, first, second = 0.0, np.zeros(2), np.zeros((2, 2))
    tip = v[None, :] + (q / cos)[:, None] * m[None, :]
    for n in (n1, n2):
        end = v[None, :] + q[:, None] * n[None, :]
        mid, d = 0.5 * (tip + end), tip - end
        area += float(w.sum())
        first += (w[:, None] * mid).sum(0)
        second += np.einsum("i,ij,ik->jk", w, mid, mid) + np.einsum("i,ij,ik->jk", w / 12.0, d, d)
    return area, first, second


def _result(area: float, first: np.ndarray, second: np.ndarray, **cell: float | None) -> ThinWallIntegrals:
    if area <= 0.0:
        return ThinWallIntegrals(0.0, (0.0, 0.0), 0.0, 0.0, 0.0)
    c = first / area
    j = second - area * np.outer(c, c)
    return ThinWallIntegrals(float(area), (float(c[0]), float(c[1])), float(j[1, 1]), float(j[0, 0]),
                             float(j[0, 1]), **cell)


def _faces(face: Any, n: int) -> np.ndarray:
    """End-face directions as an ``(n, 2)`` array; a row of zeros where none is given."""
    if face is None:
        return np.zeros((n, 2))
    f = np.nan_to_num(np.asarray(face, float).reshape(-1, 2))
    if len(f) != n:
        raise ValueError(f"one end face per strip is needed: got {len(f)} for {n} strips")
    return f


def _strip_quads(a: Any, b: Any, thickness: Any, start_face: Any, end_face: Any) -> np.ndarray:
    """The strips as quadrilaterals ``(n, 4, 2)``: start right, end right, end left, start left."""
    a = np.asarray(a, float).reshape(-1, 2)
    b = np.asarray(b, float).reshape(-1, 2)
    t = np.asarray(thickness, float).reshape(-1)
    fa, fb = _faces(start_face, len(a)), _faces(end_face, len(a))
    d = b - a
    length = np.linalg.norm(d, axis=1)
    live = (length > 0.0) & (t != 0.0)
    a, b, t, d, length, fa, fb = a[live], b[live], t[live], d[live], length[live], fa[live], fb[live]
    if not len(a):
        return np.zeros((0, 4, 2))
    u = d / length[:, None]
    nu = _left(u)
    # mitre the strips that continue through a shared end point: both end on the bisector
    scale = float(max(np.ptp(np.concatenate([a[:, 0], b[:, 0]])), np.ptp(np.concatenate([a[:, 1], b[:, 1]]))))
    step = DEFAULT_TOLERANCES.solve * max(scale, float(np.abs(t).max()))
    ends: dict[tuple[int, int], list[tuple[int, bool]]] = {}
    for i in range(len(a)):
        for p, is_start in ((a[i], True), (b[i], False)):
            ends.setdefault((int(round(p[0] / step)), int(round(p[1] / step))), []).append((i, is_start))
    for meet in ends.values():
        if len(meet) != 2:
            continue
        (i, i_start), (k, k_start) = meet
        if i == k or t[i] <= 0.0 or t[k] <= 0.0 or abs(t[i] - t[k]) > step:
            continue
        u_in = -u[i] if i_start else u[i]  # along strip i, arriving at the shared point
        u_out = u[k] if k_start else -u[k]  # along strip k, leaving it
        bisector = _left(u_in + u_out)
        for strip, at_start in ((i, i_start), (k, k_start)):
            face = fa if at_start else fb
            if not face[strip].any():
                face[strip] = bisector
    # the slant of an end face: how far the end moves along the strip per unit of offset to the left
    limit = float(np.tan(np.radians(0.5 * MITRE_LIMIT_DEG)))

    def slant(face: np.ndarray) -> np.ndarray:
        along, across = np.einsum("ij,ij->i", face, u), np.einsum("ij,ij->i", face, nu)
        s = along / np.where(across == 0.0, 1.0, across)
        return np.where((across == 0.0) | (np.abs(s) > limit), 0.0, s)

    sa, sb = slant(fa), slant(fb)
    h = 0.5 * t
    # corners, anticlockwise for a positive thickness: start right, end right, end left, start left
    return np.stack([a - h[:, None] * (nu + sa[:, None] * u), b - h[:, None] * (nu + sb[:, None] * u),
                    b + h[:, None] * (nu + sb[:, None] * u), a + h[:, None] * (nu + sa[:, None] * u)], axis=1)


def strip_integrals(a: Any, b: Any, thickness: Any, *, start_face: Any = None, end_face: Any = None,
                    through_thickness: bool = True) -> ThinWallIntegrals:
    """Integrals of straight strips given by their centre-lines and end faces.

    Each strip is the quadrilateral between its two side lines (half a thickness to
    each side of the centre-line) and its two end faces: lines through the centre-line's
    end points. Its area and moments are exact (R7.24).

    Parameters
    ----------
    a, b:
        Start and end points of each strip's centre-line, ``(n, 2)`` arrays in metres.
    thickness:
        Thickness of each strip, ``(n,)`` in metres. A negative value takes the strip
        away (a trimmed end that passes its other end).
    start_face, end_face:
        Direction of each strip's end face, ``(n, 2)``; a row of zeros or NaN leaves the
        choice to this function. Then two strips of one thickness that share an end
        point are mitred (both end on the bisector of the corner), and any other end is
        square. A face more than half of ``MITRE_LIMIT_DEG`` from square is made square.
    through_thickness:
        ``False`` gives the sums on the centre-lines alone (weight ``t ds``, nothing
        through the thickness, end faces unused), for a consumer that carries the
        thickness in its own equations.

    Returns
    -------
    ThinWallIntegrals
        Area, centroid and centroidal second moments; no cell quantities.
    """
    if not through_thickness:
        a = np.asarray(a, float).reshape(-1, 2)
        d = np.asarray(b, float).reshape(-1, 2) - a
        w = np.asarray(thickness, float).reshape(-1) * np.linalg.norm(d, axis=1)
        mid = a + 0.5 * d
        # a straight segment of uniform weight: exact with the mid-point and the length
        return _result(float(w.sum()), (w[:, None] * mid).sum(0),
                       np.einsum("i,ij,ik->jk", w, mid, mid) + np.einsum("i,ij,ik->jk", w / 12.0, d, d))
    quad = _strip_quads(a, b, thickness, start_face, end_face)
    if not len(quad):
        return ThinWallIntegrals(0.0, (0.0, 0.0), 0.0, 0.0, 0.0)
    p0, p1 = quad, np.roll(quad, -1, axis=1)
    cross = p0[..., 0] * p1[..., 1] - p1[..., 0] * p0[..., 1]
    area = 0.5 * float(cross.sum())
    first = (cross[..., None] * (p0 + p1)).sum((0, 1)) / 6.0
    pair = np.einsum("nkj,nkl->nkjl", p0, p1)
    second = np.einsum("nk,nkjl->jl", cross, 2.0 * np.einsum("nkj,nkl->nkjl", p0, p0)
                       + 2.0 * np.einsum("nkj,nkl->nkjl", p1, p1) + pair + np.swapaxes(pair, -1, -2)) / 24.0
    return _result(area, first, second)


def _thickness_at(param: np.ndarray, values: Any, knots: np.ndarray) -> np.ndarray:
    """A scalar or per-point quantity at chord-length parameter ``param`` (linear between points)."""
    if np.ndim(values) == 0:
        return np.full(param.shape, float(values))
    v = np.asarray(values, float).reshape(-1)
    if len(v) == len(knots) - 1:  # a closed loop given without its repeated first point
        v = np.append(v, v[0])
    if len(v) != len(knots):
        raise ValueError(f"one value per mid-line point is needed: got {len(v)} for {len(knots)} points")
    return np.interp(param, knots, v)


def thin_wall_integrals(source: Any, thickness: Any = None, *, depth: Any = 0.0, smooth: bool = True,
                        closed: bool = True, through_thickness: bool = True) -> ThinWallIntegrals:
    """Thin-wall integrals of a mid-line with thickness, a section cut or a section jet.

    Parameters
    ----------
    source:
        A mid-line as ``(n, 2)`` points in metres (anticlockwise when closed; the first
        point need not be repeated), or an object with ``thin_wall_strips()``: a
        ``SectionCut`` (one strip per wall) or a ``SectionJet`` (one per layer, at its
        depth).
    thickness:
        For a mid-line: the thickness in metres, one number or one value per point
        (linear in between). Not given for a cut or a jet.
    depth:
        For a mid-line: how far the strip's centre lies to the left of the mid-line
        (inside an anticlockwise loop), one number or one value per point, metres.
    smooth:
        ``True`` takes the C2 spline through the points (corners sharper than 30
        degrees stay corners); ``False`` the polygon through them.
    closed:
        Whether the mid-line is a closed loop.
    through_thickness:
        ``False`` gives the sums on the centre-lines alone, see :func:`strip_integrals`.

    Returns
    -------
    ThinWallIntegrals
        Area, centroid and centroidal second moments. For one closed mid-line also
        the enclosed area, ``oint ds / t`` and the Bredt constant, on the strip's
        centre-line.
    """
    strips = getattr(source, "thin_wall_strips", None)
    if strips is not None:
        if thickness is not None:
            raise ValueError("a cut or a jet carries its own thicknesses; thickness is for a mid-line")
        got = tuple(strips())  # (a, b, thickness) or (a, b, thickness, start_face, end_face)
        faces = {"start_face": got[3], "end_face": got[4]} if len(got) > 3 else {}
        return strip_integrals(*got[:3], **faces, through_thickness=through_thickness)
    if thickness is None:
        raise ValueError("a mid-line needs a thickness")
    from implicit_geometry_kernel.sdf import SmoothCurve

    p = np.asarray(source, float)
    if p.ndim != 2 or p.shape[1] < 2 or len(p) < (3 if closed else 2):
        raise ValueError("a mid-line needs at least three points when closed and two when open")
    p = p[:, :2]
    if closed and np.allclose(p[0], p[-1]):
        p = p[:-1]
    ring = np.vstack([p, p[:1]]) if closed else p
    knots = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(ring, axis=0), axis=1))])
    if smooth and len(p) >= 3:
        seg = SmoothCurve(p, closed=closed).segments()
        s0, h = seg["s0"], seg["s1"] - seg["s0"]
        y0, y1, m0, m1 = seg["y0"], seg["y1"], seg["m0"], seg["m1"]
    else:
        y0, y1 = ring[:-1], ring[1:]
        s0, h = knots[:-1], np.diff(knots)
        keep = h > 0.0
        y0, y1, s0, h = y0[keep], y1[keep], s0[keep], h[keep]
        m0 = m1 = np.zeros_like(y0)
    n = len(h)
    k = np.repeat(np.arange(n), _U.size)
    u = np.tile(_U, n)
    wt = np.tile(_WU, n)
    a_, b_, hh = (1.0 - u)[:, None], u[:, None], h[k][:, None]
    r = a_ * y0[k] + b_ * y1[k] + ((a_**3 - a_) * m0[k] + (b_**3 - b_) * m1[k]) * hh * hh / 6.0
    dr = (y1[k] - y0[k]) / hh + (-(3 * a_ * a_ - 1) * m0[k] + (3 * b_ * b_ - 1) * m1[k]) * hh / 6.0
    ddr = a_ * m0[k] + b_ * m1[k]
    speed = np.linalg.norm(dr, axis=1)
    tangent = dr / speed[:, None]
    nu = _left(tangent)
    kappa = (dr[:, 0] * ddr[:, 1] - dr[:, 1] * ddr[:, 0]) / speed**3
    param = s0[k] + u * h[k]
    t = _thickness_at(param, thickness, knots)
    e = _thickness_at(param, depth, knots)
    ds = wt * h[k] * speed
    if through_thickness:
        area, first, second = _density(r, nu, kappa, e - 0.5 * t, e + 0.5 * t, ds)
    else:  # weight t on the strip's centre-line, nothing through the thickness
        centre, w = r + e[:, None] * nu, t * (1.0 - e * kappa) * ds
        area, first, second = float(w.sum()), (w[:, None] * centre).sum(0), np.einsum("i,ij,ik->jk", w, centre, centre)
    # corners: where the tangent jumps between one piece and the next
    d_end = (y1 - y0) / h[:, None] + (m0 + 2.0 * m1) * h[:, None] / 6.0
    d_start = (y1 - y0) / h[:, None] - (2.0 * m0 + m1) * h[:, None] / 6.0
    turns: list[tuple[float, float, float]] = []  # depth, thickness and tan(half turn) at each mitred corner
    for i in range(n if closed else n - 1):
        j = (i + 1) % n
        u1 = d_end[i] / np.linalg.norm(d_end[i])
        u2 = d_start[j] / np.linalg.norm(d_start[j])
        cross = float(u1[0] * u2[1] - u1[1] * u2[0])
        turn = float(np.arctan2(cross, float(u1 @ u2)))
        if abs(turn) < DEFAULT_TOLERANCES.solve or abs(turn) > np.radians(MITRE_LIMIT_DEG):
            continue
        at = np.array([float(s0[i] + h[i])])
        tv = float(_thickness_at(at, thickness, knots)[0])
        ev = float(_thickness_at(at, depth, knots)[0])
        turns.append((ev, tv, float(np.tan(0.5 * turn))))
        if through_thickness:
            da, df, dj = _corner(y1[i], u1, u2, ev - 0.5 * tv, ev + 0.5 * tv)
            area, first, second = area + da, first + df, second + dj
    cell: dict[str, float | None] = {}
    if closed:
        # the strip's centre-line: the mid-line moved by e, with its corners mitred
        line = wt * h[k] * speed
        enclosed = 0.5 * float(np.sum((r[:, 0] * tangent[:, 1] - r[:, 1] * tangent[:, 0]) * line))
        enclosed -= float(np.sum((e - 0.5 * e * e * kappa) * line))
        dsot = float(np.sum((1.0 - e * kappa) * line / t))
        for ev, tv, tan in turns:
            enclosed += ev * ev * tan
            dsot -= 2.0 * ev * tan / tv
        cell = {"enclosed_area": enclosed, "ds_over_t": dsot, "bredt": 4.0 * enclosed**2 / dsot}
    return _result(area, first, second, **cell)


def as_strips(points: Any, thickness: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """One wall's polyline with one thickness as straight strips.

    Parameters
    ----------
    points:
        The wall's mid-line, ``(n, 2)`` in metres (repeat the first point to close it).
    thickness:
        The wall's thickness in metres.

    Returns
    -------
    tuple of ndarray
        Start points ``(n - 1, 2)``, end points ``(n - 1, 2)`` and thicknesses
        ``(n - 1,)``, as :func:`strip_integrals` takes them.
    """
    xy = np.asarray(points, float)[:, :2]
    if len(xy) < 2:
        return np.zeros((0, 2)), np.zeros((0, 2)), np.zeros(0)
    return xy[:-1], xy[1:], np.full(len(xy) - 1, float(thickness))


__all__ = ["MITRE_LIMIT_DEG", "ThinWallIntegrals", "as_strips", "strip_integrals", "thin_wall_integrals"]
