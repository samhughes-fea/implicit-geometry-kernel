"""High-order quadrature on cut quadtree leaves (decision 0048, plan RB12; R7.15).

The cut-leaf rule of R7, Section 3.6, replaces the boundary in a leaf by the chord
between its edge crossings, so the area method converges as ``O(h^2)`` (R7.13). This
module integrates a cut leaf to high order instead, by Saye's dimension reduction
(Saye 2015): in a leaf ``[x0, x1] x [y0, y1]`` take the *height* direction ``k`` in
which ``phi`` changes most across the leaf, and the other as the *base*. At each of
``q`` Gauss-Legendre abscissae of the base, find every root of ``phi`` on the line
across the leaf in the height direction, and integrate the moment integrands
``1, x, y, x^2, y^2, xy`` over the pieces of that line where ``phi < 0`` with ``q``
Gauss points each. Along the height the integrands are polynomials of degree two,
so ``q >= 2`` is exact there; along the base the length of the inside is smooth
while the boundary is a graph over the base in the leaf, and ``q`` Gauss points
integrate it to ``O(h^{2q})`` per leaf.

Roots are found from values of ``phi`` only. Each line is sampled at ``2q + 2``
points; a sample interval whose end values change sign is a bracket, closed by
bisection to the width of the floating-point grid; an interval without a sign change
is excluded by the Lipschitz bound ``|phi(a)| + |phi(b)| > L (b - a)`` (no zero
can lie between) or else halved and tested again, down to the coincident tolerance,
where a touching zero (a tangency) is a double root and changes no piece. With the
exact Lipschitz constant ``L`` of the field (``sdf.distance_record``) no pair of roots
is missed, so every decision about which pieces are inside is exact; only a
bracket holding three roots within one sample interval would be read as one root
(R7 Limit).
"""

from __future__ import annotations

from typing import Callable

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL

__all__ = ["cut_leaf_moments"]


def _roots_on_lines(sampler: Callable[[np.ndarray], np.ndarray], p0: np.ndarray, p1: np.ndarray,
                    n_samples: int, lipschitz: float) -> tuple[np.ndarray, np.ndarray]:
    """Every root of ``phi`` on the segments ``p0[i] -> p1[i]``, as (line index, fraction).

    Fractions are in ``[0, 1]`` along each segment.
    """
    n = len(p0)
    length = np.linalg.norm(p1 - p0, axis=1)
    s = np.linspace(0.0, 1.0, n_samples)
    pts = p0[:, None, :] + s[None, :, None] * (p1 - p0)[:, None, :]
    phi = sampler(pts.reshape(-1, 2)).reshape(n, n_samples)
    line = np.repeat(np.arange(n), n_samples - 1)
    a = np.tile(s[:-1], n)
    b = np.tile(s[1:], n)
    fa = phi[:, :-1].ravel()
    fb = phi[:, 1:].ravel()
    found_line: list[np.ndarray] = []
    found_s: list[np.ndarray] = []
    # zeros exactly at a sample: count once, at the interval's left end (and the last sample)
    at = fa == 0.0
    found_line.append(line[at])
    found_s.append(a[at])
    last = phi[:, -1] == 0.0
    found_line.append(np.flatnonzero(last))
    found_s.append(np.ones(int(last.sum())))
    floor = _TOL.coincident
    while a.size:
        change = (fa * fb < 0.0)
        # brackets: bisection to the floating-point grid
        if np.any(change):
            la, lb, ll = a[change], b[change], line[change]
            ga, gb = fa[change], fb[change]
            for _ in range(64):
                mid = 0.5 * (la + lb)
                if np.all((mid <= la) | (mid >= lb)):
                    break
                fm = sampler((p0[ll] + mid[:, None] * (p1[ll] - p0[ll])))
                left = ga * fm <= 0.0
                lb = np.where(left, mid, lb)
                gb = np.where(left, fm, gb)
                la = np.where(left, la, mid)
                ga = np.where(left, ga, fm)
            with np.errstate(divide="ignore", invalid="ignore"):
                root = np.where(gb != ga, la - ga * (lb - la) / (gb - ga), la)
            found_line.append(ll)
            found_s.append(np.clip(root, la, lb))
        # no sign change: excluded by the Lipschitz bound, or halved
        same = ~change & (fa != 0.0) & (fb != 0.0)
        width = (b - a) * length[line]
        open_ = same & (np.abs(fa) + np.abs(fb) <= lipschitz * width) & (width > floor)
        if not np.any(open_):
            break
        a, b, line, fa, fb = a[open_], b[open_], line[open_], fa[open_], fb[open_]
        mid = 0.5 * (a + b)
        fm = sampler(p0[line] + mid[:, None] * (p1[line] - p0[line]))
        hit = fm == 0.0
        found_line.append(line[hit])
        found_s.append(mid[hit])
        a, b = np.concatenate([a, mid]), np.concatenate([mid, b])
        fa, fb = np.concatenate([fa, fm]), np.concatenate([fm, fb])
        line = np.concatenate([line, line])
    return np.concatenate(found_line), np.concatenate(found_s)


def cut_leaf_moments(bounds: np.ndarray, sampler: Callable[[np.ndarray], np.ndarray], *, order: int = 3,
                     lipschitz: float = 1.0) -> np.ndarray:
    """``[A, Sx, Sy, Sxx, Syy, Sxy]`` of ``phi <= 0`` inside each leaf, summed (R7.15).

    Parameters
    ----------
    bounds : numpy.ndarray
        ``(n, 4)`` leaves ``x0, x1, y0, y1``.
    sampler : callable
        ``phi`` at ``(m, 2)`` points, returning ``(m,)``.
    order : int
        Gauss points per direction, ``q >= 2``; the error per leaf is ``O(h^{2q})``
        where the boundary is a graph over the base.
    lipschitz : float
        Lipschitz constant of ``phi`` (1 for a signed distance).

    Returns
    -------
    numpy.ndarray
        The six raw moments summed over the leaves.

    Raises
    ------
    ValueError
        If ``order < 2`` or ``lipschitz`` is not positive and finite.
    """
    q = int(order)
    if q < 2:
        raise ValueError(f"order must be at least 2 (the height integrands are quadratic); got {order}")
    if not (np.isfinite(lipschitz) and lipschitz > 0.0):
        raise ValueError(f"lipschitz must be positive and finite; got {lipschitz}")
    b = np.asarray(bounds, float).reshape(-1, 4)
    if b.size == 0:
        return np.zeros(6)
    x0, x1, y0, y1 = b.T
    # height direction: the larger corner difference of phi across the leaf
    c = sampler(np.stack([np.c_[x0, y0], np.c_[x1, y0], np.c_[x1, y1], np.c_[x0, y1]], 1).reshape(-1, 2)).reshape(-1, 4)
    gx = np.abs((c[:, 1] + c[:, 2]) - (c[:, 0] + c[:, 3]))
    gy = np.abs((c[:, 2] + c[:, 3]) - (c[:, 0] + c[:, 1]))
    height_y = gy >= gx
    # base interval and height interval per leaf, in (u = base, v = height)
    u0, u1 = np.where(height_y, x0, y0), np.where(height_y, x1, y1)
    v0, v1 = np.where(height_y, y0, x0), np.where(height_y, y1, x1)
    xi, wi = np.polynomial.legendre.leggauss(q)
    xi, wi = 0.5 * (xi + 1.0), 0.5 * wi
    n = len(b)

    def xy(uu: np.ndarray, vv: np.ndarray, hyy: np.ndarray) -> np.ndarray:
        out: np.ndarray = np.asarray(np.where(hyy[:, None], np.c_[uu, vv], np.c_[vv, uu]))
        return out

    # Saye's base step: the inside's height changes smoothly with u except where the
    # boundary meets the leaf's two faces v = v0 and v = v1, so the base interval is
    # split at the roots of phi on those faces and Gauss points go on each piece
    idx = np.arange(n)
    f0 = xy(u0, v0, height_y)
    f1 = xy(u1, v0, height_y)
    g0 = xy(u0, v1, height_y)
    g1 = xy(u1, v1, height_y)
    fl, fs = _roots_on_lines(sampler, np.r_[f0, g0], np.r_[f1, g1], 2 * q + 2, float(lipschitz))
    fl = fl % n
    bl = np.concatenate([idx, idx, fl])
    bs = np.concatenate([np.zeros(n), np.ones(n), fs])
    o = np.lexsort((bs, bl))
    bl, bs = bl[o], bs[o]
    same = bl[1:] == bl[:-1]
    sl, sa_, sb_ = bl[:-1][same], bs[:-1][same], bs[1:][same]
    keep = sb_ > sa_
    sl, sa_, sb_ = sl[keep], sa_[keep], sb_[keep]
    leaf = np.repeat(sl, q)
    frac = (sa_[:, None] + xi[None, :] * (sb_ - sa_)[:, None]).ravel()
    u = u0[leaf] + frac * (u1 - u0)[leaf]
    wu = (wi[None, :] * ((sb_ - sa_) * (u1 - u0)[sl])[:, None]).ravel()
    hy = height_y[leaf]

    p0 = xy(u, v0[leaf], hy)
    p1 = xy(u, v1[leaf], hy)
    rl, rs = _roots_on_lines(sampler, p0, p1, 2 * q + 2, float(lipschitz))
    # pieces of each line between consecutive cuts (ends and roots)
    nl = len(u)
    cuts_l = np.concatenate([np.arange(nl), np.arange(nl), rl])
    cuts_s = np.concatenate([np.zeros(nl), np.ones(nl), rs])
    order_ = np.lexsort((cuts_s, cuts_l))
    cl, cs = cuts_l[order_], cuts_s[order_]
    same = cl[1:] == cl[:-1]
    pl, sa, sb = cl[:-1][same], cs[:-1][same], cs[1:][same]
    keep = sb > sa
    pl, sa, sb = pl[keep], sa[keep], sb[keep]
    mid = p0[pl] + (0.5 * (sa + sb))[:, None] * (p1[pl] - p0[pl])
    inside = sampler(mid) < 0.0
    pl, sa, sb = pl[inside], sa[inside], sb[inside]
    vlo = v0[leaf[pl]] + sa * (v1 - v0)[leaf[pl]]
    vhi = v0[leaf[pl]] + sb * (v1 - v0)[leaf[pl]]
    vv = vlo[:, None] + xi[None, :] * (vhi - vlo)[:, None]
    w = wu[pl][:, None] * wi[None, :] * (vhi - vlo)[:, None]
    uu = np.broadcast_to(u[pl][:, None], vv.shape)
    hyp = hy[pl][:, None]
    X = np.where(hyp, uu, vv)
    Y = np.where(hyp, vv, uu)
    return np.array([w.sum(), (w * X).sum(), (w * Y).sum(), (w * X * X).sum(), (w * Y * Y).sum(),
                     (w * X * Y).sum()])
