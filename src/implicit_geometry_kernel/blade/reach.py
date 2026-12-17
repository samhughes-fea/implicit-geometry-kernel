"""Global reach of an offset: medial radii of an oriented point sample (decision 0048, plan RB9).

:meth:`SurfaceTensors.offset <implicit_geometry_kernel.blade.SurfaceTensors.offset>`
checks that an offset stays inside every radius of curvature, ``det(1 - zeta S) > 0``.
That check is local: two parts of a surface that are far apart along the surface
but close in space (the two skins near a thin trailing edge, a cap stack facing a
web) can have offsets that cross although each part is flat. The distance at which
that happens is the *reach*: the distance from the surface to its medial axis.

:func:`medial_radii` gives, for every sample ``p`` with unit normal ``n``, the
radius of the largest ball touching the surface at ``p`` on each side that holds no
other sample (R11.22)::

    r_+(p) = min over q with (q - p).n > 0 of |q - p|^2 / (2 (q - p).n)

and the same with ``-n`` for ``r_-``. The minimum is found by the shrinking-ball
iteration on a k-d tree: a sample ``q`` lies strictly inside the ball of radius
``r`` tangent at ``p`` exactly when its own radius is below ``r``, so the iteration
stops at the minimum over the sample, not at an estimate. Where principal
curvatures are given, the focal distance ``1 / kappa`` on each side caps the radius,
so the local part of the reach is analytic and the sample supplies the global part.

An offset ``x + zeta n`` of the sample is one-to-one while ``0 <= zeta < r_+`` or
``0 <= -zeta < r_-`` at every sample (:meth:`MedialRadii.check_offset`).

Error: the radii are exact for the sample. Between samples the surface can enter a
ball by at most the sagitta of the sample spacing ``h``, ``h^2 kappa / 8``, so the
reach of the continuous surface is that of the sample to ``O(h^2)`` (R11 Limit 8).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

__all__ = ["MedialRadii", "medial_radii"]


@dataclass(frozen=True)
class MedialRadii:
    """Medial-ball radii on both sides of an oriented point sample.

    Attributes
    ----------
    plus, minus:
        ``(n,)`` radius of the largest empty ball tangent at each sample on the side
        of ``+normal`` and of ``-normal``, metres; ``inf`` where no sample bounds it
        within ``r_max`` and no curvature caps it.
    partner_plus, partner_minus:
        ``(n,)`` index of the sample on the boundary of that ball (the other side of
        the bottleneck); ``-1`` where the focal distance or nothing bounds it.
    focal_plus, focal_minus:
        ``(n,)`` focal distance ``1 / kappa`` on each side from the given curvatures
        (``inf`` where the surface does not bend towards that side or none were given).
    index:
        ``(n,)`` caller's ids of the samples (node numbers for a mesh), else ``arange``.
    """

    plus: np.ndarray
    minus: np.ndarray
    partner_plus: np.ndarray
    partner_minus: np.ndarray
    focal_plus: np.ndarray
    focal_minus: np.ndarray
    index: np.ndarray

    def __len__(self) -> int:
        return int(self.plus.size)

    @property
    def reach(self) -> float:
        """The smallest radius on either side, the largest offset safe everywhere, in metres."""
        if self.plus.size == 0:
            return float("inf")
        return float(min(self.plus.min(), self.minus.min()))

    def offset_ok(self, zeta: Any) -> np.ndarray:
        """Whether the offset ``x + zeta n`` stays inside the medial ball at each sample.

        Parameters
        ----------
        zeta : float or array_like
            Signed offset along the normal in metres, broadcast against the samples.

        Returns
        -------
        ndarray of bool
            ``zeta < plus`` where ``zeta >= 0`` and ``-zeta < minus`` where ``zeta < 0``.
        """
        z = np.broadcast_to(np.asarray(zeta, float), self.plus.shape)
        return np.where(z >= 0.0, z < self.plus, -z < self.minus)

    def check_offset(self, zeta: Any) -> None:
        """Raise if the offset ``x + zeta n`` is not one-to-one.

        Parameters
        ----------
        zeta : float or array_like
            Signed offset along the normal in metres, broadcast against the samples.

        Raises
        ------
        ValueError
            Naming the sample where the offset exceeds its medial radius by the most,
            the radius there and the sample that bounds it.
        """
        ok = self.offset_ok(zeta)
        if bool(np.all(ok)):
            return
        z = np.broadcast_to(np.asarray(zeta, float), self.plus.shape)
        r = np.where(z >= 0.0, self.plus, self.minus)
        excess = np.where(ok, -np.inf, np.abs(z) - r)
        i = int(np.argmax(excess))
        side = "plus" if z[i] >= 0.0 else "minus"
        partner = int((self.partner_plus if side == "plus" else self.partner_minus)[i])
        what = (f"sample {int(self.index[partner])}" if partner >= 0
                else "its own centre of curvature")
        raise ValueError(
            f"the offset {float(z[i]):.6g} m at sample {int(self.index[i])} reaches the medial axis "
            f"({side} side radius {float(r[i]):.6g} m, bounded by {what}); "
            f"the offset is not one-to-one")


def _side(tree, pts: np.ndarray, nrm: np.ndarray, r_max: float, k: int) -> tuple[np.ndarray, np.ndarray]:
    """Shrinking-ball radius on the side of ``nrm`` at every sample, and the sample bounding it."""
    n = len(pts)
    r = np.full(n, r_max)
    partner = np.full(n, -1, dtype=np.int64)
    active = np.arange(n)
    for _ in range(n + 1):  # each pass strictly shrinks every active ball: at most n passes
        if active.size == 0:
            break
        p, nv, ra = pts[active], nrm[active], r[active]
        _, nb = tree.query(p + ra[:, None] * nv, k=k)
        nb = np.asarray(nb).reshape(len(active), -1)
        d = pts[nb] - p[:, None, :]
        dn = np.einsum("ijk,ik->ij", d, nv)
        dd = np.einsum("ijk,ijk->ij", d, d)
        with np.errstate(divide="ignore", invalid="ignore"):
            rq = np.where(dn > 0.0, dd / (2.0 * dn), np.inf)
        j = np.argmin(rq, axis=1)
        best = rq[np.arange(len(active)), j]
        shrink = best < ra  # q strictly inside the ball  <=>  r(q) < r (R11.22)
        r[active[shrink]] = best[shrink]
        partner[active[shrink]] = nb[np.arange(len(active)), j][shrink]
        active = active[shrink]
    return r, partner


def _focal(k_side: np.ndarray | None, n: int) -> np.ndarray:
    if k_side is None:
        return np.full(n, np.inf)
    k = np.asarray(k_side, float)
    with np.errstate(divide="ignore"):
        return np.where(k > 0.0, 1.0 / k, np.inf)


def medial_radii(points, normals, *, k1=None, k2=None, r_max: float | None = None,
                 index=None, neighbours: int = 4) -> MedialRadii:
    """Medial-ball radii on both sides of every sample of an oriented surface (R11.22).

    Parameters
    ----------
    points : array_like
        ``(n, 3)`` (or ``(n, 2)``) sample positions in metres.
    normals : array_like
        ``(n, d)`` unit normals; ``plus`` is the side they point to.
    k1, k2 : array_like, optional
        ``(n,)`` principal curvatures, positive where the surface bends towards the
        normal (the sign of :class:`~implicit_geometry_kernel.blade.SurfaceTensors`).
        The focal distance ``1 / max(k1, k2)`` caps ``plus`` and ``-1 / min(k1, k2)``
        caps ``minus``. A curve in the plane passes its one curvature as ``k1``.
    r_max : float, optional
        Largest radius searched; a side with no sample inside this ball is reported
        unbounded (``inf``); radii are exact below it. Default: the diagonal of the
        sample's bounding box.
    index : array_like, optional
        ``(n,)`` ids reported in errors (node numbers for a mesh).
    neighbours : int
        Samples looked at per iteration; any value gives the same radii.

    Returns
    -------
    MedialRadii
        Radii, the samples bounding them, and the focal distances.

    Raises
    ------
    ValueError
        If the shapes disagree, a normal is not of unit length or ``r_max`` is not
        finite and positive.
    """
    from scipy.spatial import cKDTree

    pts = np.asarray(points, float)
    nrm = np.asarray(normals, float)
    if pts.ndim != 2 or nrm.shape != pts.shape:
        raise ValueError(f"points {pts.shape} and normals {nrm.shape} must both be (n, d)")
    n = len(pts)
    ids = np.arange(n) if index is None else np.asarray(index)
    if n == 0:
        e = np.empty(0)
        return MedialRadii(e, e, e.astype(np.int64), e.astype(np.int64), e, e, ids)
    length = np.linalg.norm(nrm, axis=1)
    if not np.allclose(length, 1.0, rtol=0.0, atol=DEFAULT_TOLERANCES.collinear):
        raise ValueError(f"normals must be unit vectors (sample {int(ids[np.argmax(np.abs(length - 1.0))])})")
    if r_max is None:
        r_max = float(np.linalg.norm(pts.max(axis=0) - pts.min(axis=0)))
    if not (np.isfinite(r_max) and r_max > 0.0):
        raise ValueError(f"r_max must be finite and positive, got {r_max}")
    tree = cKDTree(pts)
    k = int(min(max(neighbours, 1), n))
    plus, p_plus = _side(tree, pts, nrm, float(r_max), k)
    minus, p_minus = _side(tree, pts, -nrm, float(r_max), k)
    plus = np.where(p_plus < 0, np.inf, plus)
    minus = np.where(p_minus < 0, np.inf, minus)
    if k1 is None and k2 is None:
        f_plus = f_minus = np.full(n, np.inf)
    else:
        ka = np.asarray(k1 if k1 is not None else k2, float)
        kb = np.asarray(k2 if k2 is not None else k1, float)
        f_plus = _focal(np.maximum(ka, kb), n)
        f_minus = _focal(-np.minimum(ka, kb), n)
    p_plus = np.where(f_plus < plus, -1, p_plus)
    p_minus = np.where(f_minus < minus, -1, p_minus)
    return MedialRadii(np.minimum(plus, f_plus), np.minimum(minus, f_minus), p_plus, p_minus,
                       f_plus, f_minus, ids)
