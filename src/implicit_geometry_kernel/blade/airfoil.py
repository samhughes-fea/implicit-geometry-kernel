"""Airfoils: chord-normalised upper and lower surfaces.

An ``Airfoil`` is built from coordinates, as a NACA 4-digit section or as an
ellipse, and answers surface and thickness queries at chord fractions. Axes: x
along the chord (leading edge to trailing edge), y through the thickness (suction
side positive).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Sequence, Union

import numpy as np

from implicit_geometry_kernel._numeric import ROUNDOFF_STEP, outer_graph, parse_number
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES
from implicit_geometry_kernel.sdf import chord_stations, resolve_spacing


# ---------------------------------------------------------------------------
# Airfoils
# ---------------------------------------------------------------------------


#: a trailing-end corner: the turn [rad] at the last point before the end, and how many
#: times the turn at the point before it (see ``Airfoil._monotone``)
_CORNER_TURN = np.radians(20.0)
#: the most the outline may turn at its leading-edge point for the nose to be read as
#: smooth (a vertical tangent there); published and catalogue aerofoils turn under 40
#: degrees there (see ``Airfoil._split_at_nose``)
_NOSE_TURN = np.radians(90.0)
_CORNER_JUMP = 2.0
#: ringing of the spline: how far it turns back in x [chord], and how many times longer
#: than its neighbour a segment there is (see ``Airfoil._without_ringing``)
_TURN_BACK = DEFAULT_TOLERANCES.solve
_SPACING_JUMP = 5.0


class Airfoil:
    """Airfoil from coordinates normalised by the chord (x from 0 at the LE to 1 at the TE).

    ``points`` run in Selig order (TE, upper surface, LE, lower surface, TE) or in the
    reverse order; the surfaces are split at the leading edge, the foremost point
    (smallest ``x``; R2, Section 4). The trailing edge can be sharp or blunt (a
    flatback).

    Parameters
    ----------
    points : array_like
        At least 5 ``(x, y)`` points round the section, either direction, closed or open
        at the TE.
    name : str, optional
        Section name (default ``"airfoil"``).

    Raises
    ------
    ValueError
        If ``points`` is not at least 5 ``(x, y)`` rows.
    """

    def __init__(self, points: Sequence[Sequence[float]] | np.ndarray, name: str = "airfoil"):
        p = np.asarray(points, dtype=float)
        if p.ndim != 2 or p.shape[1] != 2 or len(p) < 5:
            raise ValueError("an airfoil needs at least 5 (x, y) points")
        self.name = name
        self._analytic_t: float | None = None
        self._closed_te: bool = True
        # each surface is held as y(x), so both must start at the smallest x: the point
        # farthest from the trailing edge can lie past it on a thickened cambered section
        le = int(np.argmin(p[:, 0]))
        p, le = self._split_at_nose(p, le)
        first, second = p[: le + 1][::-1], p[le:]
        if np.mean(first[:, 1]) < np.mean(second[:, 1]):
            first, second = second, first
        closed = bool(np.linalg.norm(p[0] - p[-1]) <= 1e-9)
        # a smooth nose (the sides meet at the split point turning less than
        # _NOSE_TURN): each side leaves it along the same, vertical, tangent (BG-184)
        ta, tb = first[1] - first[0], second[1] - second[0]
        cos = float(-ta @ tb / (np.linalg.norm(ta) * np.linalg.norm(tb)))
        nose = bool(cos > np.cos(_NOSE_TURN))
        self._upper_curve = self._side_curve(first, closed, nose=nose)
        self._lower_curve = self._side_curve(second, closed, nose=nose)
        self._upper = outer_graph(self._upper_curve, outer=1.0)
        self._lower = outer_graph(self._lower_curve, outer=-1.0)
        x0 = min(self._upper[0, 0], self._lower[0, 0])
        x1 = max(self._upper[-1, 0], self._lower[-1, 0])
        self._x0, self._span = x0, x1 - x0

    @staticmethod
    def _split_at_nose(p: np.ndarray, le: int) -> tuple[np.ndarray, int]:
        """The points with the sides split where the nose is furthest forward (BG-184).

        ``le`` is the point furthest forward (BG-194). A spline through the
        points round it can run forward of it, on a cambered or blunt nose drawn with
        few points; split there, one side would start by running forward and then turn
        back in ``x``. The point of that spline furthest forward is put between its two
        neighbours and the sides are split there instead, so each side leaves the nose
        running aft. Where ``le`` is furthest forward the points are returned unchanged.
        """
        from scipy.interpolate import CubicSpline

        lo, hi = max(le - 3, 0), min(le + 4, len(p))
        if hi - lo < 4:
            return p, le
        window = p[lo:hi]
        t = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(window, axis=0), axis=1))])
        if np.any(np.diff(t) <= 0.0):
            return p, le
        h = np.diff(t)
        ratio = h[1:] / h[:-1]
        if np.any(np.maximum(ratio, 1.0 / ratio) > _SPACING_JUMP):
            # the spline rings beside a jump in the points' spacing (BG-194): its
            # furthest point forward is then no nose, and the points are kept
            return p, le
        i = le - lo
        spline = CubicSpline(t, window)
        u = np.linspace(t[max(i - 1, 0)], t[min(i + 1, len(t) - 1)], 801)
        xy = spline(u)
        k = int(np.argmin(xy[:, 0]))
        if not xy[k, 0] < p[le, 0] - ROUNDOFF_STEP:
            return p, le
        at = int(np.searchsorted(t, u[k]))  # the new point goes before window point ``at``
        if t[at] - u[k] <= ROUNDOFF_STEP or u[k] - t[at - 1] <= ROUNDOFF_STEP:
            return p, le
        return np.insert(p, lo + at, xy[k], axis=0), lo + at

    @staticmethod
    def _monotone(side: np.ndarray, closed_te: bool = False) -> np.ndarray:
        """The surface as a y(x) table, LE to TE: :meth:`_side_curve` sorted by x.

        Where the curve turns back in x (a blunt nose drawn with few points), sorting
        scrambles it; :func:`~implicit_geometry_kernel._numeric.outer_graph` with ``outer`` keeps the outermost crossing
        instead, which is what :class:`Airfoil` stores (BG-184).
        """
        dense = Airfoil._side_curve(side, closed_te)
        order = np.argsort(dense[:, 0], kind="stable")
        dense = dense[order]
        keep = np.concatenate([[True], np.diff(dense[:, 0]) > ROUNDOFF_STEP])
        return dense[keep]

    @staticmethod
    def _side_curve(side: np.ndarray, closed_te: bool = False, nose: bool = False) -> np.ndarray:
        """Densely resampled surface, LE to TE, from a cubic spline through the points.

        With ``nose`` the side leaves its first point (the furthest forward of a smooth
        nose, see :meth:`_split_at_nose`) along the vertical: both sides then share
        the tangent there, where each fitted with a free end would overshoot forward
        of the point on a blunt nose drawn with few points and leave a notch (BG-184).

        The samples stay in the curve's own order (by arc length), so a side whose x
        turns back keeps its shape (BG-184).

        The spline is parametrised by arc length, so blunt leading edges (where y(x)
        has a vertical tangent) are represented accurately. The given points are among
        the samples, so the surface passes through them. Where the points' spacing jumps
        and the spline rings, they are joined without overshoot
        (:meth:`_without_ringing`).

        A corner is a point where the surface turns more than 20 degrees, and more
        than twice as much as at each neighbouring point (a smooth curve turns
        by like amounts at neighbouring points, whatever its sampling). The spline is
        fitted piecewise between corners, so each corner is kept and each piece is
        the spline of its own points; one spline through a corner would bulge on
        both sides of it (BG-159). A piece of one segment is straight. Corners are
        looked for from the third point on, so a sparse leading edge is not one.
        Typical corners: a blunt base listed as points, where the surface runs on
        to the base, and the edges of a flat face.

        The trailing end is one of three kinds:

        * a corner, as above: the last piece ends there;
        * round: the surfaces meet at one point (``closed_te``) and this one arrives
          there steeper than 45 degrees without a corner (a circle, an ellipse, a root
          transition section). The spline gets a vertical end tangent and the surface
          ends at its end point; with a free end it bulges 1e-5 of chord aft of that
          point, where y(x) is not single-valued and sorting the samples by x
          scrambles the surface;
        * otherwise free (a sharp trailing edge, or a blunt one given by its corners).
        """
        if side[0, 0] > side[-1, 0]:
            side = side[::-1]
            nose = False
        keep = np.concatenate([[True], np.linalg.norm(np.diff(side, axis=0), axis=1) > 1e-12])
        side = side[keep]
        last = side[-1] - side[-2]
        corners = Airfoil._corners(side)
        t = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(side, axis=0), axis=1))])
        from scipy.interpolate import CubicSpline

        u = t[-1] * (1.0 - np.cos(np.linspace(0.0, 0.5 * np.pi, 4001)))  # fine at the LE end
        # the cosine samples are 0.04 % of chord apart at the TE end and would cut
        # anything sharper than that (the flare into a blunt trailing edge)
        u = np.union1d(u, t)
        # where a piece's points never go back in x, its cubic must not either aft of the
        # piece's first point: between sparse points into a corner or a base it overshoots
        # and comes back, and the side would turn back in x where its points do not
        # (BG-184). The point that starts the span it turns back in is then a corner too, as
        # the points' own turn there says (BG-160), and the piece is fitted again. A cubic
        # running forward of its first point, as a cambered nose does, is kept
        for _ in range(len(side)):
            corner_at_end = (len(side) - 2) in corners
            round_end = closed_te and not corner_at_end and abs(last[1]) > abs(last[0])
            cuts = [0, *corners, len(side) - 1]
            pieces, at = [], []
            added = None
            for k, (a, b) in enumerate(zip(cuts[:-1], cuts[1:])):
                tk, pk = t[a:b + 1], side[a:b + 1]
                uk = u[(u >= tk[0]) & (u <= tk[-1])]
                at.append(uk)
                if len(pk) == 2:  # one segment: straight
                    w = (uk - tk[0]) / (tk[1] - tk[0])
                    pieces.append(pk[0] + w[:, None] * (pk[1] - pk[0]))
                    continue
                # a piece of two segments has too few points for not-a-knot at both ends
                free: Any = "not-a-knot" if len(pk) > 3 else (2, 0.0)
                end_x: Any = "not-a-knot" if len(pk) > 3 else "natural"
                end_y: Any = end_x
                if round_end and k == len(cuts) - 2:
                    end_x, end_y = (free, (1, 0.0)), (free, (1, float(np.sign(last[1]))))
                if a == 0 and nose:
                    up = float(np.sign(pk[1, 1] - pk[0, 1]))
                    end_x = ((1, 0.0), end_x if isinstance(end_x, str) else end_x[1])
                    end_y = ((1, up), end_y if isinstance(end_y, str) else end_y[1])
                xk = CubicSpline(tk, pk[:, 0], bc_type=end_x)(uk)
                if not (round_end and k == len(cuts) - 2) and np.all(np.diff(pk[:, 0]) >= 0.0):
                    back = -np.diff(xk)
                    back[0.5 * (xk[:-1] + xk[1:]) <= pk[0, 0]] = 0.0
                    if float(np.clip(back, 0.0, None).sum()) > ROUNDOFF_STEP:
                        j = int(np.searchsorted(tk, uk[int(np.argmax(back))], side="right")) - 1
                        j = min(max(j, 1), len(pk) - 2)  # an inner point of the piece
                        added = a + j
                        break
                pieces.append(np.column_stack([xk, CubicSpline(tk, pk[:, 1], bc_type=end_y)(uk)]))
            if added is None or added in corners:
                break
            corners = sorted([*corners, added])
        dense = np.vstack(pieces)
        # each piece's samples, a corner in both pieces beside it
        dense = Airfoil._without_ringing(dense, np.concatenate(at), t, side)
        if round_end:
            # y(x) cannot hold what little of the round end still lies aft of its
            # end point (under 1e-6 of chord): the surface is cut at that x
            inside = dense[:, 0] < side[-1, 0]
            inside[-1] = True
            dense = dense[inside]
        keep = np.concatenate([[True], np.linalg.norm(np.diff(dense, axis=0), axis=1) > ROUNDOFF_STEP])
        return dense[keep]

    @staticmethod
    def _corners(side: np.ndarray) -> list[int]:
        """Indices of the corners of a surface's points (see :meth:`_monotone`)."""
        if len(side) < 5:
            return []
        seg = np.diff(side, axis=0)
        turn = np.abs(np.diff(np.unwrap(np.arctan2(seg[:, 1], seg[:, 0]))))  # turn[k] at point k + 1
        out = []
        for k in range(1, len(turn)):
            near = [turn[j] for j in (k - 1, k + 1) if 0 <= j < len(turn)]
            if turn[k] > _CORNER_TURN and all(turn[k] > _CORNER_JUMP * b for b in near):
                out.append(k + 1)
        return out

    @staticmethod
    def _without_ringing(dense: np.ndarray, u: np.ndarray, t: np.ndarray,
                         body: np.ndarray) -> np.ndarray:
        """``dense`` with the stretches where the spline rings joined without overshoot.

        A cubic spline rings beside a jump in the spacing of its points, typically one
        long segment at the leading edge between finely spaced surfaces. There it turns
        back in x, and sorting its samples by x would interleave them. Such a stretch
        (it turns back, and one of its segments is over five times as long as the next
        or the one before) takes the monotone cubic (PCHIP) through the same points,
        with three segments more on either side, over which the ringing dies out.
        The rest of the surface keeps the spline.

        Parameters
        ----------
        dense : numpy.ndarray
            Samples of the spline, shape ``(m, 2)``.
        u : numpy.ndarray
            Their arc-length parameters, shape ``(m,)``.
        t : numpy.ndarray
            Arc-length parameters of the given points, shape ``(n,)``.
        body : numpy.ndarray
            The given points, shape ``(n, 2)``.

        Returns
        -------
        numpy.ndarray
            The samples, shape ``(m, 2)``.
        """
        x = dense[:, 0]
        back = np.flatnonzero(np.maximum.accumulate(x) - x > _TURN_BACK)
        if back.size == 0:
            return dense
        n_seg = len(t) - 1
        segments = np.clip(np.searchsorted(t, u[back], side="right") - 1, 0, n_seg - 1)
        h = np.diff(t)
        ratio = h[1:] / h[:-1]
        jump = np.maximum(ratio, 1.0 / ratio) > _SPACING_JUMP  # between segments k and k + 1
        rings = np.zeros(n_seg, dtype=bool)
        turned = np.unique(segments)
        for run in np.split(turned, np.flatnonzero(np.diff(turned) > 1) + 1):
            if jump[max(run[0] - 1, 0): run[-1] + 1].any():
                rings[max(run[0] - 3, 0): run[-1] + 4] = True
        if not rings.any():
            return dense
        from scipy.interpolate import PchipInterpolator

        at = rings[np.clip(np.searchsorted(t, u, side="right") - 1, 0, n_seg - 1)]
        out = dense.copy()
        out[at] = PchipInterpolator(t, body)(u[at])
        return out

    @classmethod
    def naca4(cls, code: str, n: int = 81, closed_te: bool = True) -> "Airfoil":
        """NACA 4-digit section (for example ``"0018"`` or ``"2412"``) with cosine spacing."""
        code = str(code)
        if len(code) != 4 or not code.isdigit():
            raise ValueError("a NACA 4-digit code has four digits, e.g. '0018'")
        m, p, t = int(code[0]) / 100.0, int(code[1]) / 10.0, int(code[2:]) / 100.0
        from implicit_geometry_kernel.sdf import naca_four_digit_vertices

        # ``n`` is points per surface; the shared helper takes the total around the contour
        verts = naca_four_digit_vertices(m, p, t, 2 * int(n) - 1, 1.0, closed_te=closed_te)
        foil = cls(verts, f"NACA {code}")
        foil._analytic_t = t
        foil._closed_te = closed_te
        return foil

    @classmethod
    def naca5(cls, code: str, n: int = 81, closed_te: bool = True) -> "Airfoil":
        """NACA 5-digit section (for example ``"23012"``)."""
        code = str(code).strip()
        if len(code) != 5 or not code.isdigit():
            raise ValueError("a NACA 5-digit code has five digits, e.g. '23012'")
        from implicit_geometry_kernel.sdf import naca_five_digit_vertices

        L, pq, tt = int(code[0]), int(code[1:3]), int(code[3:])
        verts = naca_five_digit_vertices(L, pq, tt, 2 * int(n) - 1, 1.0, closed_te=closed_te)
        return cls(verts, f"NACA {code}")

    @classmethod
    def naca6(cls, family: int, t_percent: float, n: int = 81, closed_te: bool = True) -> "Airfoil":
        """NACA 6-series family 63 or 64, thickness as a percent of chord.

        The thickness of the embedded reference section (NACA 63-415 or 64(1)-212)
        is scaled to ``t_percent``; its camber, and so its design lift (0.4 or 0.2),
        is kept. The name says so: ``naca6(64, 18)`` is ``"NACA 64-218"``.
        """
        from implicit_geometry_kernel.sdf import naca_six_series_vertices

        verts = naca_six_series_vertices(int(family), float(t_percent), 2 * int(n) - 1, 1.0,
                                         closed_te=closed_te)
        cl_tenth = {63: 4, 64: 2}.get(int(family), 0)
        return cls(verts, f"NACA {int(family)}-{cl_tenth}{int(round(float(t_percent))):02d}")

    @classmethod
    def cst(cls, upper, lower, n: int = 81, te_thickness: float = 0.0, name: str = "CST") -> "Airfoil":
        """Kulfan CST section from upper and lower Bernstein weights (round LE, class ``√x(1-x)``)."""
        from math import comb

        au = np.asarray(upper, float).reshape(-1)
        al = np.asarray(lower, float).reshape(-1)
        if au.size < 1 or al.size < 1:
            raise ValueError("CST needs at least one weight per surface")
        x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, int(n))))
        klass = np.sqrt(np.maximum(x, 0.0)) * (1.0 - x)
        nu, nl = au.size - 1, al.size - 1
        su = sum(au[i] * comb(nu, i) * x**i * (1.0 - x) ** (nu - i) for i in range(au.size))
        sl = sum(al[i] * comb(nl, i) * x**i * (1.0 - x) ** (nl - i) for i in range(al.size))
        yu = klass * su + x * (0.5 * float(te_thickness))
        yl = -(klass * sl + x * (0.5 * float(te_thickness)))
        upper_xy = np.column_stack([x[::-1], yu[::-1]])
        lower_xy = np.column_stack([x[1:], yl[1:]])
        return cls(np.vstack([upper_xy, lower_xy]), name)

    @classmethod
    def ellipse(cls, thickness_ratio: float = 1.0, n: int = 81) -> "Airfoil":
        """Elliptical section (a circle for ``thickness_ratio = 1``), as used at blade roots."""
        phi = np.linspace(0.0, 2.0 * np.pi, 2 * n - 1)
        x = 0.5 * (1.0 + np.cos(phi))
        y = 0.5 * thickness_ratio * np.sin(phi)
        return cls(np.column_stack([x, y]), f"ellipse t/c={thickness_ratio:g}")

    def surface(self, side: str, x_c: Union[float, np.ndarray]) -> np.ndarray:
        """y/c of the ``"upper"`` or ``"lower"`` surface at chord fractions ``x_c``.

        One y per x: where the side turns back in x (a blunt nose drawn with few
        points), it is the outermost of the side's crossings at that x, the largest
        y on the upper side and the smallest on the lower (BG-184).
        :meth:`point` follows the side's own curve there.

        Parameters
        ----------
        side : str
            ``"upper"`` or ``"lower"``.
        x_c : float or numpy.ndarray
            Chord fractions in ``[0, 1]``.

        Returns
        -------
        numpy.ndarray
            ``y/c`` at ``x_c``.
        """
        pts = self._upper if side == "upper" else self._lower
        x = self._x0 + np.asarray(x_c, dtype=float) * self._span
        return np.interp(x, pts[:, 0], pts[:, 1])

    def _curve(self, side: str) -> np.ndarray:
        """The side's own curve, LE to TE; an aerofoil loaded from an archive written
        before BG-184 has none and falls back to its stored y(x) table."""
        curve = getattr(self, "_upper_curve" if side == "upper" else "_lower_curve", None)
        if curve is None:
            return self._upper if side == "upper" else self._lower
        return curve

    def turns_back(self, side: str) -> bool:
        """Whether the side's x decreases somewhere along it (a nose drawn bending back).

        Parameters
        ----------
        side : str
            ``"upper"`` or ``"lower"``.

        Returns
        -------
        bool
            True where the side's own curve turns back in x; its :meth:`surface` is then
            the outermost crossing and :meth:`point` follows the curve (BG-184).
        """
        return bool(np.any(np.diff(self._curve(side)[:, 0]) < 0.0))

    def _parameter(self, side: str) -> tuple[np.ndarray, np.ndarray]:
        """``(q, xy)``: the side's parameter at its curve samples (strictly increasing) and
        the samples in chord units (x/c, y/c)."""
        cache = self.__dict__.setdefault("_parameter_cache", {})
        if side in cache:
            return cache[side]
        curve = self._curve(side)
        xc = (curve[:, 0] - self._x0) / self._span
        if not self.turns_back(side):
            q = xc
        else:
            # distance travelled along x, scaled so the side starts and ends at its own
            # chord fractions: x/c itself wherever the side never turns back
            travel = np.concatenate([[0.0], np.cumsum(np.abs(np.diff(xc)))])
            q = xc[0] + (xc[-1] - xc[0]) * travel / travel[-1]
        keep = np.concatenate([[True], np.diff(q) > ROUNDOFF_STEP])
        out = (q[keep], np.column_stack([xc, curve[:, 1]])[keep])
        cache[side] = out
        return out

    def point(self, side: str, u: Union[float, np.ndarray]) -> np.ndarray:
        """``(x/c, y/c)`` on the ``"upper"`` or ``"lower"`` side at parameter ``u``.

        ``u`` runs from 0 where the side starts (its leading-edge point) to 1 where it
        ends. Wherever the side's x never decreases and it spans the whole chord,
        ``u`` is the chord fraction itself, so ``point(side, u) == (u, surface(side, u))``;
        a side that starts aft of the section's foremost point (the other side
        reaches further forward) is spread over its own span. Round a nose that bends back
        (a blunt section drawn with few points), ``u`` is the distance travelled
        along x, ``∫|dx|``, scaled to the side's chord span: it keeps increasing
        while x turns back, so the point follows the side's own curve, which
        ``surface`` (one y per x) cannot (BG-184).

        Parameters
        ----------
        side : str
            ``"upper"`` or ``"lower"``.
        u : float or numpy.ndarray
            Parameters in ``[0, 1]``.

        Returns
        -------
        numpy.ndarray
            Shape ``(..., 2)``: ``x/c`` and ``y/c``.
        """
        u = np.asarray(u, dtype=float)
        if not self.turns_back(side):
            # x stays on the side: where the other side reaches further forward (it
            # turns back round the nose) or aft, this one starts or ends at its own end
            table = self._upper if side == "upper" else self._lower
            x0, x1 = float(table[0, 0]), float(table[-1, 0])
            # ends that differ from the section's by round-off are its ends
            near = DEFAULT_TOLERANCES.parameter * self._span
            lo = 0.0 if x0 <= self._x0 + near else (x0 - self._x0) / self._span
            far = max(float(self._upper[-1, 0]), float(self._lower[-1, 0]))
            hi = 1.0 if x1 >= far - near else (x1 - self._x0) / self._span
            x = u if (lo, hi) == (0.0, 1.0) else lo + np.clip(u, 0.0, 1.0) * (hi - lo)
            return np.stack([x, np.asarray(self.surface(side, x), float)], axis=-1)
        q, xy = self._parameter(side)
        w = q[0] + np.clip(u, 0.0, 1.0) * (q[-1] - q[0])
        return np.stack([np.interp(w, q, xy[:, 0]), np.interp(w, q, xy[:, 1])], axis=-1)

    def thickness(self, x_c) -> np.ndarray:
        """Thickness distribution at chord fractions ``x_c``.

        Parameters
        ----------
        x_c : float or numpy.ndarray
            Chord fractions in ``[0, 1]``.

        Returns
        -------
        numpy.ndarray
            Thickness ``t/c`` (upper minus lower) at ``x_c``; analytic for a NACA
            section.
        """
        t_frac = getattr(self, "_analytic_t", None)
        if t_frac is not None:
            from implicit_geometry_kernel.sdf import naca_four_digit_thickness

            return naca_four_digit_thickness(x_c, t_frac, closed_te=getattr(self, "_closed_te", True))
        return self.surface("upper", x_c) - self.surface("lower", x_c)

    def with_thickness(self, t_c: float, n: int = 161, spacing: str | None = None) -> "Airfoil":
        """Same camber line, thickness scaled about it so max t/c is ``t_c``.

        The new section is tabulated at ``n`` chord stations spaced by ``spacing``
        (see :meth:`contour_points`).

        Parameters
        ----------
        t_c : float
            Target maximum thickness-to-chord ratio.
        n : int, optional
            Chord stations per surface (default 161).
        spacing : str, optional
            ``"cosine"`` (the default since 0.9.9) or ``"uniform"`` chord stations.

        Returns
        -------
        Airfoil
            The new section.
        """
        if t_c <= 0.0:
            raise ValueError("t/c must be positive")
        x = chord_stations(n, resolve_spacing(spacing, "Airfoil.with_thickness"))
        yu, yl = self.surface("upper", x), self.surface("lower", x)
        camber = 0.5 * (yu + yl)
        thick = yu - yl
        peak = float(np.max(thick))
        if peak <= 0.0:
            raise ValueError("airfoil has no thickness to scale")
        scale = float(t_c) / peak
        yu2, yl2 = camber + 0.5 * thick * scale, camber - 0.5 * thick * scale
        return type(self)(self._selig_from_surfaces(x, yu2, yl2), f"{self.name} t/c={t_c:g}")

    def with_te_thickness(self, te: float, n: int = 161, spacing: str | None = None) -> "Airfoil":
        """Flatback: ramp trailing-edge thickness to ``te`` (chord units) from the LE.

        The new section is tabulated at ``n`` chord stations spaced by ``spacing``
        (see :meth:`contour_points`).

        Parameters
        ----------
        te : float
            Trailing-edge thickness in chord units.
        n : int, optional
            Chord stations per surface (default 161).
        spacing : str, optional
            ``"cosine"`` (the default since 0.9.9) or ``"uniform"`` chord stations.

        Returns
        -------
        Airfoil
            The new section.
        """
        if te < 0.0:
            raise ValueError("trailing-edge thickness must be >= 0")
        x = chord_stations(n, resolve_spacing(spacing, "Airfoil.with_te_thickness"))
        yu, yl = self.surface("upper", x), self.surface("lower", x)
        add = 0.5 * (float(te) - float(yu[-1] - yl[-1]))
        return type(self)(self._selig_from_surfaces(x, yu + x * add, yl - x * add),
                          f"{self.name} TE={te:g}")

    @classmethod
    def blend(cls, a: "Airfoil", b: "Airfoil", s: float, n: int = 161, name: str | None = None,
              spacing: str | None = None) -> "Airfoil":
        """Linear surface blend; ``s = 0`` is ``a`` and ``s = 1`` is ``b``.

        Tabulated at ``n`` chord stations spaced by ``spacing`` (see :meth:`contour_points`).
        """
        w = float(np.clip(s, 0.0, 1.0))
        x = chord_stations(n, resolve_spacing(spacing, "Airfoil.blend"))
        yu = (1.0 - w) * a.surface("upper", x) + w * b.surface("upper", x)
        yl = (1.0 - w) * a.surface("lower", x) + w * b.surface("lower", x)
        return cls(cls._selig_from_surfaces(x, yu, yl), name or f"{a.name}->{b.name} s={w:g}")

    @classmethod
    def cylinder_to_airfoil(cls, airfoil: "Airfoil", s: float, n: int = 161,
                            spacing: str | None = None) -> "Airfoil":
        """Named root law: ``s = 0`` is a circle matching t/c, ``s = 1`` is ``airfoil``.

        Tabulated at ``n`` chord stations spaced by ``spacing`` (see :meth:`contour_points`).
        """
        spacing = resolve_spacing(spacing, "Airfoil.cylinder_to_airfoil")
        root = cls.ellipse(airfoil.max_thickness, n=n)
        return cls.blend(root, airfoil, s, n=n, name=f"cylinder→{airfoil.name} s={s:g}", spacing=spacing)

    @classmethod
    def interpolate_by_thickness(cls, a: "Airfoil", b: "Airfoil", t_c: float, n: int = 161,
                                 spacing: str | None = None) -> "Airfoil":
        """Blend two foils in t/c: surfaces lerp by thickness, then rescale to ``t_c``.

        Tabulated at ``n`` chord stations spaced by ``spacing`` (see :meth:`contour_points`).
        """
        spacing = resolve_spacing(spacing, "Airfoil.interpolate_by_thickness")
        ta, tb = a.max_thickness, b.max_thickness
        w = 0.0 if abs(tb - ta) < 1e-15 else (float(t_c) - ta) / (tb - ta)
        x = chord_stations(n, spacing)
        yu = (1.0 - w) * a.surface("upper", x) + w * b.surface("upper", x)
        yl = (1.0 - w) * a.surface("lower", x) + w * b.surface("lower", x)
        blended = cls(cls._selig_from_surfaces(x, yu, yl), f"{a.name}+{b.name}")
        return blended.with_thickness(t_c, n=n, spacing=spacing)

    @classmethod
    def from_selig(cls, source, name: str | None = None) -> "Airfoil":
        """Read Selig order (TE → upper → LE → lower → TE) from a ``.dat`` path or text."""
        text, label = _dat_text(source, name)
        pts = _parse_xy_pairs(text)
        return cls(pts, label or "selig")

    @classmethod
    def from_lednicer(cls, source, name: str | None = None) -> "Airfoil":
        """Read Lednicer order (upper LE→TE, then lower LE→TE) from a ``.dat`` path or text."""
        text, label = _dat_text(source, name)
        pts = _parse_lednicer(text)
        return cls(pts, label or "lednicer")

    @staticmethod
    def _selig_from_surfaces(x, yu, yl) -> np.ndarray:
        upper = np.column_stack([x[::-1], yu[::-1]])
        lower = np.column_stack([x[1:], yl[1:]])
        return np.vstack([upper, lower])

    def contour_points(self, n: int = 161, spacing: str | None = None) -> np.ndarray:
        """Closed-contour vertices in Selig order, chord-normalised, shape ``(2n - 1, 2)``.

        Each side is sampled at ``n`` chord fractions: ``spacing="uniform"`` spaces them
        evenly in x, ``spacing="cosine"`` at ``x = (1 - cos(pi u)) / 2``, which puts
        them closer together at the leading and trailing edges, where the surface
        turns fastest (R2, Section 3.7). Leaving ``spacing`` out gives ``"cosine"``
        (the default since 0.9.9; it was ``"uniform"`` before).

        Parameters
        ----------
        n : int, optional
            Chord stations per surface (default 161).
        spacing : str, optional
            ``"cosine"`` (the default since 0.9.9) or ``"uniform"`` chord stations.

        Returns
        -------
        numpy.ndarray
            Contour, shape ``(2n - 1, 2)``.
        """
        x = chord_stations(n, resolve_spacing(spacing, "Airfoil.contour_points"))
        # each side at its parameters (:meth:`point`): the chord fractions themselves
        # wherever the side never turns back in x (BG-184)
        upper = self.point("upper", x[::-1])
        lower = self.point("lower", x[1:])
        return np.vstack([upper, lower])

    def to_sdf(self, *, chord: float = 1.0, n: int = 161, spacing: str | None = None):
        """Implicit polygon adapter at ``chord`` metres, ``n`` points per side.

        ``spacing`` is ``"uniform"`` or ``"cosine"`` (see :meth:`contour_points`).
        Leaving it out gives ``"cosine"`` (the default since 0.9.9).

        Parameters
        ----------
        chord : float, optional
            Chord in metres (default 1).
        n : int, optional
            Chord stations per surface (default 161).
        spacing : str, optional
            ``"cosine"`` (the default since 0.9.9) or ``"uniform"`` chord stations.

        Returns
        -------
        AirfoilSDF
            The polygon SDF.
        """
        from implicit_geometry_kernel.sdf import AirfoilSDF

        spacing = resolve_spacing(spacing, "Airfoil.to_sdf")
        return AirfoilSDF.from_airfoil(self, chord=chord, n=n, spacing=spacing)

    @property
    def max_thickness(self) -> float:
        x = np.linspace(0.0, 1.0, 401)
        return float(self.thickness(x).max())

    def __repr__(self) -> str:
        return f"Airfoil({self.name!r})"


def _dat_text(source, name: str | None) -> tuple[str, str]:
    if isinstance(source, (str, Path)) and Path(source).is_file():
        path = Path(source)
        return path.read_text(encoding="utf-8"), name or path.stem
    return str(source), name or "airfoil"


def _parse_xy_pairs(text: str) -> np.ndarray:
    rows = []
    for line in text.splitlines():
        parts = line.replace(",", " ").split()
        if len(parts) < 2:
            continue
        x, y = parse_number(parts[0]), parse_number(parts[1])
        if x is None or y is None:  # a header or label line
            continue
        rows.append((x, y))
    if len(rows) < 5:
        raise ValueError("airfoil file needs at least 5 coordinate pairs")
    return np.asarray(rows, float)


def _parse_lednicer(text: str) -> np.ndarray:
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    counts = None
    start = 0
    for i, ln in enumerate(lines):
        parts = ln.replace(",", " ").split()
        if len(parts) == 2:
            a, b = parse_number(parts[0]), parse_number(parts[1])
            if a is None or b is None:
                continue
            nu, nl = int(a), int(b)
            if nu >= 3 and nl >= 3:
                counts = (nu, nl)
                start = i + 1
                break
    pts = _parse_xy_pairs("\n".join(lines[start:]))
    if counts is not None:
        nu, nl = counts
        if len(pts) < nu + nl:
            raise ValueError("Lednicer file has fewer points than the header counts")
        upper, lower = pts[:nu], pts[nu:nu + nl]
    else:
        le = int(np.argmin(pts[:, 0]))
        if le == 0:
            mid = len(pts) // 2
            upper, lower = pts[:mid], pts[mid:]
        else:
            return pts
    upper = upper[np.argsort(upper[:, 0])]
    lower = lower[np.argsort(lower[:, 0])]
    return np.vstack([upper[::-1], lower[1:]])
