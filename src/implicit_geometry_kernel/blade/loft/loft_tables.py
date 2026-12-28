"""Span tables and airfoil morph helpers for BladeGeometry."""
from __future__ import annotations

from typing import Callable, Optional, Sequence, Union

import numpy as np

from implicit_geometry_kernel._numeric import outer_graph
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

Thickness = Union[float, Callable[[float], float]]
SpanTable = Union[Callable, Sequence]
_FORK_TWIST_SIGN = -1.0


class _Constant:
    """``f(z) = value`` for every ``z``; a module-level class so a blade pickles."""

    __slots__ = ("value",)

    def __init__(self, value) -> None:
        self.value = value

    def __call__(self, z):
        return self.value


class _LawLookup:
    """``f(z)`` through one span law (``float(law.at(z))``), picklable."""

    def __init__(self, law) -> None:
        self.span_laws = (law,)

    def __call__(self, zz):
        return float(self.span_laws[0].at(float(zz)))


class _LawsLookup:
    """``f(z)`` as a tuple, one span law per column, picklable."""

    def __init__(self, laws) -> None:
        self.span_laws = tuple(laws)

    def __call__(self, zz):
        return tuple(float(law.at(float(zz))) for law in self.span_laws)


class _TableLookup:
    """Linear ``np.interp`` through a ``(z, values)`` table, picklable."""

    def __init__(self, z, v, span_laws) -> None:
        self.z = z
        self.v = v
        self.span_laws = span_laws

    def __call__(self, zz: float) -> float:
        return float(np.interp(zz, self.z, self.v))


class _TableLookupVec:
    """Linear ``np.interp`` of each column of a ``(z, values)`` table, as a tuple, picklable."""

    def __init__(self, z, v, cols: int, span_laws) -> None:
        self.z = z
        self.v = v
        self.cols = cols
        self.span_laws = span_laws

    def __call__(self, zz: float):
        return tuple(float(np.interp(zz, self.z, self.v[:, i])) for i in range(self.cols))


def _gauge_law(value, name: str) -> Callable:
    """A thickness, a ``(suction, pressure)`` or per-web sequence, or a callable of z."""
    if callable(value):
        return value
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        v = float(value)
        if v < 0.0:
            raise ValueError(f"{name} must be >= 0")
        return _Constant(v)
    vals = tuple(float(v) for v in value)
    if any(v < 0.0 for v in vals):
        raise ValueError(f"{name} must be >= 0")
    if not vals:
        raise ValueError(f"{name} is empty")
    return _Constant(vals)


def _as_function(value: Thickness, name: str) -> Callable[[float], float]:
    if callable(value):
        return value
    v = float(value)
    if v < 0.0:
        raise ValueError(f"{name} must be >= 0")
    return _Constant(v)


def _as_pitch_axis(value: Union[float, SpanTable], interp=None):
    """Required piercing-point fraction: a constant in (0, 1) or a span table."""
    if isinstance(value, bool):
        raise TypeError("pitch_axis is required (a chord fraction or span table)")
    if isinstance(value, (int, float)):
        f = float(value)
        if not 0.0 < f < 1.0:
            raise ValueError("pitch_axis must be a chord fraction in (0, 1)")
        return _Constant(f)
    table = _as_span_table(value, "pitch_axis", interp=interp)
    if table is None:
        raise TypeError("pitch_axis is required (a chord fraction or span table)")
    return table


def _as_span_table(value: Optional[SpanTable], name: str, *, cols: int = 1, interp=None):
    """Lookup ``f(z)``: linear, or through ``interp(z, values, name)`` (PCHIP).

    ``None`` means use the bounding stations. Callables pass through unchanged.
    A lookup built from a table carries ``span_laws``, one ``SpanLaw`` per column
    (``PchipLaw`` or ``TableLaw``), so its derivatives can be taken analytically
    (decision 0017); evaluation does not go through them on the linear path.
    """
    from implicit_geometry_kernel.structure import TableLaw

    if value is None:
        return None
    if callable(value):
        return value
    if not isinstance(value, (tuple, list)) or len(value) != 2:
        raise ValueError(f"{name} must be a callable or a (z, values) pair")
    z = np.asarray(value[0], float).reshape(-1)
    v = np.asarray(value[1], float)
    if z.size < 2 or np.any(np.diff(z) <= 0.0):
        raise ValueError(f"{name} needs strictly increasing z of length >= 2")
    if v.shape[0] != z.size:
        raise ValueError(f"{name} values must match z")
    if interp is not None:
        if cols == 1:
            law = interp(z, np.asarray(v, float).reshape(z.size), name)
            return _LawLookup(law)
        if v.ndim != 2 or v.shape[1] != cols:
            raise ValueError(f"{name} values must have shape (n, {cols})")
        laws = tuple(interp(z, v[:, i], f"{name}[{i}]") for i in range(cols))
        return _LawsLookup(laws)
    if cols == 1:
        v = np.asarray(v, float).reshape(z.size)
        return _TableLookup(z, v, (TableLaw(z.tolist(), v.tolist()),))
    if v.ndim != 2 or v.shape[1] != cols:
        raise ValueError(f"{name} values must have shape (n, {cols})")
    return _TableLookupVec(z, v, cols, tuple(TableLaw(z.tolist(), v[:, i].tolist()) for i in range(cols)))


def _smoothstep(w: float) -> float:
    w = float(np.clip(w, 0.0, 1.0))
    return w * w * (3.0 - 2.0 * w)


def _smoothstep_many(w: np.ndarray) -> np.ndarray:
    w = np.clip(np.asarray(w, float), 0.0, 1.0)
    return w * w * (3.0 - 2.0 * w)


def _near_circle(foil) -> bool:
    name = str(getattr(foil, "name", "")).lower()
    return float(foil.max_thickness) >= 0.6 or "ellipse" in name


_MORPH_RULES = ("auto", "smoothstep", "thickness", "linear", "pchip")


def _pchip_columns(zk: np.ndarray, values: np.ndarray) -> np.ndarray:
    """Fritsch–Carlson knot slopes of every column of ``values`` (``(n, m)``) over ``zk``."""
    from implicit_geometry_kernel.structure import pchip_slopes

    return np.column_stack([pchip_slopes(zk, values[:, i]) for i in range(values.shape[1])])


def _hermite_columns(z: np.ndarray, zk: np.ndarray, vk: np.ndarray, dk: np.ndarray, order: int = 0) -> np.ndarray:
    """Cubic Hermite rows at each ``z`` (``(len(z), m)``) from knot rows ``vk`` and slopes ``dk``."""
    z = np.clip(np.asarray(z, float).reshape(-1), zk[0], zk[-1])
    if zk.size == 1:
        return np.broadcast_to(vk[0] if order == 0 else np.zeros_like(vk[0]), (len(z), vk.shape[1])).copy()
    k = np.clip(np.searchsorted(zk, z, side="right") - 1, 0, zk.size - 2)
    h = (zk[k + 1] - zk[k])[:, None]
    t = (z - zk[k])[:, None] / h
    y0, y1 = vk[k], vk[k + 1]
    m0, m1 = dk[k] * h, dk[k + 1] * h
    if order == 0:
        t2, t3 = t * t, t * t * t
        return (2 * t3 - 3 * t2 + 1) * y0 + (t3 - 2 * t2 + t) * m0 + (-2 * t3 + 3 * t2) * y1 + (t3 - t2) * m1
    t2 = t * t
    return ((6 * t2 - 6 * t) * y0 + (3 * t2 - 4 * t + 1) * m0 + (-6 * t2 + 6 * t) * y1 + (3 * t2 - 2 * t) * m1) / h


#: Absolute leave-one-out floor for the aerofoil checks, in fractions of chord, so
#: a quantity that hardly varies (a sharp TE's zero gap) is not refused on rounding.
_MORPH_ATOL = DEFAULT_TOLERANCES.solve


class Surfaces(tuple):
    """``(x, upper, lower)``: a section's surfaces as y on the chord grid ``x``.

    It unpacks as the plain 3-tuple it always was. :attr:`sides` adds each side's
    own samples, ``(x_upper, upper, x_lower, lower)``, which follow the side's
    curve where it turns back in x (a blunt nose drawn with few points, BG-184);
    elsewhere they are ``(x, upper, x, lower)``. Build outlines from
    :func:`side_curves`.
    """

    sides: tuple

    def __new__(cls, x, upper, lower, sides=None):
        obj = super().__new__(cls, (x, upper, lower))
        obj.sides = tuple(sides) if sides is not None else (x, upper, x, lower)
        return obj

    def __reduce__(self):
        return (type(self), (*tuple(self), self.sides))


class ManySurfaces(tuple):
    """``interpolate_many``'s 7-tuple, with :attr:`sides` as for :class:`Surfaces` (rows per z)."""

    sides: tuple

    def __new__(cls, values, sides=None):
        obj = super().__new__(cls, tuple(values))
        x, upper, lower = obj[4], obj[5], obj[6]
        obj.sides = tuple(sides) if sides is not None else (
            np.broadcast_to(x, np.shape(upper)), upper, np.broadcast_to(x, np.shape(lower)), lower)
        return obj

    def __reduce__(self):
        return (type(self), (tuple(self), self.sides))


def side_curves(surfaces) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """``(x_upper, upper, x_lower, lower)`` of ``interpolate``'s surfaces (or of
    ``interpolate_many``'s whole tuple): each side's own samples (BG-184)."""
    sides = getattr(surfaces, "sides", None)
    if sides is not None:
        return sides
    if len(surfaces) == 3:
        x, upper, lower = surfaces
        return x, upper, x, lower
    x, upper, lower = surfaces[4], surfaces[5], surfaces[6]
    return np.broadcast_to(x, np.shape(upper)), upper, np.broadcast_to(x, np.shape(lower)), lower


def _side_xy(foil, side: str, q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``(x/c, y/c)`` of a station aerofoil's side at parameters ``q`` (``Airfoil.point``).

    A side that never turns back in x gives ``x/c = q`` exactly and ``y`` from
    ``surface``, so the blend of such sections is the y(x) blend it was before BG-184.
    """
    q = np.asarray(q, float)
    if getattr(foil, "point", None) is None:
        return q.copy(), np.asarray(foil.surface(side, q), float)
    p = np.asarray(foil.point(side, q), float)
    return p[..., 0], p[..., 1]


def side_on_grid(xs: np.ndarray, ys: np.ndarray, x: np.ndarray, outer: float) -> np.ndarray:
    """y of a blended side at chord fractions ``x``: itself where its samples are at ``x``,
    otherwise the outermost crossing (``Airfoil.surface``'s rule, BG-184)."""
    if np.array_equal(xs, x):
        return ys

    table = outer_graph(np.column_stack([xs, ys]), outer)
    return np.interp(x, table[:, 0], table[:, 1])


def side_on_grid_rows(xs: np.ndarray, ys: np.ndarray, x: np.ndarray, outer: float) -> np.ndarray:
    if np.array_equal(xs, np.broadcast_to(x, xs.shape)):
        return ys
    return np.vstack([side_on_grid(a, b, x, outer) for a, b in zip(xs, ys)])


class PchipMorph:
    """The aerofoil surfaces as a C1 function of span: PCHIP through the stations at each ``x``.

    ``airfoil_morph="pchip"`` (decision 0014 extended to the aerofoil): at each
    chord sample ``x`` the upper and lower surfaces of the station aerofoils are
    knots of a shape-preserving cubic in ``z`` (R3.20). The surface is then C1 in
    ``z`` across stations, where the per-bay rules are only C0, and it never
    overshoots the stations' own values at that ``x``, so no thickness or camber
    is invented between them. The station sections are reproduced exactly.

    The station thickness peaks (``t/c``) and the trailing-edge gaps must pass the
    leave-one-out check (:func:`~implicit_geometry_kernel.structure.check_pchip_sampling`);
    otherwise PCHIP could make up a thickness distribution the stations do not
    resolve. :attr:`sampling` holds the reports.
    """

    def __init__(self, stations, x: np.ndarray, *, rtol: float = 5e-3) -> None:
        from implicit_geometry_kernel.structure import check_pchip_sampling

        self.x = np.asarray(x, float)
        self.z = np.asarray([float(s.z) for s in stations], float)
        up = [_side_xy(s.airfoil, "upper", self.x) for s in stations]
        lo = [_side_xy(s.airfoil, "lower", self.x) for s in stations]
        self.x_upper = np.vstack([np.broadcast_to(a, self.x.shape) for a, _ in up])
        self.x_lower = np.vstack([np.broadcast_to(a, self.x.shape) for a, _ in lo])
        self.upper = np.vstack([b for _, b in up])
        self.lower = np.vstack([b for _, b in lo])
        self.d_upper = _pchip_columns(self.z, self.upper)
        self.d_lower = _pchip_columns(self.z, self.lower)
        self.d_x_upper = _pchip_columns(self.z, self.x_upper)
        self.d_x_lower = _pchip_columns(self.z, self.x_lower)
        self._grid_upper = bool(np.array_equal(self.x_upper, np.broadcast_to(self.x, self.x_upper.shape)))
        self._grid_lower = bool(np.array_equal(self.x_lower, np.broadcast_to(self.x, self.x_lower.shape)))
        dense = np.linspace(0.0, 1.0, 401)
        peaks = [float(np.max(np.asarray(s.airfoil.surface("upper", dense)) - np.asarray(s.airfoil.surface("lower", dense))))
                 for s in stations]
        gaps = (self.upper[:, -1] - self.lower[:, -1]).tolist()
        self.sampling = (
            check_pchip_sampling(self.z.tolist(), peaks, name="airfoil t/c", rtol=rtol, atol=_MORPH_ATOL),
            check_pchip_sampling(self.z.tolist(), gaps, name="airfoil TE gap / c", rtol=rtol, atol=_MORPH_ATOL),
        )

    @property
    def ok(self) -> bool:
        """True when every sampling report passes."""
        return all(r.ok for r in self.sampling)

    def surfaces(self, zs, order: int = 0) -> tuple[np.ndarray, np.ndarray]:
        """``(upper, lower)`` as y on the chord grid, each ``(len(zs), len(x))``; ``order=1``
        gives their z-derivatives (at fixed parameter where a side turns back, BG-184)."""
        if order == 0:
            xu, yu, xl, yl = self.sides(zs)
            return side_on_grid_rows(xu, yu, self.x, 1.0), side_on_grid_rows(xl, yl, self.x, -1.0)
        return (_hermite_columns(zs, self.z, self.upper, self.d_upper, order),
                _hermite_columns(zs, self.z, self.lower, self.d_lower, order))

    def sides(self, zs, order: int = 0) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """``(x_upper, upper, x_lower, lower)`` at the grid's parameters, each ``(len(zs), len(x))``.

        Each side's samples follow its own curve (BG-184); ``x_*`` is ``x`` itself
        where no station's side turns back. ``order=1`` gives the z-derivatives.
        """
        n = len(np.asarray(zs, float).reshape(-1))

        def along(xs, dxs, row_is_grid):
            if row_is_grid:  # no station turns back: x is the grid itself, exactly
                return np.broadcast_to(self.x if order == 0 else 0.0 * self.x, (n, self.x.size)).copy()
            return _hermite_columns(zs, self.z, xs, dxs, order)

        return (along(self.x_upper, self.d_x_upper, self._grid_upper),
                _hermite_columns(zs, self.z, self.upper, self.d_upper, order),
                along(self.x_lower, self.d_x_lower, self._grid_lower),
                _hermite_columns(zs, self.z, self.lower, self.d_lower, order))


def _mix(s, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """``(1 - s) a + s b``; ``a`` itself where both are the same samples (a side's x on the
    chord grid stays exactly on it)."""
    if np.array_equal(a, b):
        return np.broadcast_to(a, np.broadcast_shapes(np.shape(a), np.shape(np.asarray(s) * a))).copy()
    return (1.0 - s) * a + s * b


def _morph_sides(fa, fb, w: float, x: np.ndarray, rule: str = "auto"
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """TE-preserving morph between two station airfoils, side by side.

    ``rule="auto"`` (station-table blades) uses a smoothstep blend when one
    parent is at least 60 % thick or named like an ellipse and the other is
    not, a linear blend when both are, and ``Airfoil.interpolate_by_thickness``
    otherwise. ``"smoothstep"``, ``"thickness"`` and ``"linear"`` force that
    one rule on every interval, so a consumer does not have to probe quarter
    stations to see which rule fired (G7).

    Each side is blended point by point at the parameters ``x`` (``Airfoil.point``):
    the chord fractions themselves wherever the parents' sides never turn back in
    x, and the distance travelled along x round a nose that does (BG-184). No
    intermediate airfoil is refitted, so a loft between equal airfoils reproduces
    them exactly at every ``z``.

    Returns
    -------
    tuple
        ``(x_upper, upper, x_lower, lower)``, chord units, one sample per parameter.
    """
    w = float(np.clip(w, 0.0, 1.0))
    x = np.asarray(x, float)
    if rule not in _MORPH_RULES:
        raise ValueError(f"airfoil_morph must be one of {', '.join(_MORPH_RULES)}; got {rule!r}")
    if rule == "pchip":
        raise ValueError('airfoil_morph="pchip" blends all stations at once (PchipMorph), not one bay')
    xua, ua = _side_xy(fa, "upper", x)
    xla, la = _side_xy(fa, "lower", x)
    if w <= 1e-15:
        return xua, ua, xla, la
    xub, ub = _side_xy(fb, "upper", x)
    xlb, lb = _side_xy(fb, "lower", x)
    if w >= 1.0 - 1e-15:
        return xub, ub, xlb, lb

    def lerp(s: float, xs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        # y on the chord grid: the thickness peaks only
        yu = (1.0 - s) * np.asarray(fa.surface("upper", xs), float) + s * np.asarray(fb.surface("upper", xs), float)
        yl = (1.0 - s) * np.asarray(fa.surface("lower", xs), float) + s * np.asarray(fb.surface("lower", xs), float)
        return yu, yl

    def profile(s: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        return (_mix(s, xua, xub), (1.0 - s) * ua + s * ub, _mix(s, xla, xlb), (1.0 - s) * la + s * lb)

    te_w = w  # the weight the trailing-edge gap follows: the rule's own (BG-057)
    if rule == "linear":
        x_up, upper, x_lo, lower = profile(w)
    elif rule == "smoothstep":
        te_w = _smoothstep(w)
        x_up, upper, x_lo, lower = profile(te_w)
    elif rule == "thickness" or not (_near_circle(fa) or _near_circle(fb)):
        # Lerp the surfaces in t/c, then scale thickness about the camber line so the
        # peak t/c is the lerped one (Airfoil.interpolate_by_thickness, evaluated at x).
        # Peaks come from the sampled surfaces themselves, not Airfoil.max_thickness
        # (analytic for NACA sections), so equal parents give a scale of exactly 1.
        dense = np.linspace(0.0, 1.0, 401)  # the grid Airfoil.max_thickness uses
        ta = float(np.max(np.asarray(fa.surface("upper", dense)) - np.asarray(fa.surface("lower", dense))))
        tb = float(np.max(np.asarray(fb.surface("upper", dense)) - np.asarray(fb.surface("lower", dense))))
        t_c = (1.0 - w) * ta + w * tb
        s = 0.0 if abs(tb - ta) < 1e-15 else (t_c - ta) / (tb - ta)
        du, dl = lerp(s, dense)
        peak = float(np.max(du - dl))
        scale = t_c / peak if peak > 0.0 else 1.0
        x_up, yu, x_lo, yl = profile(s)
        camber, thick = 0.5 * (yu + yl), yu - yl
        upper, lower = camber + 0.5 * thick * scale, camber - 0.5 * thick * scale
    else:
        # auto, and the parents differ about the 60 % circle test
        te_w = _smoothstep(w) if _near_circle(fa) != _near_circle(fb) else w
        x_up, upper, x_lo, lower = profile(te_w)
    gap_a = abs(float(np.asarray(fa.surface("upper", 1.0)) - np.asarray(fa.surface("lower", 1.0))))
    gap_b = abs(float(np.asarray(fb.surface("upper", 1.0)) - np.asarray(fb.surface("lower", 1.0))))
    gap = (1.0 - te_w) * gap_a + te_w * gap_b
    mid = 0.5 * (float(upper[-1]) + float(lower[-1]))
    upper[-1] = mid + 0.5 * gap
    lower[-1] = mid - 0.5 * gap
    return x_up, upper, x_lo, lower


def _morph_surfaces(fa, fb, w: float, x: np.ndarray, rule: str = "auto") -> tuple[np.ndarray, np.ndarray]:
    """:func:`_morph_sides` as y on the chord grid ``x``: ``(upper, lower)``.

    Where a blended side's samples are not at ``x`` (a parent's nose turns back,
    BG-184), each x takes the outermost crossing, as ``Airfoil.surface`` does.
    """
    x = np.asarray(x, float)
    x_up, upper, x_lo, lower = _morph_sides(fa, fb, w, x, rule)
    return side_on_grid(x_up, upper, x, 1.0), side_on_grid(x_lo, lower, x, -1.0)


#: Blend parameters sampled to invert a bay's peak ``t/c`` where the rule is not
#: linear in it (smoothstep and linear bays): the inverse is linear between
#: samples, then refined by bisection to this many halvings.
_THICKNESS_SAMPLES = 129
_THICKNESS_BISECTIONS = 30


def _relative_thickness_law(value):
    """``relative_thickness`` as ``f(z)``: a callable as given, a table through a PCHIP."""
    if value is None or callable(value):
        return value
    from implicit_geometry_kernel.structure import PchipLaw

    if not isinstance(value, (tuple, list)) or len(value) != 2:
        raise ValueError("relative_thickness must be a callable or a (z, values) pair")
    z = np.asarray(value[0], float).reshape(-1)
    v = np.asarray(value[1], float).reshape(-1)
    if z.size < 2 or v.size != z.size or np.any(np.diff(z) <= 0.0):
        raise ValueError("relative_thickness needs strictly increasing z and one value per z")
    if np.any(v <= 0.0):
        raise ValueError("relative_thickness values are t/c, so must be positive")
    return _LawLookup(PchipLaw(z.tolist(), v.tolist(), name="relative_thickness", sampling="flag"))


def _bay_rule(fa, fb, rule: str) -> str:
    """The bay rule ``_morph_surfaces`` applies to these parents: thickness, smoothstep or linear."""
    if rule == "thickness" or (rule == "auto" and not (_near_circle(fa) or _near_circle(fb))):
        return "thickness"
    if rule == "smoothstep" or (rule == "auto" and _near_circle(fa) != _near_circle(fb)):
        return "smoothstep"
    return "linear"


def _peak_thickness(fa, fb, s: np.ndarray, dense: np.ndarray) -> np.ndarray:
    ua, la = np.asarray(fa.surface("upper", dense), float), np.asarray(fa.surface("lower", dense), float)
    ub, lb = np.asarray(fb.surface("upper", dense), float), np.asarray(fb.surface("lower", dense), float)
    s = np.asarray(s, float)[:, None]
    return np.max((1.0 - s) * (ua - la) + s * (ub - lb), axis=1)


def thickness_blend_weights(fa, fb, fraction, rule: str = "auto") -> np.ndarray:
    """Bay weights whose morph has peak ``t/c = (1 - f) t_a + f t_b`` (R3.21).

    ``fraction`` ``f`` is how far the section's thickness has gone from station
    ``a``'s aerofoil to station ``b``'s, in ``[0, 1]``. The thickness rule sets
    the peak ``t/c`` linearly in its weight, so the weight is ``f``. A smoothstep or
    linear bay blends the surfaces, whose peak is the maximum over ``x`` of
    functions linear in the blend parameter ``s``: it is inverted on samples of
    ``s`` along its monotone envelope and refined by bisection, then a smoothstep
    bay's weight is the smoothstep's inverse of ``s``.

    Parameters
    ----------
    fa, fb : Airfoil
        The bay's parent aerofoils.
    fraction : array_like
        Thickness fractions, clipped to ``[0, 1]``.
    rule : str
        The loft's ``airfoil_morph`` (not ``"pchip"``).

    Returns
    -------
    numpy.ndarray
        One weight in ``[0, 1]`` per fraction.
    """
    f = np.clip(np.asarray(fraction, float).reshape(-1), 0.0, 1.0)
    kind = _bay_rule(fa, fb, rule)
    if kind == "thickness":
        return f
    dense = np.linspace(0.0, 1.0, 401)  # the grid Airfoil.max_thickness uses
    ss = np.linspace(0.0, 1.0, _THICKNESS_SAMPLES)
    peak = _peak_thickness(fa, fb, ss, dense)
    ta, tb = float(peak[0]), float(peak[-1])
    if abs(tb - ta) <= DEFAULT_TOLERANCES.parameter:
        s = f
    else:
        target = ta + f * (tb - ta)
        # the monotone envelope from a to b: the first parameter reaching each value
        env = np.minimum.accumulate(peak) if tb < ta else np.maximum.accumulate(peak)
        sign = 1.0 if tb > ta else -1.0
        s = np.interp(sign * target, sign * env, ss)
        lo = ss[np.clip(np.searchsorted(sign * env, sign * target, side="left") - 1, 0, len(ss) - 1)]
        hi = ss[np.clip(np.searchsorted(sign * env, sign * target, side="left"), 0, len(ss) - 1)]
        lo, hi = np.minimum(lo, s), np.maximum(hi, s)
        for _ in range(_THICKNESS_BISECTIONS):
            mid = 0.5 * (lo + hi)
            below = sign * _peak_thickness(fa, fb, mid, dense) < sign * target
            lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
        s = np.where((f <= 0.0) | (f >= 1.0), f, 0.5 * (lo + hi))
    if kind == "smoothstep":
        # inverse of 3 w^2 - 2 w^3 on [0, 1]
        return np.clip(0.5 - np.sin(np.arcsin(np.clip(1.0 - 2.0 * s, -1.0, 1.0)) / 3.0), 0.0, 1.0)
    return s


def _morph_sides_many(fa, fb, w: np.ndarray, x: np.ndarray, rule: str = "auto"
                      ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """``_morph_sides`` for a weight vector: ``(x_upper, upper, x_lower, lower)``, each
    ``(len(w), len(x))``. Parents are sampled once per bay."""
    w = np.clip(np.asarray(w, float), 0.0, 1.0)
    x = np.asarray(x, float)
    if rule not in _MORPH_RULES:
        raise ValueError(f"airfoil_morph must be one of {', '.join(_MORPH_RULES)}; got {rule!r}")
    xua, ua = _side_xy(fa, "upper", x)
    xla, la = _side_xy(fa, "lower", x)
    xub, ub = _side_xy(fb, "upper", x)
    xlb, lb = _side_xy(fb, "lower", x)
    shape = (len(w), len(x))
    upper = np.broadcast_to(ua, shape).copy()
    lower = np.broadcast_to(la, shape).copy()
    x_up = np.broadcast_to(xua, shape).copy()
    x_lo = np.broadcast_to(xla, shape).copy()
    end_a = w <= 1e-15
    end_b = w >= 1.0 - 1e-15
    live = ~end_a & ~end_b
    if np.any(end_b):
        upper[end_b] = ub
        lower[end_b] = lb
        x_up[end_b] = xub
        x_lo[end_b] = xlb
    if not np.any(live):
        return x_up, upper, x_lo, lower
    wl = w[live]

    def blend(s: np.ndarray, xs_u_a, xs_u_b, xs_l_a, xs_l_b) -> tuple[np.ndarray, np.ndarray]:
        s = s[:, None]
        return (1.0 - s) * xs_u_a + s * xs_u_b, (1.0 - s) * xs_l_a + s * xs_l_b

    def along(s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return _mix(s[:, None], xua, xub), _mix(s[:, None], xla, xlb)

    neither = not (_near_circle(fa) or _near_circle(fb))
    circle_diff = _near_circle(fa) != _near_circle(fb)
    by_thickness = rule == "thickness" or (rule == "auto" and neither)
    te_w = wl  # the weight the trailing-edge gap follows: the rule's own (BG-057)
    if by_thickness:
        dense = np.linspace(0.0, 1.0, 401)
        dua = np.asarray(fa.surface("upper", dense), float)
        dla = np.asarray(fa.surface("lower", dense), float)
        dub = np.asarray(fb.surface("upper", dense), float)
        dlb = np.asarray(fb.surface("lower", dense), float)
        ta = float(np.max(dua - dla))
        tb = float(np.max(dub - dlb))
        t_c = (1.0 - wl) * ta + wl * tb
        s = np.zeros_like(wl) if abs(tb - ta) < 1e-15 else (t_c - ta) / (tb - ta)
        du, dl = blend(s, dua, dub, dla, dlb)
        peak = np.max(du - dl, axis=1)
        scale = np.divide(t_c, peak, out=np.ones_like(t_c), where=peak > 0.0)
        yu, yl = blend(s, ua, ub, la, lb)
        xu_l, xl_l = along(s)
        camber = 0.5 * (yu + yl)
        thick = yu - yl
        yu = camber + 0.5 * thick * scale[:, None]
        yl = camber - 0.5 * thick * scale[:, None]
    elif rule == "smoothstep" or (rule == "auto" and circle_diff):
        te_w = _smoothstep_many(wl)
        yu, yl = blend(te_w, ua, ub, la, lb)
        xu_l, xl_l = along(te_w)
    else:
        yu, yl = blend(wl, ua, ub, la, lb)
        xu_l, xl_l = along(wl)
    gap_a = abs(float(np.asarray(fa.surface("upper", 1.0)) - np.asarray(fa.surface("lower", 1.0))))
    gap_b = abs(float(np.asarray(fb.surface("upper", 1.0)) - np.asarray(fb.surface("lower", 1.0))))
    gap = (1.0 - te_w) * gap_a + te_w * gap_b
    mid = 0.5 * (yu[:, -1] + yl[:, -1])
    yu[:, -1] = mid + 0.5 * gap
    yl[:, -1] = mid - 0.5 * gap
    upper[live] = yu
    lower[live] = yl
    x_up[live] = xu_l
    x_lo[live] = xl_l
    return x_up, upper, x_lo, lower


def _morph_surfaces_many(fa, fb, w: np.ndarray, x: np.ndarray, rule: str = "auto"
                         ) -> tuple[np.ndarray, np.ndarray]:
    """``_morph_surfaces`` for a weight vector: y on the chord grid. Parents are sampled once per bay."""
    x = np.asarray(x, float)
    x_up, upper, x_lo, lower = _morph_sides_many(fa, fb, w, x, rule)
    return side_on_grid_rows(x_up, upper, x, 1.0), side_on_grid_rows(x_lo, lower, x, -1.0)

def _match(polyline: np.ndarray, points: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    """Index of each of ``points`` among the vertices of ``polyline``."""
    P = np.asarray(polyline, float)
    out = []
    for p in np.asarray(points, float).reshape(-1, 2):
        d = np.linalg.norm(P - p, axis=1)
        k = int(np.argmin(d))
        if d[k] > tol * max(1.0, float(np.abs(P).max())):
            raise ValueError("a bond point is not a vertex of its strip")
        out.append(k)
    return np.array(out, dtype=int)


def _metre_rows(raw, name: str):
    """One float per web, or ``(a, b)`` pairs (two feet, or a cap window)."""
    if raw is None:
        return None
    if isinstance(raw, (int, float)) and not isinstance(raw, bool):
        return (float(raw),)
    rows: list[float | tuple[float, float]] = []
    for item in raw:
        if isinstance(item, (int, float)) and not isinstance(item, bool):
            rows.append(float(item))
        else:
            pair = tuple(float(v) for v in item)
            if len(pair) != 2:
                raise ValueError(f"{name} rows are a metre or an (a, b) pair")
            rows.append(pair)
    if not rows:
        raise ValueError(f"{name} is empty")
    if any(isinstance(r, tuple) for r in rows) and any(not isinstance(r, tuple) for r in rows):
        raise ValueError(f"{name} mixes metres and pairs")
    return tuple(rows)


def _metres_law(value, name: str, *, pairs: bool = False):
    """Constant metres or a callable ``f(z)``.

    Webs: a float per web, or nested ``(suction_m, pressure_m)`` pairs.
    Caps (``pairs=True``): each window is ``(x0, x1)`` metres from the pitch
    axis; a single ``(x0, x1)`` is one window. Span variation is a callable,
    because a two-number sequence is already one window or two webs.
    """
    if value is None:
        return None
    if callable(value):
        return value
    if pairs and isinstance(value, (tuple, list)) and len(value) == 2 and all(
        isinstance(v, (int, float)) and not isinstance(v, bool) for v in value
    ):
        value = (value,)
    frozen = _metre_rows(value, name)
    return _Constant(frozen)


def _is_frac_sequence(value) -> bool:
    try:
        vals = [float(v) for v in value]
    except (TypeError, ValueError):
        return False
    return bool(vals) and all(0.0 < v < 1.0 for v in vals)


def _with_web_fractions(spec, fractions):
    import dataclasses

    return dataclasses.replace(spec, web_chord_fracs=tuple(fractions))
