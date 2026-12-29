"""Web anchor geometry helpers for MultiCellSection."""

from __future__ import annotations

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL
from implicit_geometry_kernel.contract import (
    InfeasibleSectionGeometry,
)

import numpy as np

from implicit_geometry_kernel.sdf import offset


def _default_y_search(airfoil_sdf, y_search=None):
    """Resolve a y-window wide enough for tip chords (see ``inner_y_at_x``)."""
    if y_search is not None:
        return tuple(y_search)
    verts = getattr(airfoil_sdf, "vertices", None)
    if verts is not None:
        v = np.asarray(verts, dtype=float)
        if v.ndim == 2 and v.shape[0] > 0 and v.shape[1] >= 2:
            ymin = float(v[:, 1].min())
            ymax = float(v[:, 1].max())
            # Tip chords are O(1e-2) thick; a fixed (-0.5, 0.5) window with
            # ~240 samples undersamples and falsely reports zero crossings.
            pad = max(0.05 * max(ymax - ymin, 1e-9), 0.01)
            return (ymin - pad, ymax + pad)
    return (-0.5, 0.5)


def _interp_crossing_1d(y_vals, phi_vals, idx, x_query, phi_inner, bisection_iters):
    y0, y1 = float(y_vals[idx]), float(y_vals[idx + 1])
    p0, p1 = float(phi_vals[idx]), float(phi_vals[idx + 1])
    if p0 == 0.0:
        return y0
    if p1 == 0.0:
        return y1
    if p0 * p1 < 0.0:
        for _ in range(int(bisection_iters)):
            ym = 0.5 * (y0 + y1)
            pm = float(phi_inner(np.array([x_query]), np.array([ym]))[0])
            if pm == 0.0:
                return ym
            if p0 * pm < 0.0:
                y1, p1 = ym, pm
            else:
                y0, p0 = ym, pm
    return y0 - p0 * (y1 - y0) / (p1 - p0) if p1 != p0 else y0


def inner_y_at_x(
    airfoil_sdf,
    skin_thickness,
    x_query,
    y_search=None,
    n_samples=240,
    *,
    phi_inner=None,
    bisection_iters=10,
):
    """Estimate the upper and lower inner-skin y-coordinates at a given x."""
    y_search = _default_y_search(airfoil_sdf, y_search)
    y_vals = np.linspace(y_search[0], y_search[1], int(n_samples))
    x_vals = np.full_like(y_vals, x_query)

    if phi_inner is None:
        phi_inner = offset(airfoil_sdf, -skin_thickness)
    phi_vals = phi_inner(x_vals, y_vals)

    crossings = np.where(np.diff(np.sign(phi_vals)))[0]

    if len(crossings) < 2:
        raise InfeasibleSectionGeometry(
            "Could not determine inner skin intercepts at "
            f"x={x_query:.6g} within y_search={tuple(y_search)}. "
            "Provide explicit web_y_coords or widen y_search."
        )

    y_crossings = sorted(
        [
            _interp_crossing_1d(y_vals, phi_vals, i, x_query, phi_inner, bisection_iters)
            for i in crossings
        ]
    )
    y_bot = y_crossings[0]
    y_top = y_crossings[-1]
    return y_top, y_bot


# Rows of the y grid evaluated exactly on the first pass; the rest are screened.
_SCREEN_STRIDE = 8


def _column_phi_grid(phi_inner, x_arr, y_vals, *, stride: int = _SCREEN_STRIDE):
    """φ on the ``(len(x_arr), len(y_vals))`` grid, exact wherever the caller reads a value.

    ``phi_inner`` is the inner-skin offset of a signed distance field, so it is
    1-Lipschitz: a sample ``|φ(y_c)|`` larger than ``|y - y_c|`` fixes the sign
    of ``φ(y)``. The grid is evaluated on every ``stride``-th row first; rows
    whose sign follows from a neighbouring coarse row get a bound with that sign
    (never zero), and only the rest are evaluated. Then every pair of rows that
    brackets a sign change is evaluated exactly, so the crossings and their
    linear interpolation are bit-identical to evaluating the whole grid, at a
    fraction of the cost (each point is evaluated independently).
    """
    n_x = int(x_arr.size)
    n_y = int(y_vals.size)

    def _eval(ix, iy):
        return np.asarray(phi_inner(x_arr[ix], y_vals[iy]), dtype=float)

    if n_x == 0 or n_y <= 2 * stride:
        X = np.repeat(x_arr[:, None], n_y, axis=1)
        Y = np.broadcast_to(y_vals[None, :], X.shape)
        return np.asarray(phi_inner(X.ravel(), Y.ravel()), dtype=float).reshape(X.shape)

    coarse = np.unique(np.r_[np.arange(0, n_y, stride), n_y - 1])
    phi = np.full((n_x, n_y), np.nan)
    exact = np.zeros((n_x, n_y), dtype=bool)
    ix, iy = np.meshgrid(np.arange(n_x), coarse, indexing="ij")
    phi[ix, iy] = _eval(ix.ravel(), iy.ravel()).reshape(ix.shape)
    exact[:, coarse] = True

    # Nearest coarse row below and above every row.
    pos = np.searchsorted(coarse, np.arange(n_y), side="right") - 1
    lo = coarse[np.clip(pos, 0, coarse.size - 1)]
    hi = coarse[np.clip(pos + 1, 0, coarse.size - 1)]
    p_lo = phi[:, lo]
    p_hi = phi[:, hi]
    d_lo = np.abs(y_vals - y_vals[lo])[None, :]
    d_hi = np.abs(y_vals[hi] - y_vals)[None, :]
    # Margin for rounding in φ and in the y grid (both far below any geometry scale).
    tol_lo = 1e-12 + 1e-9 * (np.abs(p_lo) + d_lo)
    tol_hi = 1e-12 + 1e-9 * (np.abs(p_hi) + d_hi)
    ok_lo = np.abs(p_lo) > d_lo + tol_lo
    ok_hi = np.abs(p_hi) > d_hi + tol_hi
    screened = ~exact & (ok_lo | ok_hi)
    bound = np.where(ok_lo, np.sign(p_lo) * (np.abs(p_lo) - d_lo), np.sign(p_hi) * (np.abs(p_hi) - d_hi))
    phi[screened] = bound[screened]

    todo = ~exact & ~screened
    if np.any(todo):
        ti, tj = np.nonzero(todo)
        phi[ti, tj] = _eval(ti, tj)
        exact[ti, tj] = True

    # Rows on either side of a sign change are read by the interpolation.
    change = np.diff(np.sign(phi), axis=1) != 0
    need = np.zeros_like(exact)
    need[:, :-1] |= change
    need[:, 1:] |= change
    need &= ~exact
    if np.any(need):
        ni, nj = np.nonzero(need)
        phi[ni, nj] = _eval(ni, nj)
    return phi


def inner_y_at_xs(
    airfoil_sdf,
    skin_thickness,
    x_queries,
    y_search=None,
    n_samples=240,
    *,
    phi_inner=None,
    bisection_iters=10,
    raise_on_miss: bool = False,
):
    """Batch :func:`inner_y_at_x` over many ``x`` with one shared φ grid eval.

    Returns a list of ``(y_top, y_bot)`` or ``None`` (when ``raise_on_miss`` is
    false and that column has fewer than two sign crossings).
    """
    xs = [float(x) for x in x_queries]
    if not xs:
        return []

    y_search = _default_y_search(airfoil_sdf, y_search)
    y_vals = np.linspace(y_search[0], y_search[1], int(n_samples))
    if phi_inner is None:
        phi_inner = offset(airfoil_sdf, -skin_thickness)

    # One (n_x, n_y) φ grid, evaluated exactly only near the zero level (R10).
    phi = _column_phi_grid(phi_inner, np.asarray(xs, dtype=float), y_vals)

    out: list[tuple[float, float] | None] = []
    for j, x_query in enumerate(xs):
        phi_vals = phi[j]
        crossings = np.where(np.diff(np.sign(phi_vals)))[0]
        if len(crossings) < 2:
            if raise_on_miss:
                raise InfeasibleSectionGeometry(
                    "Could not determine inner skin intercepts at "
                    f"x={x_query:.6g} within y_search={tuple(y_search)}. "
                    "Provide explicit web_y_coords or widen y_search."
                )
            out.append(None)
            continue
        y_crossings = sorted(
            [
                _interp_crossing_1d(
                    y_vals, phi_vals, i, x_query, phi_inner, bisection_iters
                )
                for i in crossings
            ]
        )
        out.append((float(y_crossings[-1]), float(y_crossings[0])))
    return out


def resolve_web_anchors(
    airfoil_sdf,
    skin_thickness,
    web_x_positions,
    y_search=None,
    *,
    phi_inner=None,
    min_web_gap_frac=0.02,
    min_cavity_depth_m: float = 0.0,
    allow_le_ward_migration: bool = False,
    return_dropped: bool = False,
):
    """Resolve ``(x, y_top, y_bot)`` for each web; drop those that do not fit.

    Near the tip / TE, local thickness can be smaller than the inner-skin offset
    (``skin_thickness/2``), so sampling yields zero SDF crossings and the web
    cannot be anchored there.

    ``allow_le_ward_migration`` selects what happens then:

    * ``False`` (default) — the web is **dropped**. Web chordwise positions are
      anchored spanwise, so a web that does not fit at its anchored station is
      one the section can no longer carry; sliding it forward would move the
      web centroid station to station, which is exactly what the anchored model
      exists to prevent.
    * ``True`` — legacy behaviour: walk the web LE-ward in up to 12 steps until
      intercepts exist, dropping it only if none are found. Retained because it
      is reachable for comparison, not because it is recommended.

    Webs closer together than ``min_web_gap_frac × chord`` collapse onto the
    previous one under either setting, rather than stacking duplicates.

    ``min_cavity_depth_m`` drops a web whose local cavity is too shallow to be
    worth anchoring, even where an intercept still exists. Having an intercept
    is a topological test, not a structural one: as the chord shrinks, an
    anchored web migrates aft in ``x/c`` into ever-shallower cavity, and on the
    made-up blade of ``tests/section/test_web_cavity_depth_drop.py`` one sits at
    0.86c in a 2.8 mm cavity while still probing two crossings. Family D then
    keys its cap height on that web — ``h_allow = 0.5 x depth`` — and reports a
    1.4 mm allowance against a 2 mm minimum gauge, so the section carries a web it cannot build a cap against.
    Defaults to ``0.0``, which is exactly the previous behaviour; callers that
    know their minimum gauge opt in.

    With ``return_dropped`` the result is ``(resolved, dropped)`` where
    ``dropped`` is a list of :class:`DroppedWeb` — callers that step the
    layout down need to know *which* webs went, not just how many.
    """
    from implicit_geometry_kernel.section.spec.results import (
        DroppedWeb,
    )

    xs_in = [float(x) for x in web_x_positions]
    if not xs_in:
        return ([], []) if return_dropped else []

    verts = getattr(airfoil_sdf, "vertices", None)
    xmin = xmax = None
    if verts is not None:
        v = np.asarray(verts, dtype=float)
        if v.ndim == 2 and v.shape[0] > 0 and v.shape[1] >= 2:
            xmin = float(v[:, 0].min())
            xmax = float(v[:, 0].max())
            if y_search is None:
                # Pad by the thickness, as the probe's own default does: a chord pad
                # coarsens the 240-sample grid and drops real shallow cavities (SG-038).
                y_search = _default_y_search(airfoil_sdf, None)

    chord = float(getattr(airfoil_sdf, "chord", 0.0) or 0.0)
    if chord <= 0.0 and xmin is not None and xmax is not None:
        chord = max(xmax - xmin, 1e-12)
    if chord <= 0.0:
        chord = 1.0
    min_gap = float(min_web_gap_frac) * chord
    min_depth = max(0.0, float(min_cavity_depth_m))
    x_le = xmin if xmin is not None else min(xs_in)
    x_floor = x_le + 0.05 * chord

    resolved = []  # type: ignore
    dropped: list[DroppedWeb] = []

    # Common path: no LE-ward walk — batch all intercept probes in one φ eval.
    if not allow_le_ward_migration:
        order = sorted(range(len(xs_in)), key=lambda i: xs_in[i])
        probes = inner_y_at_xs(
            airfoil_sdf,
            skin_thickness,
            [xs_in[i] for i in order],
            y_search=y_search,
            phi_inner=phi_inner,
            raise_on_miss=False,
        )
        for i, anchors_yb in zip(order, probes):
            x0 = xs_in[i]
            if anchors_yb is None:
                dropped.append(DroppedWeb(x_m=float(x0), reason="no_inner_skin_intercept", index=i))
                continue
            y_top, y_bot = anchors_yb
            if float(y_top) - float(y_bot) < min_depth:
                dropped.append(DroppedWeb(x_m=float(x0), reason="cavity_too_shallow", index=i))
                continue
            anchors = (float(x0), float(y_top), float(y_bot))
            if resolved and abs(anchors[0] - resolved[-1][0]) < min_gap:
                dropped.append(DroppedWeb(x_m=float(x0), reason="merged_into_previous_web", index=i))
                continue
            resolved.append(anchors)
        if return_dropped:
            return resolved, dropped
        return resolved

    for i in sorted(range(len(xs_in)), key=lambda j: xs_in[j]):
        x0 = xs_in[i]
        x_try = float(x0)
        anchors = None  # type: ignore
        n_steps = 12
        for step in range(n_steps + 1):
            try:
                y_top, y_bot = inner_y_at_x(
                    airfoil_sdf,
                    skin_thickness,
                    x_try,
                    y_search=y_search,
                    phi_inner=phi_inner,
                )
                anchors = (x_try, float(y_top), float(y_bot))
                break
            except ValueError as exc:
                # Pull LE-ward; last step forces near leading-edge floor.
                from implicit_geometry_kernel.provenance import emit_event
                emit_event("fallback", "section.assembly.web_layout", "the web foot did not resolve here; it is pulled toward the leading edge", error=str(exc))
                frac = (step + 1) / float(n_steps)
                x_try = float(x0) - frac * (float(x0) - x_floor)
                if x_try <= x_floor + _TOL.coincident:
                    x_try = x_floor
        if anchors is None:
            dropped.append(DroppedWeb(x_m=float(x0), reason="no_inner_skin_intercept", index=i))
            continue
        if anchors[1] - anchors[2] < min_depth:
            # Applied after the LE-ward walk, not during it: the walk exists to
            # find *an* intercept, and stopping it early at a shallow station
            # would drop webs this path is meant to rescue.
            dropped.append(DroppedWeb(x_m=float(x0), reason="cavity_too_shallow", index=i))
            continue
        if resolved and abs(anchors[0] - resolved[-1][0]) < min_gap:
            # Collapse onto previous web rather than stacking duplicates.
            dropped.append(DroppedWeb(x_m=float(x0), reason="merged_into_previous_web", index=i))
            continue
        resolved.append(anchors)

    if return_dropped:
        return resolved, dropped
    return resolved


def flapwise_web_sframe_inputs(
    x: float,
    y_top: float,
    y_bot: float,
    twist_angle: float,
    phi_inner_b,
    y_search_b,
):
    """Compute S-frame capsule endpoints for a flapwise web at twist."""
    cos_t = float(np.cos(float(twist_angle)))
    sin_t = float(np.sin(float(twist_angle)))
    mid_y_init = 0.5 * (y_top + y_bot)
    x_b_web = cos_t * x - sin_t * mid_y_init
    try:
        y_b_top, y_b_bot = inner_y_at_x(
            None,
            None,
            x_b_web,
            y_search=y_search_b,
            phi_inner=phi_inner_b,
        )
    except (ValueError, InfeasibleSectionGeometry) as exc:
        # Do not rotate stale S-frame IML anchors into B: under twist that lands
        # the web feet off the skin mid-surface by ~t_skin/2.
        # Callers that froze web_y at a thinner skin must re-resolve or step down.
        raise InfeasibleSectionGeometry(
            "flapwise web cannot re-anchor on the twisted inner skin at "
            f"x_B={x_b_web:.6g} (S-frame x={float(x):.6g}); frozen web_y "
            f"({float(y_top):.6g},{float(y_bot):.6g}) is not usable at this "
            f"skin gauge under twist. Re-resolve the station layout. ({exc})"
        ) from exc
    x_top_S = cos_t * x_b_web + sin_t * y_b_top
    y_top_S = -sin_t * x_b_web + cos_t * y_b_top
    x_bot_S = cos_t * x_b_web + sin_t * y_b_bot
    y_bot_S = -sin_t * x_b_web + cos_t * y_b_bot
    return x_top_S, y_top_S, x_bot_S, y_bot_S
