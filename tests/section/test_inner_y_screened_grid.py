"""The screened φ grid of ``inner_y_at_xs`` gives the same crossings as the full grid."""

from __future__ import annotations

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil
from implicit_geometry_kernel.sdf.kernels.csg import offset
from implicit_geometry_kernel.sdf.kernels.primitives import sdf_polygon
from implicit_geometry_kernel.sdf.kernels.transforms import rotate_field
from implicit_geometry_kernel.section.assembly.web_layout import _column_phi_grid, inner_y_at_xs


def _full(phi, xs, ys):
    X = np.repeat(xs[:, None], ys.size, axis=1)
    Y = np.broadcast_to(ys[None, :], X.shape)
    return np.asarray(phi(X.ravel(), Y.ravel()), float).reshape(X.shape)


@pytest.mark.parametrize("code,twist", [("0018", 0.0), ("2418", 0.3), ("4412", -0.2)])
def test_screened_grid_matches_full_grid_where_read(code, twist):
    verts = np.asarray(Airfoil.naca4(code).contour_points(), float)
    phi = rotate_field(offset(lambda x, y: sdf_polygon(x, y, verts), -0.004), twist, 0.3, 0.0)
    xs = np.linspace(-0.1, 1.1, 97)
    ys = np.linspace(-0.6, 0.6, 240)
    full = _full(phi, xs, ys)
    fast = _column_phi_grid(phi, xs, ys)
    np.testing.assert_array_equal(np.sign(fast), np.sign(full))
    change = np.diff(np.sign(full), axis=1) != 0
    read = np.zeros_like(change, shape=full.shape)
    read[:, :-1] |= change
    read[:, 1:] |= change
    np.testing.assert_array_equal(fast[read], full[read])


def test_inner_y_at_xs_unchanged_by_screening(monkeypatch):
    import implicit_geometry_kernel.section.assembly.web_layout as wl

    verts = np.asarray(Airfoil.naca4("2418").contour_points(), float)
    sdf = lambda x, y: sdf_polygon(x, y, verts)  # noqa: E731
    xs = np.linspace(0.05, 0.95, 41)
    fast = inner_y_at_xs(sdf, 0.003, xs, y_search=(-0.2, 0.2), bisection_iters=0)
    monkeypatch.setattr(wl, "_SCREEN_STRIDE", 10**6)
    monkeypatch.setattr(wl._column_phi_grid, "__kwdefaults__", {"stride": 10**6})
    full = inner_y_at_xs(sdf, 0.003, xs, y_search=(-0.2, 0.2), bisection_iters=0)
    assert fast == full
