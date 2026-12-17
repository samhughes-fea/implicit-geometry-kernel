"""High-order cut leaves of the area method (R7.23, plan RB12)."""

import numpy as np
import pytest

from implicit_geometry_kernel.integration import QuadtreeSpec, build_shared_quadtree
from implicit_geometry_kernel.integration.quadtree.quadrature import section_properties_from_quadtree
from implicit_geometry_kernel.integration.quadtree.saye import cut_leaf_moments

R, C = 0.25, (0.03, -0.02)


def _circle(p):
    p = np.asarray(p, float)
    return np.hypot(p[:, 0] - C[0], p[:, 1] - C[1]) - R


def _grid(lo, hi, h):
    e = np.arange(lo, hi + 0.5 * h, h)
    x0, y0 = np.meshgrid(e[:-1], e[:-1], indexing="ij")
    return np.c_[x0.ravel(), x0.ravel() + h, y0.ravel(), y0.ravel() + h]


def _circle_props(h, **kw):
    spec = QuadtreeSpec(-0.6, 0.6, -0.6, 0.6, max_depth=12, min_cell_size=h, refine_band=2 * h)
    mesh = build_shared_quadtree(spec, {"c": _circle})
    return section_properties_from_quadtree(mesh, mesh.phi_by_label, "c", sampler=_circle, **kw)


@pytest.mark.parametrize("q", [2, 3])
def test_a_circle_converges_at_order_2q(q):
    area, ixx = np.pi * R * R, np.pi * R**4 / 4
    hs = (0.04, 0.02, 0.01)
    err_a, err_i = [], []
    for h in hs:
        p = _circle_props(h, cut_rule="saye", order=q)
        err_a.append(abs(p["area"] / area - 1.0))
        err_i.append(abs(p["Ixx"] / ixx - 1.0))
    assert p["cx"] == pytest.approx(C[0], abs=1e-9) and p["cy"] == pytest.approx(C[1], abs=1e-9)
    for err in (err_a, err_i):
        slopes = np.diff(np.log(err)) / np.diff(np.log(hs))
        assert np.all(slopes > 2 * q - 0.5), slopes
    linear = _circle_props(0.01)
    assert err_a[-1] < 1e-4 * abs(linear["area"] / area - 1.0)  # far beyond the O(h^2) polygon rule


def test_order_four_reaches_round_off():
    p = _circle_props(0.01, cut_rule="saye", order=4)
    assert p["area"] == pytest.approx(np.pi * R * R, rel=1e-12)
    assert p["Ixx"] == pytest.approx(np.pi * R**4 / 4, rel=1e-12)


def test_a_field_that_is_not_a_distance_uses_its_own_lipschitz_constant():
    a, b = 0.3, 0.15

    def ellipse(p):
        p = np.asarray(p, float)
        return (p[:, 0] / a) ** 2 + (p[:, 1] / b) ** 2 - 1.0

    m = cut_leaf_moments(_grid(-0.4, 0.4, 0.01), ellipse, order=4, lipschitz=2 * 0.4 * np.sqrt(2) / b**2)
    assert m[0] == pytest.approx(np.pi * a * b, rel=1e-12)
    assert m[3] == pytest.approx(np.pi * a**3 * b / 4, rel=1e-12)  # S_xx about the centre


def test_a_hole_is_cut_out():
    def annulus(p):
        r = np.hypot(np.asarray(p)[:, 0], np.asarray(p)[:, 1])
        return np.maximum(r - 0.3, 0.1 - r)

    m = cut_leaf_moments(_grid(-0.4, 0.4, 0.01), annulus, order=4)
    assert m[0] == pytest.approx(np.pi * (0.3**2 - 0.1**2), rel=1e-12)
    assert m[4] == pytest.approx(np.pi * (0.3**4 - 0.1**4) / 4, rel=1e-12)
    assert abs(m[5]) < 1e-15


def test_a_boundary_between_two_outside_corners_is_integrated():
    """A cap of a circle through one edge of a leaf whose corners are all outside (R7.11 misses it)."""
    def disc(p):
        p = np.asarray(p, float)
        return np.hypot(p[:, 0] - 0.5, p[:, 1] + 0.95) - 1.0  # crosses y = 0 between x = 0.32 and 0.68

    leaf = np.array([[0.0, 1.0, 0.0, 1.0]])
    corners = disc(np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]))
    assert np.all(corners > 0.0)
    cap = 1.0**2 * np.arccos(0.95) - 0.95 * np.sqrt(1.0 - 0.95**2)
    assert cut_leaf_moments(leaf, disc, order=6)[0] == pytest.approx(cap, rel=1e-6)  # R7.15: one leaf, smooth cap


def test_bad_arguments_are_refused():
    with pytest.raises(ValueError, match="order"):
        cut_leaf_moments(_grid(0, 1, 0.5), _circle, order=1)
    with pytest.raises(ValueError, match="lipschitz"):
        cut_leaf_moments(_grid(0, 1, 0.5), _circle, lipschitz=0.0)
    spec = QuadtreeSpec(-0.6, 0.6, -0.6, 0.6, max_depth=6, min_cell_size=0.05, refine_band=0.1)
    mesh = build_shared_quadtree(spec, {"c": _circle})
    with pytest.raises(ValueError, match="sampler"):
        section_properties_from_quadtree(mesh, mesh.phi_by_label, "c", cut_rule="saye")
    with pytest.raises(ValueError, match="cut_rule"):
        section_properties_from_quadtree(mesh, mesh.phi_by_label, "c", sampler=_circle, cut_rule="cubic")


def test_the_area_method_meets_the_boundary_method_on_a_section():
    """2D-F NACA 2412: with high-order cut leaves the quadtree agrees with the exact polygon sums
    (the hybrid backend) about a thousand times closer than with the linear rule."""
    import dataclasses

    from implicit_geometry_kernel.catalogue import resolve_system_type
    from implicit_geometry_kernel.sdf.shapes.airfoil import AirfoilSDF
    from implicit_geometry_kernel.section.assembly import build_section_view
    from implicit_geometry_kernel.section.boundary.labels import is_constructive_label
    from implicit_geometry_kernel.section.properties.backend import quadtree_spec_for_airfoil
    from implicit_geometry_kernel.section.properties.compute import compute_section_properties

    airfoil = AirfoilSDF.from_naca("2412", n_points=120, chord=1.0)
    section = build_section_view(airfoil, resolve_system_type("2D-F-LC-0R"), twist_angle_rad=0.0)
    spec = quadtree_spec_for_airfoil(airfoil, chord=1.0, max_depth=7, max_cells=150000)
    exact, _ = compute_section_properties(section, backend="hybrid", quadtree_spec=spec, airfoil_for_spec=airfoil)
    linear, _ = compute_section_properties(section, backend="quadtree", quadtree_spec=spec, airfoil_for_spec=airfoil)
    high, meta = compute_section_properties(section, backend="quadtree", airfoil_for_spec=airfoil,
                                            quadtree_spec=dataclasses.replace(spec, cut_rule="saye", cut_order=3))
    assert meta["quadtree_spec"]["cut_rule"] == "saye"
    worst_high = worst_linear = 0.0
    for key, ref in exact.items():
        if not is_constructive_label(key) or ref["area"] < 1e-5:
            continue
        for q in ("area", "Ixx", "Iyy"):
            err_high = abs(high[key][q] / ref[q] - 1.0)
            worst_high = max(worst_high, err_high)
            worst_linear = max(worst_linear, abs(linear[key][q] / ref[q] - 1.0))
    assert worst_high < 1e-4  # R7.15: polygon corners keep it from round-off
    assert worst_high < 0.01 * worst_linear
