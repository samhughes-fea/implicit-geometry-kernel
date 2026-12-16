"""Objectivity of the surface tensors (plan RB8, decision 0048).

Curvatures, forms and areas must not depend on where the blade sits or how a
partition is parametrised: a rigid motion leaves every scalar and parametric
tensor unchanged and rotates every vector with the body; an increasing change
of ``t`` leaves the curvatures and the normal unchanged; reversing ``t`` flips
the normal, so ``H`` and the principal curvatures change sign and ``K`` does not.

A pointwise Gauss or Codazzi-Mainardi residual is not tested: built from one
set of derivatives of ``x`` the third derivatives cancel and both equations
hold identically, so the integral check
:meth:`~implicit_geometry_kernel.blade.PartitionPatch.gauss_bonnet` (which has
boundary terms) stays the consistency test of the patch derivatives.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import PartitionPatch
from implicit_geometry_kernel.blade.patch import surface_tensors

SKIN_LE = "skin_suction_surface:leading_edge"
KEYS = ("x", "x_t", "x_z", "x_tt", "x_tz", "x_zz")


def _torus(u, v, big=3.0, small=1.0):
    """Exact derivatives of the torus ``((R + r cos u) cos v, (R + r cos u) sin v, r sin u)`` and its ``K``."""
    cu, su, cv, sv = np.cos(u), np.sin(u), np.cos(v), np.sin(v)
    w = big + small * cu
    zero = np.zeros_like(u)
    d = {
        "x": np.stack([w * cv, w * sv, small * su], -1),
        "x_t": np.stack([-small * su * cv, -small * su * sv, small * cu], -1),
        "x_z": np.stack([-w * sv, w * cv, zero], -1),
        "x_tt": np.stack([-small * cu * cv, -small * cu * sv, -small * su], -1),
        "x_tz": np.stack([small * su * sv, -small * su * cv, zero], -1),
        "x_zz": np.stack([-w * cv, -w * sv, zero], -1),
    }
    return d, cu / (small * w), (big + 2.0 * small * cu) / (2.0 * small * w)


def _sheared_graph(u, v):
    """A surface with a non-orthogonal parametrisation (``F != 0``) and non-zero curvature."""
    h_u = 0.8 * u + 0.3 * v + 0.1 * np.cos(u) * v * v
    h_v = 0.3 * u + 0.6 * v * v + 0.2 * np.sin(u) * v
    h = 0.4 * u * u + 0.3 * u * v + 0.2 * v ** 3 + 0.1 * np.sin(u) * v * v
    zero, one = np.zeros_like(u), np.ones_like(u)
    return {
        "x": np.stack([u + 0.3 * v, v + 0.2 * u * u, h], -1),
        "x_t": np.stack([one, 0.4 * u, h_u], -1),
        "x_z": np.stack([0.3 * one, one, h_v], -1),
        "x_tt": np.stack([zero, 0.4 * one, 0.8 - 0.1 * np.sin(u) * v * v], -1),
        "x_tz": np.stack([zero, zero, 0.3 + 0.2 * np.cos(u) * v], -1),
        "x_zz": np.stack([zero, zero, 1.2 * v + 0.2 * np.sin(u)], -1),
    }


def _grid(n=7):
    u, v = np.meshgrid(np.linspace(-1.2, 1.3, n), np.linspace(-0.9, 1.1, n))
    return u.ravel(), v.ravel()


def _rotation():
    a = np.array([0.3, -1.1, 0.7])
    th = np.linalg.norm(a)
    k = np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]]) / th
    return np.eye(3) + np.sin(th) * k + (1.0 - np.cos(th)) * k @ k


def test_the_tensors_reproduce_the_torus_curvatures():
    u, v = _grid()
    d, k_exact, h_abs = _torus(u, v)
    st = surface_tensors(d, u, v)
    assert st.gaussian == pytest.approx(k_exact, abs=1e-13)
    assert np.abs(st.mean) == pytest.approx(h_abs, abs=1e-13)


def test_a_rigid_motion_changes_no_scalar_or_form_and_rotates_every_vector():
    u, v = _grid()
    d = _sheared_graph(u, v)
    q, shift = _rotation(), np.array([4.0, -2.5, 10.0])
    moved = {k: d[k] @ q.T + (shift if k == "x" else 0.0) for k in KEYS}
    a, b = surface_tensors(d, u, v), surface_tensors(moved, u, v)
    assert np.abs(a.gaussian).max() > 1e-2  # the check is not vacuous
    for name in ("first", "second", "shape", "k1", "k2", "mean", "gaussian", "area_element"):
        assert getattr(b, name) == pytest.approx(getattr(a, name), abs=1e-12), name
    for name in ("x_t", "x_z", "normal"):
        assert getattr(b, name) == pytest.approx(getattr(a, name) @ q.T, abs=1e-12), name
    for name in ("d1", "d2"):  # principal directions are defined up to sign
        dots = np.abs(np.einsum("ij,ij->i", getattr(b, name), getattr(a, name) @ q.T))
        assert dots == pytest.approx(1.0, abs=1e-9), name
    zeta = 0.05
    assert b.offset(zeta).gaussian == pytest.approx(a.offset(zeta).gaussian, abs=1e-12)


def test_an_increasing_change_of_t_leaves_the_curvatures_and_normal_unchanged():
    """``t = s + 0.2 s^2``: the forms change by the Jacobian, the curvatures and the normal do not."""
    s, v = _grid()
    u = s + 0.2 * s * s
    p1, p2 = 1.0 + 0.4 * s, 0.4
    d = _sheared_graph(u, v)
    re = {
        "x": d["x"], "x_z": d["x_z"], "x_zz": d["x_zz"],
        "x_t": d["x_t"] * p1[:, None],
        "x_tt": d["x_tt"] * (p1 * p1)[:, None] + d["x_t"] * p2,
        "x_tz": d["x_tz"] * p1[:, None],
    }
    a, b = surface_tensors(d, u, v), surface_tensors(re, s, v)
    for name in ("k1", "k2", "mean", "gaussian"):
        assert getattr(b, name) == pytest.approx(getattr(a, name), abs=1e-12), name
    assert b.normal == pytest.approx(a.normal, abs=1e-12)
    assert b.area_element == pytest.approx(a.area_element * p1, rel=1e-12)
    jac = np.zeros((s.size, 2, 2))
    jac[:, 0, 0], jac[:, 1, 1] = p1, 1.0
    assert b.first == pytest.approx(np.einsum("nji,njk,nkl->nil", jac, a.first, jac), abs=1e-12)


def test_reversing_t_flips_the_normal_and_the_sign_of_the_mean_curvature():
    s, v = _grid()
    d = _sheared_graph(-s, v)
    rev = dict(d, x_t=-d["x_t"], x_tz=-d["x_tz"])
    a, b = surface_tensors(d, -s, v), surface_tensors(rev, s, v)
    assert b.normal == pytest.approx(-a.normal, abs=1e-12)
    assert b.mean == pytest.approx(-a.mean, abs=1e-12)
    assert b.gaussian == pytest.approx(a.gaussian, abs=1e-12)
    assert b.k1 == pytest.approx(-a.k2, abs=1e-12) and b.k2 == pytest.approx(-a.k1, abs=1e-12)


def _untwisted(pitch_axis):
    """Constant chord and foil, no twist: the pitch axis then only translates the blade."""
    zs = np.linspace(0.0, 6.0, 31)
    stations = [Station(float(z), 1.0, Airfoil.naca4("0018"), twist=0.0, pitch_axis=pitch_axis)
                for z in zs]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=pitch_axis, span_interp="pchip")


def test_moving_the_pitch_axis_translates_the_patch_and_changes_no_tensor():
    zs = np.linspace(0.0, 6.0, 31)
    a = PartitionPatch(_untwisted(0.3), SKIN_LE, zs)
    b = PartitionPatch(_untwisted(0.45), SKIN_LE, zs)
    t, z = np.meshgrid(np.linspace(0.05, 0.95, 13), np.linspace(0.1, 5.9, 9))
    sa, sb = a.tensors(t, z), b.tensors(t, z)
    assert np.abs(sa.k2 - sa.k1).max() > 1.0
    shift = sb.x - sa.x
    assert shift == pytest.approx(np.broadcast_to(shift[0], shift.shape), abs=1e-12)
    for name in ("first", "second", "k1", "k2", "mean", "gaussian", "normal"):
        assert getattr(sb, name) == pytest.approx(getattr(sa, name), abs=1e-9), name
