"""Tests for shared section evaluation cache plumbing."""

import numpy as np
import pytest

from implicit_geometry_kernel.section.properties.eval_cache import SectionEvalCache
from implicit_geometry_kernel.sdf.nodes import Circle
from implicit_geometry_kernel.sdf.kernels.grid import SDFGrid
from implicit_geometry_kernel.section.properties.export import SectionPropertiesReport
from implicit_geometry_kernel.sdf.kernels.transforms import rotate_field


class _CountingSDF:
    def __init__(self):
        self.calls = 0

    def __call__(self, x, y):
        self.calls += 1
        return np.sqrt((x - 0.5) ** 2 + y**2) - 0.2


class _DummySection:
    def __init__(self, comps):
        self._comps = comps

    def __iter__(self):
        return iter(self._comps)

    def __getitem__(self, label):
        return self._comps[label]


def test_section_properties_report_reuses_eval_cache():
    grid = SDFGrid.from_bbox(-1.0, 1.0, -1.0, 1.0, nx=64, ny=48)
    sdf = _CountingSDF()
    section = _DummySection({"component": sdf})
    cache = SectionEvalCache()

    SectionPropertiesReport(section, grid, backend="grid", eval_cache=cache)
    first = sdf.calls
    SectionPropertiesReport(section, grid, backend="grid", eval_cache=cache)
    second = sdf.calls

    assert first >= 1
    assert second == first


def test_eval_cache_owner_twist_fast_path_matches_rotated_callable():
    grid = SDFGrid.from_bbox(-1.0, 1.0, -1.0, 1.0, nx=80, ny=60)
    base = _CountingSDF()
    angle = 0.31
    rotated = rotate_field(base, angle)

    class _Owner:
        twist_rad = angle
        components_unrotated = {"component": base}

    cache = SectionEvalCache()
    phi_cached = cache.get_or_eval_with_owner("component", rotated, grid, owner=_Owner())
    phi_direct = grid.eval(rotated)
    np.testing.assert_allclose(phi_cached, phi_direct, atol=1e-12, rtol=0.0)


def test_eval_cache_uses_ir_by_default():
    grid = SDFGrid.from_bbox(-1.0, 1.0, -1.0, 1.0, nx=70, ny=50)

    class _Comp:
        def __init__(self):
            self.expr = Circle(cx=0.1, cy=-0.1, r=0.35)
            self._expr = self.expr

        def __call__(self, x, y):
            return np.sqrt((x - 0.1) ** 2 + (y + 0.1) ** 2) - 0.35

    class _Owner:
        twist_rad = 0.0
        components = {"component": _Comp()}

    cache = SectionEvalCache()
    phi_cached = cache.get_or_eval_with_owner(
        "component", _Owner.components["component"], grid, owner=_Owner()
    )
    phi_ref = grid.eval(_Owner.components["component"])
    np.testing.assert_allclose(phi_cached, phi_ref, atol=1e-12, rtol=0.0)



def test_the_redistancing_option_is_refused_not_swallowed(monkeypatch):
    # BG-322: the re-distancing IGK_REDISTANCE turned on diverged (area 4x on this circle);
    # BG-321: under NumPy 1.x its np.asarray(copy=True) raised, was caught, and became an
    # event. The option is now an error under every NumPy, and no event stands in for it.
    from implicit_geometry_kernel.provenance import capture_events

    monkeypatch.setenv("IGK_REDISTANCE", "1")
    grid = SDFGrid.from_bbox(-1.0, 1.0, -1.0, 1.0, nx=64, ny=64)
    with capture_events() as events, pytest.raises(ValueError, match=r"IGK_REDISTANCE.*BG-322"):
        SectionEvalCache().get_or_eval("component", lambda x, y: np.hypot(x, y) - 0.5, grid)
    assert not [e for e in events if e.where == "section.properties.eval_cache"]


def test_the_redistancing_step_runs_on_every_supported_numpy():
    # BG-321: the copy is made the NumPy 1.x way too, so the line is right when a stable
    # scheme replaces this one
    from implicit_geometry_kernel.section.properties.eval_cache import _eikonal_redistance_2d

    phi = np.zeros((4, 4))
    out = _eikonal_redistance_2d(phi, 0.1, 0.1, n_iter=0)
    assert out is not phi and np.array_equal(out, phi)
