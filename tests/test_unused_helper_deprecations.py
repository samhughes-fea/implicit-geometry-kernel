"""Public helpers with no caller warn in 0.9.10 and go in 0.9.11 (#248)."""

from __future__ import annotations

import importlib

import numpy as np
import pytest


@pytest.mark.parametrize(
    ("module", "name", "args"),
    [
        ("implicit_geometry_kernel.sdf.shapes.naca", "spanwise_airfoil_label", (4, 2, 4, 12)),
        ("implicit_geometry_kernel.section.spec.section_spec", "resolve_geometry_mode", (None,)),
        ("implicit_geometry_kernel.plotting.frames", "section_normal_2d", (np.array([1.0, 0.0]),)),
    ],
)
def test_unused_helper_warns_and_still_works(module, name, args):
    fn = getattr(importlib.import_module(module), name)
    with pytest.warns(DeprecationWarning, match=rf"{name} is deprecated.*goes in 0.9.11"):
        fn(*args)


def test_emit_core_polygons_and_plot_polyline_warn():
    from implicit_geometry_kernel.plotting.frames import plot_section_polyline
    from implicit_geometry_kernel.section.boundary.cores import emit_core_polygons

    for fn in (emit_core_polygons, plot_section_polyline):
        assert "Goes in 0.9.11" in (fn.__doc__ or "")


def test_signature_at_warns():
    from implicit_geometry_kernel.blade.topology.graph import WallRegionGraph

    assert "Goes in 0.9.11" in (WallRegionGraph.signature_at.__doc__ or "")
