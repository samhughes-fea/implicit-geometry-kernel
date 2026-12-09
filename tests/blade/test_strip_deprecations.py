"""The strip-loft machinery warns in 0.9.10 and goes in 0.9.12 (#236)."""

from __future__ import annotations

import contextlib
import importlib

import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, rib_face_polygons


def _geo():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, spar_cap_thickness=0.008,
                         shear_web_thickness=0.002, web_positions=(0.18, 0.48), pitch_axis=0.3)


def test_blade_write_mid_surfaces_warns_once(tmp_path):
    geo = _geo()
    with pytest.warns(DeprecationWarning, match=r"BladeGeometry.write_mid_surfaces .*goes in 0.9.12") as rec:
        geo.write_mid_surfaces(tmp_path / "mids.obj", n_span=3, n_chord=8)
    assert len([w for w in rec if issubclass(w.category, DeprecationWarning)]) == 1


@pytest.mark.parametrize(
    ("module", "name"),
    [
        ("implicit_geometry_kernel.blade.topology.map_loft", "loft_mapped_strips"),
        ("implicit_geometry_kernel.blade.topology.map_loft", "align_event_polylines"),
        ("implicit_geometry_kernel.blade.loft.locked_loft", "resample_locked"),
        ("implicit_geometry_kernel.blade.loft.locked_loft", "shell_loft_zones"),
        ("implicit_geometry_kernel.blade.loft.locked_loft", "locked_mid_surface_patches"),
        ("implicit_geometry_kernel.blade.loft.locked_loft", "loft_signature"),
        ("implicit_geometry_kernel.blade.loft.locked_loft", "loftable_runs"),
        ("implicit_geometry_kernel.blade.topology.network", "station_network"),
        ("implicit_geometry_kernel.blade.topology.network", "station_network_from_meta"),
        ("implicit_geometry_kernel.blade.topology.network", "feature_table_from_walls"),
        ("implicit_geometry_kernel.blade.topology.template", "zone_region_graphs"),
        ("implicit_geometry_kernel.blade.topology.ribs", "ear_clip_ring"),
        ("implicit_geometry_kernel.blade.topology.ribs", "rib_cell_triangles_from_samples"),
        ("implicit_geometry_kernel.blade.topology.ribs", "rib_face_polygons"),
        ("implicit_geometry_kernel.blade.topology.ribs", "rib_face_triangles"),
        ("implicit_geometry_kernel.blade.topology.ribs", "tip_closure_polygons"),
        ("implicit_geometry_kernel.blade.oml", "write_mid_surfaces"),
    ],
)
def test_strip_function_warns_before_it_runs(module, name):
    fn = getattr(importlib.import_module(module), name)
    assert "goes in 0.9.12" in (fn.__doc__ or "").replace("Goes", "goes")
    with pytest.warns(DeprecationWarning, match=rf"{name} is deprecated.*goes in 0.9.12"):
        # called without arguments: the warning comes before the missing-argument error
        with contextlib.suppress(TypeError):
            fn()


@pytest.mark.parametrize(
    ("module", "name"),
    [
        ("implicit_geometry_kernel.blade.loft.locked_loft", "LockedLoftPlan"),
        ("implicit_geometry_kernel.blade.topology.network", "StationNetwork"),
        ("implicit_geometry_kernel.blade.topology.template", "ZonedShellTopology"),
    ],
)
def test_strip_class_warns_when_built(module, name):
    cls = getattr(importlib.import_module(module), name)
    with pytest.warns(DeprecationWarning, match=rf"{name} is deprecated.*goes in 0.9.12"):
        # built without fields: the warning comes before the missing-field error
        with contextlib.suppress(TypeError):
            cls()


def test_rib_face_polygons_root_export_warns():
    with pytest.warns(DeprecationWarning, match="rib_face_polygons is deprecated"):
        rib_face_polygons(_geo(), n_chord=8)
