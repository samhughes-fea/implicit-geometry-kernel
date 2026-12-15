"""Names removed in a 0.9.x release stay gone.

Each removal is checked where its replacement is tested (the ruled-strip mesher
in ``test_shell_mesh.py``, the old pitch-axis names in ``test_loft.py`` and
``test_pitch_axis_names.py``, the old tip-closure form in ``test_tip_closure.py``);
this file holds the removals with no other home. Names removed before 0.9.0 are
not checked.
"""

from __future__ import annotations

import importlib

import pytest

import implicit_geometry_kernel.mesh as mesh

FLAT = ("shell_mesh", "vtk", "polygon", "polygon_voronoi", "delaunay", "_flat")


# The 0.9.2 flat ``mesh.*`` module paths, deprecated in 0.9.5, went in 0.9.6.
@pytest.mark.parametrize("old", FLAT)
def test_a_flat_module_path_no_longer_imports(old):
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module(f"implicit_geometry_kernel.mesh.{old}")


def test_the_shell_mesh_function_stays_on_the_package():
    assert callable(mesh.shell_mesh)
    assert mesh.shell_mesh is importlib.import_module("implicit_geometry_kernel.mesh.shell").shell_mesh


# The strip-loft machinery (#236) and the unused helpers (#248), deprecated in
# 0.9.10, went in 0.9.12; the shell mesh and mesh.write_mid_surfaces replace them.
STRIP_NAMES = (
    ("implicit_geometry_kernel", "rib_face_polygons"),
    ("implicit_geometry_kernel", "tip_closure_polygons"),
    ("implicit_geometry_kernel.blade", "loft_mapped_strips"),
    ("implicit_geometry_kernel.blade", "LockedLoftPlan"),
    ("implicit_geometry_kernel.blade", "resample_locked"),
    ("implicit_geometry_kernel.blade", "shell_loft_zones"),
    ("implicit_geometry_kernel.blade", "StationNetwork"),
    ("implicit_geometry_kernel.blade", "station_network"),
    ("implicit_geometry_kernel.blade", "station_network_from_meta"),
    ("implicit_geometry_kernel.blade", "ZonedShellTopology"),
    ("implicit_geometry_kernel.blade", "zone_region_graphs"),
    ("implicit_geometry_kernel.blade.loft.locked_loft", "locked_mid_surface_patches"),
    ("implicit_geometry_kernel.blade.loft.locked_loft", "loft_signature"),
    ("implicit_geometry_kernel.blade.loft.locked_loft", "loftable_runs"),
    ("implicit_geometry_kernel.blade.topology.network", "feature_table_from_walls"),
    ("implicit_geometry_kernel.blade.topology.ribs", "ear_clip_ring"),
    ("implicit_geometry_kernel.blade.topology.ribs", "rib_cell_triangles_from_samples"),
    ("implicit_geometry_kernel.blade.topology.ribs", "rib_face_triangles"),
    ("implicit_geometry_kernel.blade.oml", "write_mid_surfaces"),
    ("implicit_geometry_kernel.sdf.shapes.naca", "spanwise_airfoil_label"),
    ("implicit_geometry_kernel.section.boundary.cores", "emit_core_polygons"),
    ("implicit_geometry_kernel.section.spec.section_spec", "resolve_geometry_mode"),
    ("implicit_geometry_kernel.plotting.frames", "plot_section_polyline"),
    ("implicit_geometry_kernel.plotting.frames", "section_normal_2d"),
)


@pytest.mark.parametrize(("module", "name"), STRIP_NAMES)
def test_a_strip_loft_name_is_gone(module, name):
    assert not hasattr(importlib.import_module(module), name)


def test_the_strip_loft_module_and_methods_are_gone():
    from implicit_geometry_kernel import BladeGeometry
    from implicit_geometry_kernel.blade import WallRegionGraph

    with pytest.raises(ModuleNotFoundError):
        importlib.import_module("implicit_geometry_kernel.blade.topology.map_loft")
    assert not hasattr(BladeGeometry, "write_mid_surfaces")
    assert not hasattr(WallRegionGraph, "signature_at")
    assert callable(mesh.write_mid_surfaces)


# The builder's normal cut and the cut layer report, deprecated in 0.9.13 (#314), went
# in 0.9.14 (plan CR17): blade.probe(field, s, plane="normal") and
# SectionJet.layer_assignment replace them.
def test_the_builder_section_paths_are_gone():
    from implicit_geometry_kernel import BladeGeometry

    blade = importlib.import_module("implicit_geometry_kernel.blade")
    for name in ("section_normal_at", "cut_layer_assignment"):
        assert not hasattr(blade, name)
    assert not hasattr(importlib.import_module("implicit_geometry_kernel.blade.normal_cut"), "section_normal_at")
    assert not hasattr(importlib.import_module("implicit_geometry_kernel.blade.cut_layers"), "cut_layer_assignment")
    assert not hasattr(BladeGeometry, "section_normal_at")
