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


# The section D renames (plan AF3) and the internal tier (plan AF4) of the public API
# review, deprecated in 0.9.15, left the public API in 0.9.18; MIGRATING names what
# replaces each.
REVIEW_NAMES = (
    ("implicit_geometry_kernel", "FeatureTable"),
    ("implicit_geometry_kernel", "FieldSample"),
    ("implicit_geometry_kernel", "GeometrySolver"),
    ("implicit_geometry_kernel", "LoftedPolygonSDF"),
    ("implicit_geometry_kernel", "NO_FEATURE"),
    ("implicit_geometry_kernel", "PriorityUnionNode"),
    ("implicit_geometry_kernel", "TagNode"),
    ("implicit_geometry_kernel", "wall_meta_from_cut"),
    ("implicit_geometry_kernel.blade", "FOOT_KINDS"),
    ("implicit_geometry_kernel.blade", "KINDS"),
    ("implicit_geometry_kernel.blade", "cap_chord_windows_from_windio_structure"),
    ("implicit_geometry_kernel.blade", "cap_window_table_from_windio_structure"),
    ("implicit_geometry_kernel.blade", "nd_arc_to_chord_frac"),
    ("implicit_geometry_kernel.blade", "place_station_keys"),
    ("implicit_geometry_kernel.blade", "refine_section_samples"),
    ("implicit_geometry_kernel.blade", "rib_cell_polygons_from_samples"),
    ("implicit_geometry_kernel.blade", "sample_region_polylines"),
    ("implicit_geometry_kernel.blade", "shared_loft_names"),
    ("implicit_geometry_kernel.blade", "web_position_table_from_windio_structure"),
    ("implicit_geometry_kernel.blade", "web_positions_fn_from_windio_structure"),
    ("implicit_geometry_kernel.blade", "web_positions_from_windio_structure"),
    ("implicit_geometry_kernel.blade", "web_span_windows_from_windio_structure"),
    ("implicit_geometry_kernel.blade", "windio_layer_extents"),
    ("implicit_geometry_kernel.blade.topology", "hold_te_blunt"),
    ("implicit_geometry_kernel.blade.topology", "te_blunt_eps"),
    ("implicit_geometry_kernel.blade.topology", "te_blunt_flags_for_cuts"),
    ("implicit_geometry_kernel.blade.topology", "te_blunt_of_cut"),
    ("implicit_geometry_kernel.blade.topology", "te_is_blunt"),
    ("implicit_geometry_kernel.extract", "classify_trailing_edge"),
    ("implicit_geometry_kernel.frames", "TWISTED_PITCH_AXIS_BLADE_FRAME"),
    ("implicit_geometry_kernel.frames", "ZERO_TWIST_CENTROID_AXIS_STATION_FRAME"),
    ("implicit_geometry_kernel.frames", "ZERO_TWIST_PITCH_AXIS_STATION_FRAME"),
    ("implicit_geometry_kernel.frames", "naca_to_twisted_pitch_axis_blade_frame"),
    ("implicit_geometry_kernel.frames", "naca_to_zero_twist_pitch_axis_station_frame"),
    ("implicit_geometry_kernel.frames", "rR_from_zL_scalars"),
    ("implicit_geometry_kernel.frames", "rotate_twisted_pitch_axis_blade_frame_to_zero_twist_pitch_axis_station_frame"),
    ("implicit_geometry_kernel.frames", "rotate_zero_twist_pitch_axis_station_frame_to_twisted_pitch_axis_blade_frame"),
    ("implicit_geometry_kernel.frames", "rotate_zero_twist_pitch_axis_station_frame_to_twisted_pitch_axis_blade_frame_swapped_order"),
    ("implicit_geometry_kernel.frames", "twisted_pitch_axis_blade_frame_to_naca"),
    ("implicit_geometry_kernel.frames", "zero_twist_pitch_axis_station_frame_to_naca"),
    ("implicit_geometry_kernel.integration", "QuadTreeSpec"),
    ("implicit_geometry_kernel.integration", "build_root_quadtree"),
    ("implicit_geometry_kernel.integration", "build_square_root_forest"),
    ("implicit_geometry_kernel.integration", "contour_from_quadtree_marching_squares"),
    ("implicit_geometry_kernel.integration", "summarize_quadtree"),
    ("implicit_geometry_kernel.mesh", "mesh_failures"),
    ("implicit_geometry_kernel.mesh", "off_root_open_edges"),
    ("implicit_geometry_kernel.mesh", "probe"),
    ("implicit_geometry_kernel.mesh", "trailing_face_failures"),
    ("implicit_geometry_kernel.mesh", "transition_band_failures"),
    ("implicit_geometry_kernel.plotting", "LOOP_STYLES"),
    ("implicit_geometry_kernel.plotting", "draw_cell_wall_loops_dashed"),
    ("implicit_geometry_kernel.plotting", "draw_cell_wall_loops_filled"),
    ("implicit_geometry_kernel.plotting", "draw_component_midlines"),
    ("implicit_geometry_kernel.sdf", "compile_expr"),
    ("implicit_geometry_kernel.sdf", "flapwise_aligned_web_angle"),
    ("implicit_geometry_kernel.sdf", "intersect_expr"),
)


@pytest.mark.parametrize(("module", "name"), REVIEW_NAMES)
def test_a_name_of_the_api_review_left_the_public_api(module, name):
    package = importlib.import_module(module)
    assert name not in package.__all__
    assert not hasattr(package, name)


def test_the_replacements_of_the_renamed_names_are_public():
    new = {
        "frames": ("chord_to_blade", "naca_to_S", "rotate_B_to_S", "rotate_S_to_B", "rotate_S_to_B_swapped_order",
                   "blade_to_chord", "S_to_naca", "r_over_R_from_z_over_L", "FRAME_ID_BY_LETTER"),
        "integration": ("QuadtreeSpec",),
        "mesh": ("probe_mesh",),
        "blade": ("CURVATURE_KINDS", "FOOT_BAND_KINDS", "layer_extents_from_windio", "trailing_edge_measures"),
    }
    for package, names in new.items():
        door = importlib.import_module(f"implicit_geometry_kernel.{package}")
        assert set(names) <= set(door.__all__), package


# The old names of the thin-wall integrals (plan row TW1, #462), deprecated in
# 0.9.16, went in 0.9.19; integration.thin_wall_integrals and ThinWallIntegrals
# replace them.
THIN_WALL_NAMES = (
    ("implicit_geometry_kernel", "geometric_integrals"),
    ("implicit_geometry_kernel", "GeometricIntegrals"),
    ("implicit_geometry_kernel.blade", "geometric_integrals"),
    ("implicit_geometry_kernel.blade", "GeometricIntegrals"),
    ("implicit_geometry_kernel.blade", "JetIntegrals"),
    ("implicit_geometry_kernel.integration", "thin_wall_tensors"),
    ("implicit_geometry_kernel.integration", "ThinWallTensors"),
)


@pytest.mark.parametrize(("module", "name"), THIN_WALL_NAMES)
def test_an_old_name_of_the_thin_wall_integrals_is_gone(module, name):
    package = importlib.import_module(module)
    assert name not in package.__all__
    assert not hasattr(package, name)


def test_the_centre_line_sums_module_is_gone():
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module("implicit_geometry_kernel.blade.geometric")
