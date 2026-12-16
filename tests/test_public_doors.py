"""Deep imports downstream packages used have a public door (plan AF2, rule 22)."""

import importlib

import pytest

DOORS = [
    ("blade", "section_arc_map", "blade.windio_arc"),
    ("blade", "cap_layer_sides_from_windio_structure", "blade.windio_arc"),
    ("blade", "cap_side_series_from_windio_structure", "blade.windio_arc"),
    ("blade", "cap_side_windows_fn_from_windio_structure", "blade.windio_arc"),
    ("blade", "web_feet_fn_from_windio_structure", "blade.windio_arc"),
    ("blade", "web_feet_series_from_windio_structure", "blade.windio_arc"),
    ("blade", "read_windio_document", "blade.windio_blade"),
    ("blade", "chord_fraction_from_pitch", "blade.concepts.web_anchoring"),
    ("blade", "PartitionPatch", "blade.patch"),
    ("mesh", "reference_frames", "mesh.shell.frames"),
    ("mesh", "ReferenceFrames", "mesh.shell.frames"),
    ("mesh", "chord_directions", "mesh.shell.frames"),
    ("mesh", "element_curvature", "mesh.shell.fields"),
    ("mesh", "assign_sub_partitions", "mesh.shell.fields"),
    ("mesh", "orient_shell_elements", "mesh.shell.orient"),
    ("mesh", "read_vtu_arrays", "mesh.export"),
    ("section", "CapPlacementRule", "section.layout.cap_placement"),
    ("section", "SectionLayout", "section.layout.section_layout"),
]


@pytest.mark.parametrize(("package", "name", "home"), DOORS)
def test_door_is_the_deep_name(package, name, home):
    door = importlib.import_module(f"implicit_geometry_kernel.{package}")
    deep = importlib.import_module(f"implicit_geometry_kernel.{home}")
    assert name in door.__all__
    assert getattr(door, name) is getattr(deep, name)
