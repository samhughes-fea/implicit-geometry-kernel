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
