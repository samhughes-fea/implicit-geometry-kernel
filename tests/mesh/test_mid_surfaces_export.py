"""mesh.export.write_mid_surfaces writes the shell mesh itself, one group per region (#236)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.stations import TransverseMember
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.export import mid_surface_groups, write_mid_surfaces


@pytest.fixture(scope="module")
def mesh():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    geo = BladeGeometry(
        stations, "2D-F-LC-0R", 0.003, spar_cap_thickness=0.008, shear_web_thickness=0.002,
        web_positions=(0.18, 0.48), pitch_axis=0.3,
        transverse=(TransverseMember("rib_mid", 5.0, 0.012),),
    )
    return shell_mesh(geo, h=0.5)


def _obj_groups(text: str) -> dict[str, int]:
    out: dict[str, int] = {}
    current = None
    for line in text.splitlines():
        if line.startswith("g "):
            current = line[2:]
            out[current] = 0
        elif line.startswith("f "):
            out[current] += 1
    return out


def test_groups_hold_every_element_once_with_its_own_nodes(mesh):
    groups = mid_surface_groups(mesh)
    assert sorted(name for name, _v, _f in groups) == sorted(set(mesh.name))
    assert sum(len(faces) for _n, _v, faces in groups) == len(mesh.elements)
    for name, verts, faces in groups:
        ids = [i for i, n in enumerate(mesh.name) if n == name]
        for i, face in zip(ids, faces):
            assert np.array_equal(verts[list(face)], mesh.nodes[list(mesh.elements[i])])


def test_obj_keeps_quads_and_region_names(mesh, tmp_path: Path):
    text = Path(write_mid_surfaces(mesh, tmp_path / "mids.obj")).read_text(encoding="utf-8")
    groups = _obj_groups(text)
    assert set(groups) == set(mesh.name)
    assert sum(groups.values()) == len(mesh.elements)
    sides = [len(ln.split()) - 1 for ln in text.splitlines() if ln.startswith("f ")]
    assert sorted(sides) == sorted(len(e) for e in mesh.elements)
    assert any(name.startswith("tip_closure") for name in groups)
    assert any(name.startswith("rib_mid") for name in groups)


def test_stl_splits_quads_into_two_triangles(mesh, tmp_path: Path):
    text = Path(write_mid_surfaces(mesh, tmp_path / "mids.stl")).read_text(encoding="utf-8")
    assert text.count("endsolid ") == len(set(mesh.name))
    assert text.count("facet normal") == sum(len(e) - 2 for e in mesh.elements)


@pytest.mark.parametrize(
    ("members", "keep"),
    [
        (("rib_mid",), lambda name, part, surf: name.startswith("rib_mid:")),
        (("web",), lambda name, part, surf: surf == "web"),
        (("tip_closure",), lambda name, part, surf: surf == "tip_closure"),
        (("spar_cap_suction_surface",), lambda name, part, surf: name == "spar_cap_suction_surface"),
    ],
)
def test_members_filter_by_region_prefix_partition_or_surface(mesh, members, keep):
    want = {n for n, p, s in zip(mesh.name, mesh.partition, mesh.surface) if keep(n, p, s)}
    assert want
    got = {name for name, _v, _f in mid_surface_groups(mesh, members)}
    assert got == want


def test_unknown_suffix_raises(mesh, tmp_path: Path):
    with pytest.raises(ValueError, match="unknown suffix"):
        write_mid_surfaces(mesh, tmp_path / "mids.vtk")


def test_step_needs_cadquery_or_writes_one_shell_per_region(mesh, tmp_path: Path):
    from implicit_geometry_kernel.blade.cad import cadquery_available

    if not cadquery_available():
        with pytest.raises(ImportError, match="cadquery"):
            write_mid_surfaces(mesh, tmp_path / "mids.step")
        return
    path = Path(write_mid_surfaces(mesh, tmp_path / "mids.step", members=("rib_mid", "shear_web_0")))
    assert path.stat().st_size > 0
