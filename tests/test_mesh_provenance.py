"""Mesh digest and provenance."""

import json
from dataclasses import replace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, __version__
from implicit_geometry_kernel.mesh import shell_mesh

# Some tests here run the ruled-strip mesher, deprecated in 0.9.7; remove or port
# them to the partition mesher when it goes in 0.9.9.
pytestmark = pytest.mark.filterwarnings("ignore:the ruled-strip shell mesher:DeprecationWarning")


@pytest.fixture(scope="module")
def mesh():
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, pitch_axis=0.3), Station(4.0, 0.7, foil, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                        shear_web_thickness=0.004, pitch_axis=0.3)
    return shell_mesh(geo, h=0.25)


def test_digest_is_stable_and_content_sensitive(mesh):
    d = mesh.digest()
    assert len(d) == 64 and d == mesh.digest()
    assert replace(mesh, nodes=np.round(np.array(mesh.nodes), 12)).digest() == d  # hashed after rounding
    moved = np.array(mesh.nodes)
    moved[0, 0] += 1e-6
    assert replace(mesh, nodes=moved).digest() != d
    th = np.array(mesh.thickness)
    th[0] *= 2.0
    assert replace(mesh, thickness=th).digest() != d


def test_provenance_is_json_ready(mesh):
    prov = mesh.provenance()
    assert prov["kernel_version"] == __version__
    assert prov["mesher"] == "partition"  # the default since 0.9.6
    assert prov["h"] == pytest.approx(0.25)
    assert prov["n_elements"] == len(mesh.elements)
    assert prov["digest"] == mesh.digest()
    json.dumps(prov)


def _geo(skin=0.004):
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, pitch_axis=0.3), Station(4.0, 0.7, foil, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", skin, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3)


def test_geometry_digest_identifies_the_blade_input(mesh):
    from implicit_geometry_kernel.blade.digest import geometry_digest

    zs = mesh.stations
    d = geometry_digest(_geo(), zs)
    assert len(d) == 64 and d == geometry_digest(_geo(), zs)  # same input, same digest
    assert geometry_digest(_geo(skin=0.005), zs) != d  # a thicker skin is another input
    assert geometry_digest(_geo(), zs[:-1]) != d  # other stations, other input
    assert mesh.geometry_digest == d
    assert mesh.provenance()["geometry_digest"] == d


def test_both_meshers_record_the_geometry_digest():
    geo = _geo()
    ruled = shell_mesh(geo, h=0.25, method="ruled")
    from implicit_geometry_kernel.blade.digest import geometry_digest

    assert ruled.geometry_digest == geometry_digest(geo, ruled.stations)


def test_every_export_carries_the_provenance(mesh, tmp_path):
    from implicit_geometry_kernel.mesh import write_vtk, write_vtu
    from implicit_geometry_kernel.mesh.tables import write_mesh_tables

    prov = json.loads(json.dumps(mesh.provenance()))
    write_vtk(mesh, tmp_path / "m.vtk")
    assert json.loads((tmp_path / "m.provenance.json").read_text(encoding="utf-8")) == prov
    write_mesh_tables(mesh, tmp_path / "tables")
    assert json.loads((tmp_path / "tables" / "provenance.json").read_text(encoding="utf-8")) == prov
    write_vtu(mesh, tmp_path / "m.vtu")
    assert prov["geometry_digest"] in (tmp_path / "m.vtu").read_text(encoding="utf-8")
