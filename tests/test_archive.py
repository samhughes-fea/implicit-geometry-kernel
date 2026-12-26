"""Results round-trip through the versioned archive (decision 0047, U8)."""

import json
import zipfile

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, write_windio
from implicit_geometry_kernel.archive import ARCHIVE_SCHEMA, ArchiveError, load, recipe_digest, save
from implicit_geometry_kernel.blade import probe
from implicit_geometry_kernel.blade.digest import geometry_digest
from implicit_geometry_kernel.blade.field import BladeField
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.blade import blade_from_windio


def _geo(skin=0.004, **kw):
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, foil, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-2R", skin, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3, **kw)


@pytest.fixture(scope="module")
def saved(tmp_path_factory):
    geo = _geo()
    fld = BladeField(geo)
    mesh = shell_mesh(geo, h=0.25)
    jets = [probe(fld, 1.3), probe(fld, 2.0, plane="normal")]
    path = tmp_path_factory.mktemp("arc") / "blade.igk"
    save(path, field=fld, mesh=mesh, jets=jets, fields={"node_value": np.arange(len(mesh.nodes), dtype=float)},
         notes="round trip")
    return path, geo, fld, mesh, jets


def test_archive_is_a_zip_with_a_versioned_manifest(saved):
    path = saved[0]
    with zipfile.ZipFile(path) as zf:
        manifest = json.loads(zf.read("manifest.json"))
        assert all(n == "manifest.json" or (n.startswith("arrays/") and n.endswith(".npy")) for n in zf.namelist())
    assert manifest["format"] == "igk.archive" and manifest["schema"] == ARCHIVE_SCHEMA
    assert manifest["provenance"]["product"] == "archive"
    assert set(manifest["digests"]) == {"blade_recipe", "blade_geometry", "mesh"}


def test_blade_mesh_field_and_fields_round_trip(saved):
    path, geo, fld, mesh, _ = saved
    arc = load(path)
    zs = tuple(float(s.z) for s in geo.stations)
    assert geometry_digest(arc.blade, zs) == geometry_digest(geo, zs)
    assert recipe_digest(arc.blade) == recipe_digest(geo)
    assert arc.mesh.digest() == mesh.digest()
    assert arc.mesh.provenance()["created"] == mesh.provenance()["created"]  # the build record is kept
    np.testing.assert_array_equal(arc.mesh.element_quality, mesh.element_quality)
    np.testing.assert_array_equal(arc.mesh.node_arc, mesh.node_arc)
    assert arc.field.stations == fld.stations
    np.testing.assert_array_equal(arc.fields["node_value"], np.arange(len(mesh.nodes), dtype=float))
    assert arc.notes == "round trip"


def test_jets_round_trip_as_data_and_reprobe_to_the_same_numbers(saved):
    path, _, _, _, jets = saved
    arc = load(path)
    for i, (old, new) in enumerate(zip(jets, arc.jets)):
        assert (new.s, new.z, new.plane) == (old.s, old.z, old.plane)
        assert new.cut is None  # the builder cut is not stored
        assert new.provenance.record.details == old.provenance.record.details
        np.testing.assert_array_equal(new.mid_surface().points, old.mid_surface().points)
        for name, run in old.runs.items():
            np.testing.assert_array_equal(new.runs[name].points, run.points)
        again = arc.reprobe(i)
        for name, run in old.runs.items():
            np.testing.assert_allclose(again.runs[name].points, run.points, atol=1e-12)


def test_a_loaded_jet_answers_integrals_and_refuses_rates_by_name(saved):
    """BG-120: the wall gauges travel with the jet; rates() needs the field and says so."""
    path, _, _, _, jets = saved
    arc = load(path)
    for old, new in zip(jets, arc.jets):
        assert new.integrals() == old.integrals()
        with pytest.raises(ValueError, match="reprobe"):
            new.rates()
        with pytest.raises(ValueError, match="reprobe"):
            new.regions()


def test_recipe_digest_follows_the_inputs():
    assert recipe_digest(_geo()) == recipe_digest(_geo())
    assert recipe_digest(_geo(skin=0.005)) != recipe_digest(_geo())


def test_a_windio_blade_round_trips_through_its_document(tmp_path):
    outer = _geo()
    doc = write_windio(outer, version="2.0")
    grid = {"grid": [0.0, 1.0]}
    doc["components"]["blade"]["structure"] = {
        "webs": [{"name": "fore", "start_nd_arc": {**grid, "values": [0.36, 0.36]},
                  "end_nd_arc": {**grid, "values": [0.64, 0.64]}}],
        "layers": [{"name": "skin", "thickness": {**grid, "values": [0.003, 0.003]},
                    "start_nd_arc": {**grid, "values": [0.0, 0.0]}, "end_nd_arc": {**grid, "values": [1.0, 1.0]}}],
    }
    geo = blade_from_windio(doc)
    save(tmp_path / "w.igk", blade=geo)
    back = load(tmp_path / "w.igk").blade
    zs = tuple(float(s.z) for s in geo.stations)
    assert geometry_digest(back, zs) == geometry_digest(geo, zs)


def test_callables_and_foreign_classes_are_refused(tmp_path):
    geo = _geo()
    geo._definition = geo.definition.replace(chord=lambda z: 1.0)
    with pytest.raises(ArchiveError, match="callable"):
        save(tmp_path / "x.igk", blade=geo)
    from implicit_geometry_kernel.archive.codec import Decoder

    with pytest.raises(ArchiveError, match="not a kernel class"):
        Decoder({}).decode({"__class__": "os:system", "state": {}})


def test_a_newer_schema_or_a_changed_mesh_is_refused(saved, tmp_path):
    path = saved[0]
    with zipfile.ZipFile(path) as zf:
        files = {n: zf.read(n) for n in zf.namelist()}
    manifest = json.loads(files["manifest.json"])
    for name, change in (("newer", {"schema": ARCHIVE_SCHEMA + 1}),
                         ("moved", {"digests": {**manifest["digests"], "mesh": "0" * 64}})):
        out = tmp_path / f"{name}.igk"
        with zipfile.ZipFile(out, "w") as zf:
            for n, data in files.items():
                zf.writestr(n, json.dumps({**manifest, **change}) if n == "manifest.json" else data)
        with pytest.raises(ArchiveError):
            load(out)
    assert load(tmp_path / "moved.igk", verify=False).mesh is not None
