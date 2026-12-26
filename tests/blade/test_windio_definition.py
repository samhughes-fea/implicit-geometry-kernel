"""A windIO file reads into a plain-data blade definition record (decision 0054, plan row BD4)."""

from __future__ import annotations

import json
import zipfile

import pytest

from implicit_geometry_kernel.archive import ARCHIVE_SCHEMA, load, recipe_digest, save
from implicit_geometry_kernel.archive.codec import Decoder, Encoder
from implicit_geometry_kernel.blade import BladeDefinition, BladeGeometry, blade_from_windio, from_windio, read_windio
from implicit_geometry_kernel.blade.digest import geometry_digest

from tests.blade.test_windio_cap_id import _doc


@pytest.fixture(scope="module")
def blade():
    return blade_from_windio(_doc())


def _zs(geo):
    return tuple(float(s.z) for s in geo.stations)


def test_the_reader_returns_a_record_of_data_that_builds_the_same_blade(blade):
    d = read_windio(_doc())
    assert isinstance(d, BladeDefinition)
    assert d.callable_laws() == ()  # web feet, cap windows, gauges and anchors are law records
    assert from_windio is blade_from_windio
    assert geometry_digest(BladeGeometry(d), _zs(blade)) == geometry_digest(blade, _zs(blade))
    assert not hasattr(blade, "_door")


def test_a_windio_blade_is_archived_without_its_file(blade, tmp_path):
    path = save(tmp_path / "w.igk", blade=blade)
    with zipfile.ZipFile(path) as zf:
        manifest = json.loads(zf.read("manifest.json"))
    assert manifest["schema"] == ARCHIVE_SCHEMA == 2
    assert "__door__" not in json.dumps(manifest["contents"]["blade"])
    back = load(path).blade
    assert back.definition == blade.definition
    assert geometry_digest(back, _zs(back)) == geometry_digest(blade, _zs(blade))


def test_an_archive_that_kept_the_file_still_loads(blade, tmp_path):
    enc = Encoder()
    door = {"__door__": {"method": "from_windio", "source": _doc(), "kwargs": {}}}
    manifest = {"format": "igk.archive", "schema": 1, "provenance": {},
                "digests": {}, "contents": {"blade": {"class": "implicit_geometry_kernel.blade.loft.loft:BladeGeometry",
                                                      "inputs": enc.encode(door, "$blade")}}}
    path = tmp_path / "old.igk"
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("manifest.json", json.dumps(manifest))
        assert not enc.arrays
    back = load(path, verify=False).blade
    assert geometry_digest(back, _zs(back)) == geometry_digest(blade, _zs(blade))


def test_shared_objects_are_written_once_and_the_digest_ignores_sharing(blade):
    d = blade.definition
    shared = Encoder(share=True)
    data = shared.encode(d.arguments(), "$")
    assert json.dumps(data).count('"__ref__"') > 0
    back = Decoder(shared.arrays).decode(data)
    assert BladeDefinition(**back) == d
    assert recipe_digest(blade) == recipe_digest(BladeGeometry(BladeDefinition(**back)))


def test_the_two_class_aliases_warn_and_build_the_same_blade(blade):
    from implicit_geometry_kernel.blade import BladeConcept, Station
    from implicit_geometry_kernel import Airfoil

    with pytest.warns(DeprecationWarning, match="blade.from_windio"):
        old = BladeGeometry.from_windio(_doc())
    assert old.definition == blade.definition
    foil = Airfoil.naca4("0012")
    st = (Station(0.0, 1.0, foil), Station(3.0, 0.5, foil))
    concept = BladeConcept.from_key("2D-F-LC-0R")
    with pytest.warns(DeprecationWarning, match="concept.definition"):
        geo = BladeGeometry.from_concept(concept, st, 0.004, pitch_axis=0.3)
    assert geo.definition == concept.definition(st, 0.004, pitch_axis=0.3)
