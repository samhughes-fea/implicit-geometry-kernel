"""The blade definition record and the one constructor body (decision 0054, plan rows BD2 and BD3)."""

import dataclasses
import inspect
import pickle

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.archive import ArchiveError, load, recipe_digest, save
from implicit_geometry_kernel.blade import BladeDefinition, with_parameter
from implicit_geometry_kernel.blade.digest import geometry_digest

FOIL = Airfoil.naca4("0018")
STATIONS = (Station(0.0, 1.0, FOIL, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, FOIL, pitch_axis=0.3))
KW = dict(spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3)


def _definition(**changes):
    d = BladeDefinition(stations=STATIONS, layout="2D-F-LC-2R", skin_thickness=0.004, **KW)
    return d.replace(**changes) if changes else d


def test_the_fields_are_the_constructor_arguments_in_order_with_its_defaults():
    params = list(inspect.signature(BladeGeometry.__init__).parameters.values())[1:]
    assert [p.name for p in params] == list(BladeDefinition.field_names())
    assert params[0].default is inspect.Parameter.empty
    for p, f in zip(params[1:], dataclasses.fields(BladeDefinition)[1:]):
        default = None if f.default is dataclasses.MISSING else f.default  # layout, skin_thickness
        assert p.default == default, p.name


def test_keyword_form_and_record_build_the_same_blade():
    d = _definition()
    by_keywords = BladeGeometry(STATIONS, "2D-F-LC-2R", 0.004, **KW)
    by_record = BladeGeometry(d)
    assert by_keywords.definition == d and by_record.definition == d
    assert by_record.definition is d
    zs = tuple(float(s.z) for s in STATIONS)
    assert geometry_digest(by_record, zs) == geometry_digest(by_keywords, zs)
    assert recipe_digest(by_record) == recipe_digest(by_keywords)
    assert BladeGeometry(**d.arguments()).definition == d


def test_a_record_is_given_alone():
    with pytest.raises(TypeError, match="takes no other arguments"):
        BladeGeometry(_definition(), skin_thickness=0.005)
    with pytest.raises(TypeError, match="needs stations, layout and skin_thickness"):
        BladeGeometry(STATIONS, "2D-F-LC-2R")


def test_the_record_is_frozen_comparable_and_unhashable():
    d = _definition()
    with pytest.raises(dataclasses.FrozenInstanceError):
        d.skin_thickness = 0.005  # type: ignore[misc]
    assert d == _definition() and d != _definition(skin_thickness=0.005)
    assert d.replace(skin_thickness=0.004) == d
    with pytest.raises(TypeError, match="unknown BladeDefinition fields"):
        d.replace(skin=0.005)
    with pytest.raises(TypeError):
        hash(d)
    # arrays compare by value, and a separately built aerofoil equals the first
    table = (np.array([0.0, 4.0]), np.array([1.0, 0.7]))
    same_table = (np.array([0.0, 4.0]), np.array([1.0, 0.7]))
    assert _definition(chord=table) == _definition(chord=same_table)
    assert _definition(chord=table) != _definition(chord=(np.array([0.0, 4.0]), np.array([1.0, 0.6])))
    other = tuple(dataclasses.replace(s, airfoil=Airfoil.naca4("0018")) for s in STATIONS)
    assert _definition(stations=other) == d


def test_a_law_given_as_code_is_named_and_equals_only_itself():
    law = lambda z: 0.004  # noqa: E731
    d = _definition(skin_thickness=law)
    assert d.callable_laws() == ("skin_thickness",)
    assert d == _definition(skin_thickness=law)
    assert d != _definition(skin_thickness=lambda z: 0.004)
    assert _definition().callable_laws() == ()


def test_archive_refuses_a_callable_law_and_rebuilds_from_the_record(tmp_path):
    geo = BladeGeometry(_definition())
    back = load(save(tmp_path / "b.igk", blade=geo)).blade
    assert back.definition == geo.definition
    with pytest.raises(ArchiveError, match="callable"):
        save(tmp_path / "c.igk", blade=BladeGeometry(_definition(skin_thickness=lambda z: 0.004)))


def test_with_inputs_and_with_parameter_replace_one_value_in_the_record():
    geo = BladeGeometry(_definition())
    assert geo.with_inputs(skin_thickness=0.005).definition == _definition(skin_thickness=0.005)
    moved = with_parameter(geo, "skin_thickness", 0.005)
    assert moved.definition.skin_thickness == 0.005
    assert moved.definition.replace(skin_thickness=0.004, span_law_kinds=None) == geo.definition


def test_pickle_keeps_the_record_and_reads_a_blade_pickled_before_it():
    geo = BladeGeometry(_definition())
    assert pickle.loads(pickle.dumps(geo)).definition == geo.definition
    state = geo.__getstate__()
    state["_inputs"] = state.pop("_definition").arguments()
    old = BladeGeometry.__new__(BladeGeometry)
    old.__setstate__(state)
    assert old.definition == geo.definition and "_inputs" not in old.__dict__


def test_a_concept_and_a_planform_file_return_the_record(tmp_path):
    from implicit_geometry_kernel.blade import BladeConcept, read_planform, read_planform_csv

    concept = BladeConcept.from_key("2D-F-LC-2R")
    d = concept.definition(STATIONS, 0.004, **KW)
    assert isinstance(d, BladeDefinition) and len(d.transverse) == 2
    with pytest.warns(DeprecationWarning):
        assert BladeGeometry.from_concept(concept, STATIONS, 0.004, **KW).definition == d
    csv = tmp_path / "p.csv"
    csv.write_text("z,chord,twist,pitch_axis\n0,1.0,5,0.3\n4,0.7,0,0.3\n", encoding="utf-8")
    rec = read_planform(csv, airfoil=FOIL, pitch_axis=0.3)
    assert isinstance(rec, BladeDefinition) and rec.layout == "2D-F-LC-0R"
    assert read_planform_csv(csv, airfoil=FOIL, pitch_axis=0.3).definition == rec
