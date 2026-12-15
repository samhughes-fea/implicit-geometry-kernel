"""One provenance record on every product and file (decision 0047)."""

import json
import warnings

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, __version__
from implicit_geometry_kernel.provenance import (
    PROVENANCE_SCHEMA,
    Provenance,
    ProvenanceEvent,
    capture_events,
    collect_provenance,
    emit_event,
    read_provenance,
)
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

KEYS = ("schema", "product", "kernel_version", "git_sha", "git_dirty", "dependencies", "platform",
        "tolerances", "environment", "inputs_digest", "details", "events", "created")


def _geo():
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, pitch_axis=0.3), Station(4.0, 0.7, foil, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture(scope="module")
def mesh():
    from implicit_geometry_kernel.mesh import shell_mesh

    return shell_mesh(_geo(), h=0.25)


def test_record_holds_every_key_and_round_trips_through_json():
    rec = collect_provenance("thing", inputs_digest="ab", details={"n": np.int64(3), "a": np.arange(2)})
    d = rec.to_dict()
    assert tuple(d) == KEYS
    assert d["schema"] == PROVENANCE_SCHEMA and d["kernel_version"] == __version__
    assert d["details"] == {"n": 3, "a": [0, 1]}
    for name in ("python", "numpy", "scipy", "shapely", "numba", "geos"):
        assert name in d["dependencies"]
    assert d["tolerances"]["fidelity"] == DEFAULT_TOLERANCES.fidelity
    back = Provenance.from_dict(json.loads(rec.to_json()))
    assert back.to_dict() == d


def test_environment_settings_are_recorded(monkeypatch):
    monkeypatch.setenv("SECTION_GEOMETRY_QT_DEPTH", "6")
    monkeypatch.setenv("UNRELATED_VARIABLE", "x")
    env = collect_provenance("thing").environment
    assert env["SECTION_GEOMETRY_QT_DEPTH"] == "6" and "UNRELATED_VARIABLE" not in env


def test_events_reach_every_enclosing_capture_and_nothing_outside():
    emit_event("clamp", "nowhere", "ignored")  # no capture: a no-op
    with capture_events() as outer:
        emit_event("clamp", "a.b", "outer only", value=1.0)
        with capture_events() as inner:
            emit_event("snap", "c.d", "both")
    assert [e.message for e in outer] == ["outer only", "both"]
    assert [e.message for e in inner] == ["both"]
    assert ProvenanceEvent.from_dict(outer[0].to_dict()) == outer[0]


def test_mesh_record_names_the_partition_mesher_not_ruled(mesh):
    prov = mesh.provenance()
    assert prov["mesher"] == "partition" == mesh.mesher
    assert prov["schema"] == PROVENANCE_SCHEMA and prov["product"] == "shell_mesh"
    assert prov["inputs_digest"] == mesh.geometry_digest
    assert prov["details"]["digest"] == mesh.digest()
    assert mesh.provenance()["created"] == prov["created"]  # made once, at build


def test_mesh_with_no_recorded_mesher_is_unknown_not_ruled(mesh):
    from dataclasses import replace

    bare = replace(mesh, constructor=(), build=None)
    assert bare.mesher == "unknown" and bare.provenance()["mesher"] == "unknown"
    mixed = replace(mesh, constructor=tuple("gmsh" if i % 2 else c for i, c in enumerate(mesh.constructor)))
    assert mixed.mesher == "mixed"


def test_mesh_files_carry_the_record(mesh, tmp_path):
    from implicit_geometry_kernel.mesh import write_vtk, write_vtu
    from implicit_geometry_kernel.mesh.export import write_mid_surfaces

    prov = json.loads(json.dumps(mesh.provenance()))
    write_vtu(mesh, tmp_path / "m.vtu")
    write_vtk(mesh, tmp_path / "m.vtk")
    write_mid_surfaces(mesh, tmp_path / "mids.obj")
    for name in ("m.vtu", "m.vtk", "mids.obj"):
        rec = read_provenance(tmp_path / name)
        assert rec is not None and rec.details["digest"] == prov["digest"], name


def test_windio_and_oml_carry_the_record(tmp_path):
    from implicit_geometry_kernel import write_windio
    from implicit_geometry_kernel.blade.oml import write_oml

    geo = _geo()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        doc = write_windio(geo, version="2.0")
    assert isinstance(doc["comments"], str)
    rec = read_provenance(doc)
    assert rec is not None and rec.product == "windio" and rec.kernel_version == __version__
    write_oml(geo, tmp_path / "oml.stl", n_span=5, n_chord=21)
    assert read_provenance(tmp_path / "oml.stl").product == "oml"
    assert read_provenance({"windIO_version": "2.0"}) is None


def test_section_jet_carries_a_reproducible_key():
    from implicit_geometry_kernel.blade import probe

    jet = probe(_geo(), 1.3)
    rec = jet.provenance.record
    assert rec.product == "section_jet" and rec.inputs_digest and len(rec.inputs_digest) == 64
    assert rec.details["s"] == pytest.approx(1.3) and rec.details["plane"] == "z"
    assert rec.tolerances["fidelity"] == DEFAULT_TOLERANCES.fidelity


def test_section_result_records_options_and_env_events(monkeypatch):
    from implicit_geometry_kernel.section import Gauges, SectionGeometry, SectionSpec, resolve_system_type

    monkeypatch.setenv("SECTION_GEOMETRY_PROPS_BACKEND", "not-a-backend")
    spec = SectionSpec(layout=resolve_system_type("2D-F-LC-0R"),
                       airfoil=Airfoil.naca4("2412").to_sdf(chord=1.0, spacing="uniform"), twist_rad=0.0,
                       gauges=Gauges(skin_ss=0.004, skin_ps=0.004, cap=0.012, web=0.005), webs=(0.15, 0.45))
    result = SectionGeometry(spec).execute().get_results()
    rec = result.provenance
    assert rec.product == "section_geometry" and "properties" in rec.details["outputs"]
    assert rec.environment["SECTION_GEOMETRY_PROPS_BACKEND"] == "not-a-backend"
    assert any(e.kind == "fallback" and e.data["variable"] == "SECTION_GEOMETRY_PROPS_BACKEND" for e in rec.events)


def test_a_rule_that_fires_often_is_listed_then_counted():
    from implicit_geometry_kernel.provenance import EVENTS_PER_RULE

    with capture_events() as sink:
        for i in range(EVENTS_PER_RULE + 7):
            emit_event("clamp", "busy.rule", "again", i=i)
    rec = collect_provenance("thing", events=sink)
    assert sum(e.where == "busy.rule" and e.kind == "clamp" for e in rec.events) == EVENTS_PER_RULE
    (summary,) = [e for e in rec.events if e.kind == "summary"]
    assert summary.data == {"kind": "clamp", "total": EVENTS_PER_RULE + 7}


def test_clipped_windio_pitch_axis_is_an_event_on_the_blade_and_its_mesh():
    from implicit_geometry_kernel import write_windio
    from implicit_geometry_kernel.blade import probe

    doc = write_windio(_geo(), version="2.0")
    offs = doc["components"]["blade"]["outer_shape"]["section_offset_y"]
    offs["values"] = [0.0 for _ in offs["values"]]  # pitch axis on the leading edge
    geo = BladeGeometry.from_windio(doc)
    events = [e for e in geo._events if e.where == "blade.windio_blade.pitch_axis"]
    assert events and events[0].kind == "clamp" and events[0].data["requested"][0] == 0.0
    jet = probe(geo, 1.0)
    assert any(e.where == "blade.windio_blade.pitch_axis" for e in jet.provenance.record.events)


def test_cap_clamp_emits_an_event():
    from implicit_geometry_kernel.section.assembly import cap_feasibility as cf

    def fake(*args, **kwargs):
        return 0.3, 0.4, 0.01, 0.01, {"scaled_heights": True, "clamped_extent": False, "scale": 0.5}

    real = cf._clamp
    cf._clamp = fake
    try:
        with capture_events() as sink:
            cf.cap_feasibility_clamp(None, 0.004, 0.2, 0.5, 0.02, 0.02, y_search=None, phi_inner_ref=None)
    finally:
        cf._clamp = real
    (event,) = sink
    assert event.kind == "clamp" and event.data["h_requested"] == [0.02, 0.02] and event.data["scale"] == 0.5


def test_a_face_too_low_for_a_closure_is_a_threshold_event():
    from implicit_geometry_kernel.blade.trailing_edge import trailing_edge_measures_of_surfaces

    foil = Airfoil.ellipse(0.4)  # a round end: a face of 0.15 chord
    up, lo = foil._upper, foil._lower
    with capture_events() as sink:
        m = trailing_edge_measures_of_surfaces(up[:, 0], up[:, 1], lo[:, 0], lo[:, 1], chord=1.0, t_suction=1e-4,
                                   t_pressure=1e-4, min_thickness=0.5)
    assert not m.closure
    assert any(e.kind == "threshold" and e.where == "blade.trailing_edge.measures" for e in sink)
