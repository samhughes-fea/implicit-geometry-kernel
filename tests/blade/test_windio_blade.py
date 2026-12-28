"""windIO 2.x blades in the library: outer shape, whole blade, round trip (decision 0027)."""

from __future__ import annotations

import copy
import os
from pathlib import Path

import numpy as np
import pytest

from implicit_geometry_kernel import (
    Airfoil,
    BladeConcept,
    BladeGeometry,
    Station,
    read_windio_outer_shape,
    write_windio,
)

ROOT = Path(__file__).resolve().parents[2]


def _blade(twist_sense: str = "nose_down") -> BladeGeometry:
    stations = [
        Station(0.0, 3.0, Airfoil.naca4("0024"), twist=12.0, pitch_axis=0.3),
        Station(10.0, 2.0, Airfoil.naca4("2418"), twist=4.0, pitch_axis=0.3, offset=(0.1, -0.2)),
        Station(20.0, 1.0, Airfoil.naca4("2412"), twist=-1.0, pitch_axis=0.3, offset=(0.2, -0.5)),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, pitch_axis=0.3, twist_sense=twist_sense)


def _theta(geo: BladeGeometry, twist: float) -> float:
    return twist if geo.twist_sense == "nose_down" else -twist


@pytest.mark.parametrize("sense", ["nose_down", "nose_up"])
def test_outer_shape_round_trips(sense):
    geo = _blade(sense)
    shape = read_windio_outer_shape(write_windio(geo, version="2.0"))
    assert shape.version == "2.0"
    assert len(shape.stations) == len(geo.stations)
    for got, want in zip(shape.stations, geo.stations):
        assert got.z == pytest.approx(want.z)
        assert got.chord == pytest.approx(want.chord)
        assert got.twist == pytest.approx(_theta(geo, want.twist))
        assert got.pitch_axis == pytest.approx(want.pitch_axis)
        assert got.offset == pytest.approx(want.offset)
        assert got.airfoil.max_thickness == pytest.approx(want.airfoil.max_thickness, abs=1e-4)  # R2.7: windIO resamples the outline


def _to_polyline(p, poly):
    """Distance from point ``p`` to the polyline ``poly``."""
    a, b = poly[:-1], poly[1:]
    d = b - a
    t = np.clip(np.einsum("ij,ij->i", p - a, d) / np.maximum(np.einsum("ij,ij->i", d, d), 1e-300), 0.0, 1.0)
    return float(np.min(np.linalg.norm(a + t[:, None] * d - p, axis=1)))


def test_round_trip_places_the_same_outer_mould_line():
    geo = _blade("nose_up")
    back = BladeGeometry.from_windio(write_windio(geo, version="2.0"))
    for z in (0.0, 10.0, 20.0):
        a, b = geo.oml_polyline(z)[:, :2], back.oml_polyline(z)[:, :2]
        le_a, le_b = a[np.argmin(a[:, 0])], b[np.argmin(b[:, 0])]
        # each leading edge lies on the other outline (the vertex at the least x slides
        # along a blunt nose, so the two vertices need not coincide)
        assert max(_to_polyline(le_b, a), _to_polyline(le_a, b)) < 2e-3  # R2.7: windIO resamples the outline


def test_windio_twist_turns_the_leading_edge_to_the_pressure_side():
    geo = BladeGeometry.from_windio(write_windio(_blade(), version="2.0"))
    assert geo.twist_sense == "nose_down"
    oml = geo.oml_polyline(10.0)
    le = oml[np.argmin(oml[:, 0])]
    # theta = +4 deg: the leading edge sits below the pitch axis (towards the pressure side)
    assert le[1] - (-0.2) < 0.0


def test_from_windio_builds_and_cuts_without_a_structure():
    geo = BladeGeometry.from_windio(write_windio(_blade(), version="2.0"))
    kinds = {w.kind for w in geo.section_at(10.0).walls}
    assert kinds == {"skin"}


def test_a_concept_goes_inside_the_file_outer_shape():
    doc = write_windio(_blade(), version="2.0")
    geo = BladeGeometry.from_windio(doc, concept=BladeConcept.from_key("2D-F-LC-0R"))
    assert {w.kind for w in geo.section_at(10.0).walls} >= {"skin", "cap", "web"}
    assert geo.stations[1].chord == pytest.approx(2.0)


def test_kwargs_override_what_the_file_gives():
    geo = BladeGeometry.from_windio(write_windio(_blade(), version="2.0"), skin_thickness=0.01)
    assert geo.inputs["skin_thickness"] == pytest.approx(0.01)


def test_windio_1_is_refused():
    legacy = {"outer_shape_bem": {"chord": {"grid": [0.0, 1.0], "values": [2.0, 1.0]}}}
    doc = {"windIO_version": "1.0", "components": {"blade": legacy}}
    with pytest.raises(ValueError, match="windIO 1.x"):
        read_windio_outer_shape(doc)


def test_an_aerofoil_without_coordinates_is_refused_by_name():
    doc = write_windio(_blade(), version="2.0")
    broken = copy.deepcopy(doc)
    broken["airfoils"][1]["coordinates"] = {"x": [], "y": []}
    broken["airfoils"] = [a for a in broken["airfoils"] if a["name"] != broken["airfoils"][2]["name"]]
    names = [doc["airfoils"][1]["name"], doc["airfoils"][2]["name"]]
    with pytest.raises(ValueError, match="no coordinates") as err:
        read_windio_outer_shape(broken)
    for name in names:
        assert name in str(err.value)


def test_write_windio_refuses_an_unknown_version():
    with pytest.raises(ValueError, match="version"):
        write_windio(_blade(), version="3.0")


# --- the private blade catalogue -----------------------------------------------------------

def _catalogue() -> Path | None:
    env = os.environ.get("PRIVATE_DATA_DIR")
    for path in ([Path(env)] if env else []) + [ROOT / "private_data"]:
        if (path / "catalogue.yaml").is_file():
            return path
    return None


def _windio_inputs() -> list[Path]:
    root = _catalogue()
    if root is None:
        return []
    import yaml

    cat = yaml.safe_load((root / "catalogue.yaml").read_text(encoding="utf-8"))
    blades = cat.get("blades", cat) if isinstance(cat, dict) else {}
    out = []
    for entry in blades.values():
        if not isinstance(entry, dict) or "folder" not in entry:
            continue
        for item in entry.get("inputs") or []:
            if item.get("format") == "windio":
                out.append(root / entry["folder"] / item["file"])
    return out


@pytest.mark.private_data
@pytest.mark.skipif(_catalogue() is None, reason="private data checkout not available")
@pytest.mark.parametrize("path", _windio_inputs(), ids=lambda p: p.stem)
def test_every_catalogue_windio_blade_builds_or_says_what_it_lacks(path):
    import yaml

    doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    rows = doc["components"]["blade"]["outer_shape"].get("airfoils") or []
    coords = {a["name"]: (a.get("coordinates") or {}) for a in doc.get("airfoils") or []}
    missing = sorted({r["name"] for r in rows if not coords.get(r["name"], {}).get("x")})
    if missing:
        with pytest.raises(ValueError, match="no coordinates"):
            read_windio_outer_shape(path)
        return
    if len({float(r["spanwise_position"]) for r in rows}) < 2:
        with pytest.raises(ValueError, match="fewer than two aerofoil positions"):
            read_windio_outer_shape(path)
        return
    geo = BladeGeometry.from_windio(path)
    z0, z1 = geo.stations[0].z, geo.stations[-1].z
    cut = geo.section_at(z0 + 0.5 * (z1 - z0))
    assert "skin" in {w.kind for w in cut.walls}
