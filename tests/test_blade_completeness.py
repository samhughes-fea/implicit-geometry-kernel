"""Ply-drop T(z,s), key points, OML export, queries, CSV/windIO, validate, nose, inserts."""

import re
from pathlib import Path

import numpy as np
import pytest

from implicit_geometry_kernel import (
    Airfoil,
    BladeGeometry,
    PlyDrop,
    Station,
    read_planform_csv,
    write_windio,
)
from implicit_geometry_kernel.sdf.shapes.naca import naca_four_digit_thickness
from implicit_geometry_kernel.section.boundary.emitters import emit_trailing_edge_insert_polygon
from implicit_geometry_kernel.section.walls.walls import InsertWall
from implicit_geometry_kernel.sdf.shapes.airfoil import AirfoilSDF


def _geo(**kw):
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    options = dict(
        pitch_axis=0.3,
        spar_cap_thickness=0.008,
        shear_web_thickness=0.002,
        web_positions=(0.18, 0.48),
    )
    options.update(kw)
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, **options)


def test_ply_drop_ramps_thickness_field():
    drop = PlyDrop("cap_drop", s0=0.2, s1=0.5, z0=2.0, z1=6.0, thickness=0.01, taper=0.2)
    geo = _geo(ply_drops=(drop,))
    assert float(geo.thickness_at(4.0, 0.35)) == pytest.approx(0.013)
    assert float(geo.thickness_at(4.0, 0.0)) == pytest.approx(0.003)
    assert float(geo.thickness_at(0.0, 0.35)) == pytest.approx(0.003)
    edge = float(geo.thickness_at(4.0, 0.2 - 0.1))
    assert 0.003 < edge < 0.013


def test_thickness_at_matches_scalar_on_a_grid():
    drop = PlyDrop("cap_drop", s0=0.2, s1=0.5, z0=2.0, z1=6.0, thickness=0.01, taper=0.2)
    geo = _geo(ply_drops=(drop,))
    zs = np.linspace(0.0, 10.0, 11)
    ss = np.linspace(0.0, 1.0, 9)
    zz, ss_grid = np.meshgrid(zs, ss, indexing="ij")
    batched = geo.thickness_at(zz, ss_grid)
    scalar = np.empty_like(batched)
    for i, z in enumerate(zs):
        for j, s in enumerate(ss):
            t = float(geo._skin(float(z)))
            for d in geo.ply_drops:
                t += d.extra(float(z), float(s))
            scalar[i, j] = t
    np.testing.assert_allclose(batched, scalar, rtol=0.0, atol=1e-15)


def test_key_points_le_te_caps_webs():
    pts = _geo().key_points(5.0)
    assert "LE" in pts and "TE" in pts
    assert pts["TE"][0] > pts["LE"][0]
    assert any(k.startswith("cap_edge") for k in pts)
    assert any("shear_web" in k and "foot" in k for k in pts)


def test_write_oml_stl_and_obj(tmp_path: Path):
    geo = _geo()
    stl = geo.write_oml(tmp_path / "oml.stl", n_span=8, n_chord=16)
    obj = geo.write_oml(tmp_path / "oml.obj", n_span=8, n_chord=16)
    assert "facet" in Path(stl).read_text(encoding="utf-8")
    text = Path(obj).read_text(encoding="utf-8")
    assert text.startswith("v ") and "\nf " in text


def test_batched_query_and_validate():
    geo = _geo()
    cut = geo.section_at(5.0)
    p = cut.walls_of("skin")[0].points[3]
    out = geo.query([p, p + np.array([0.0, 0.0, 0.0])])
    assert out["thickness"].shape == (2,)
    assert out["distance"].shape == (2,)
    assert out["frame"].shape == (2, 3, 3)
    assert out["member"].shape == (2,)
    assert geo.validate() == []


def test_query_thickness_matches_thickness_at_at_unique_stations():
    geo = _geo()
    cut = geo.section_at(5.0)
    pts = np.vstack([w.points[:: max(1, len(w.points) // 4)] for w in cut.walls_of("skin")])
    if pts.shape[1] == 2:
        pts = np.column_stack([pts, np.full(len(pts), cut.z)])
    out = geo.query(pts)
    chord, twist, pitch, _, _ = geo.interpolate(float(cut.z))
    s = np.clip((pts[:, 0] + pitch * chord) / max(chord, 1e-15), 0.0, 1.0)
    np.testing.assert_allclose(out["thickness"], geo.thickness_at(pts[:, 2], s))
    c, si = np.cos(np.radians(twist)), np.sin(np.radians(twist))
    expected = np.array([[c, -si, 0.0], [si, c, 0.0], [0.0, 0.0, 1.0]])
    for frame in out["frame"]:
        np.testing.assert_allclose(frame, expected)
    from implicit_geometry_kernel import TransverseMember

    broken = BladeGeometry(
        [Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
         Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3)],
        "2D-F-LC-0R", 0.003, pitch_axis=0.3, transverse=(TransverseMember("rib", 50.0, 0.01),),
    )
    assert any("leaves the blade" in m for m in broken.validate())


def test_planform_csv_roundtrip_windio(tmp_path: Path):
    csv = tmp_path / "planform.csv"
    csv.write_text("z,chord,twist,pitch_axis,offset_x,offset_y,airfoil\n"
                   "0,2,0,0.3,0,0,0018\n"
                   "10,1,5,0.3,0,0.1,0012\n", encoding="utf-8")
    geo = read_planform_csv(csv, layout="2D-F-LC-0R", skin_thickness=0.004,
                            spar_cap_thickness=0.008, shear_web_thickness=0.004)
    assert geo.stations[0].chord == pytest.approx(2.0)
    doc = write_windio(geo, version="2.0")
    outer = doc["components"]["blade"]["outer_shape"]
    assert doc["windIO_version"] == "2.0"
    assert outer["chord"]["values"][0] == pytest.approx(2.0)
    assert outer["airfoils"][0]["name"].startswith("NACA")
    # "2.0" is the default. The provenance in `comments` stamps the second each call
    # runs, so two calls can differ there alone (BG-124): compare without it.
    def _unstamped(d):
        return {**d, "comments": re.sub(r'"created":"[^"]*"', '"created":""', d["comments"])}

    assert _unstamped(write_windio(geo)) == _unstamped(doc)
    with pytest.raises(ValueError, match="removed in 0.9.15"):
        write_windio(geo, version="1")


def test_naca_nose_thickness_matches_analytic():
    foil = Airfoil.naca4("0015", n=161)
    x = np.linspace(0.0, 0.01, 21)
    err = np.abs(foil.thickness(x) - naca_four_digit_thickness(x, 0.15))
    assert float(np.max(err)) < 1e-8


def test_insert_polygon_matches_shoelace():
    airfoil = AirfoilSDF.from_naca("2412", n_points=160, chord=1.0)
    wall = InsertWall(kind="trailing_edge", skin_thickness=0.006, x_limit=0.85)
    poly = wall.to_boundary_polygon(airfoil)
    assert poly is not None and not poly.is_empty
    xy = np.asarray(poly.exterior.coords, float)
    x, y = xy[:, 0], xy[:, 1]
    shoelace = 0.5 * float(np.abs(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)))
    assert shoelace == pytest.approx(float(poly.area), abs=1e-12)
    emitted = emit_trailing_edge_insert_polygon(type("C", (), {
        "_af": airfoil, "skin_thickness": 0.006, "x_start": 0.85,
    })())
    assert float(emitted.area) == pytest.approx(float(poly.area), rel=1e-6)


def test_key_points_le_and_te_follow_the_twisted_chord():
    # SG-034: under twist the smallest blade-frame x is not the leading edge.
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0018"), twist=30.0, pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), twist=30.0, pitch_axis=0.3),
    ]
    geo = BladeGeometry(
        stations, "2D-F-LC-0R", skin_thickness=0.004, pitch_axis=0.3,
        spar_cap_thickness=0.008, shear_web_thickness=0.004, web_positions=(0.18, 0.48),
    )
    pts = geo.key_points(4.0)
    oml = np.vstack([w.points for w in geo.section_at(4.0).walls_of("skin")])[:, :2]
    gaps = np.linalg.norm(oml[:, None] - oml[None], axis=2)
    i, j = np.unravel_index(int(np.argmax(gaps)), gaps.shape)
    ends = {tuple(np.round(oml[i], 9)), tuple(np.round(oml[j], 9))}
    assert {tuple(np.round(pts["LE"][:2], 9)), tuple(np.round(pts["TE"][:2], 9))} == ends
