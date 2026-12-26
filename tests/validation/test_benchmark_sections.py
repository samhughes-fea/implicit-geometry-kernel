"""Published benchmark sections (plan row LT2, #482; V9).

Thin-walled sections from the literature whose geometry is published, built by the
kernel from that geometry alone and checked against the geometric part of the
published results. An isotropic, homogeneous section's axial and bending
stiffnesses are its area and second moments times one modulus, so dividing a
published ``EA``, ``EI`` or ``GJ`` by the paper's ``E`` or ``G`` gives a geometric
reference. Anisotropic results (layups) are not geometry and are left to the
section model downstream.

The case files (``benchmark_sections/<case>/case.yaml``: source, geometry, material
and the published values) are read from the data checkout (``PRIVATE_DATA_DIR`` or
a git-ignored ``private_data/``); every test skips without one. Nothing computed
from them is committed.

Cases:

* Wang et al. (2014), isotropic NACA 0012, chord 0.12 m, 0.675 mm wall, without
  and with two 3 mm webs: area, flapwise and edgewise second moments against the
  published ANSYS 3D finite-element values, and the Bredt constant of the single
  cell against its torsional stiffness.
* Werthen et al. (2024), thin-walled box, 1000 by 500 mm on the mid-line with
  4.416 mm walls: area and second moments against the closed form of the
  rectangular tube, its mid-line against the published contour length.
* Werthen et al. (2024), NACA 2412, chord 1 m, two webs at 30 % and 50 % of chord,
  4.416 mm walls: the section builds with three cells and its mid-line has the
  published contour length.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest
import yaml

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe
from implicit_geometry_kernel.integration import thin_wall_integrals
from implicit_geometry_kernel.sdf import AirfoilSDF
from implicit_geometry_kernel.section import SectionGeometry, SectionOptions, SectionSpec, resolve_system_type

ROOT = Path(__file__).resolve().parents[2]

#: Points per surface handed to the section (the default 161 adds about 1e-4 of
#: edgewise second moment on the 0.12 m chord, which the tolerances would hide).
N_AIRFOIL_POINTS = 321

#: Exact regions against the published 3D finite-element values. The values are
#: printed to five significant figures and the paper does not give the model's
#: mesh, so a part in a thousand is the most the reference supports.
SOLID_RTOL = 1e-3

#: Thin-wall integrals (mid-line times thickness) against the same values. Their
#: own error is O(t/h) in the area at the sharp trailing edge, where the wall is as
#: thick as the section is deep, and O((t/c)^2) in the second moments (V8, Section 2).
THIN_RTOL = 5e-3

#: Bredt constant 4 A_m^2 / oint(ds/t) against the published torsional stiffness
#: over G. Bredt-Batho theory takes the shear flow as uniform through the wall; the
#: paper's two thin-wall codes miss the same value by 3.1 %. Listed in V8.
BREDT_RTOL = 3e-2

#: Mid-line length against a published contour given only as an element count
#: ("225 elements of 10 mm length", webs included) that does not say whether it is
#: the outer mould line or the mid-line: the element length's rounding and that choice.
CONTOUR_RTOL = 1e-2


def _data_root() -> Path | None:
    env = os.environ.get("PRIVATE_DATA_DIR")
    for path in ([Path(env)] if env else []) + [ROOT / "private_data"]:
        if (path / "benchmark_sections").is_dir():
            return path / "benchmark_sections"
    return None


DATA = _data_root()
needs_data = pytest.mark.skipif(DATA is None, reason="benchmark sections not in a data checkout")


def _case(name: str) -> dict:
    path = DATA / name / "case.yaml"
    if not path.is_file():
        pytest.skip(f"{name} not in the data checkout")
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def _num(value) -> float:
    # YAML 1.1 reads 3.4105e7 (no sign in the exponent) as a string.
    return float(value)


def _prism(airfoil: Airfoil, chord: float, layout: str, skin: float, **kwargs) -> BladeGeometry:
    """A prismatic blade of one section, so a cut and a probe at mid-span are that section."""
    stations = [Station(0.0, chord, airfoil, pitch_axis=0.25), Station(1.0, chord, airfoil, pitch_axis=0.25)]
    return BladeGeometry(stations, layout, skin, pitch_axis=0.25, n_airfoil_points=N_AIRFOIL_POINTS, **kwargs)


def _walls(regions) -> tuple[float, float, float]:
    """Area and centroidal Ixx, Iyy of the wall regions together (the cavities left out)."""
    walls = [r for r in regions if not r.name.startswith("sandwich_core")]
    area = sum(r.area for r in walls)
    cx = sum(r.area * r.centroid[0] for r in walls) / area
    cy = sum(r.area * r.centroid[1] for r in walls) / area
    ixx = sum(r.ixx + r.area * (r.centroid[1] - cy) ** 2 for r in walls)
    iyy = sum(r.iyy + r.area * (r.centroid[0] - cx) ** 2 for r in walls)
    return area, ixx, iyy


def _contour_length(cut) -> float:
    return float(sum(np.linalg.norm(np.diff(w.xy, axis=0), axis=1).sum() for w in cut.walls))


# --------------------------------------------------------------------- Wang et al. 2014
def _wang(webs: str):
    case = _case("wang_2014_isotropic")
    geometry, material = case["geometry"], case["material"]
    assert geometry["airfoil"] == "NACA0012"
    chord, skin = _num(geometry["chord_m"]), _num(geometry["wall_thickness_m"])
    # The published four-digit formula, whose trailing edge is open; the paper does
    # not say otherwise. Closing it moves the area by more than SOLID_RTOL.
    airfoil = Airfoil.naca4("0012", n=161, closed_te=False)
    kwargs: dict = {}
    layout = "0A-LC-0R"
    if webs == "two_webs":
        spec = geometry["webs"]["two_webs"]
        tw = _num(spec["thickness_m"])
        # "Located at 0.2c and 0.5c": read as the webs' leading faces, since the
        # paper does not say which plane of the web it means. The mid-plane reading
        # moves each web 1.5 mm forward, which changes the edgewise second moment by
        # about 1 % (the parallel-axis term), well past SOLID_RTOL (V9, Section 3.1).
        kwargs = {"shear_web_thickness": tw,
                  "web_positions": tuple(_num(x) + 0.5 * tw / chord for x in spec["positions_x_over_c"])}
        layout = "2A-F-LC-0R"
    geo = _prism(airfoil, chord, layout, skin, **kwargs)
    E = _num(material["E_GPa"]) * 1e9
    G = E / (2.0 * (1.0 + _num(material["nu"])))
    key = "without_webs" if webs == "none" else "two_webs"
    ref = {k: _num(v) for k, v in case["reference_values"][key]["ANSYS"].items()}
    return geo, {"area": ref["EA_N"] / E, "ixx": ref["EIX_Nm2"] / E, "iyy": ref["EIY_Nm2"] / E,
                 "J": ref["GJ_Nm2"] / G}


@needs_data
@pytest.mark.parametrize("webs", ["none", "two_webs"])
def test_wang_isotropic_regions_match_the_published_3d_model(webs):
    geo, ref = _wang(webs)
    area, ixx, iyy = _walls(probe(BladeField(geo), 0.5).regions())
    # EIX is the flapwise stiffness (about the chord line), EIY the edgewise (paper Fig. 9).
    assert area == pytest.approx(ref["area"], rel=SOLID_RTOL)
    assert ixx == pytest.approx(ref["ixx"], rel=SOLID_RTOL)
    assert iyy == pytest.approx(ref["iyy"], rel=SOLID_RTOL)


@needs_data
@pytest.mark.parametrize("webs", ["none", "two_webs"])
def test_wang_isotropic_thin_wall_integrals_match_the_published_3d_model(webs):
    geo, ref = _wang(webs)
    jet = probe(BladeField(geo), 0.5).integrals()
    assert jet.area == pytest.approx(ref["area"], rel=THIN_RTOL)
    assert jet.ixx == pytest.approx(ref["ixx"], rel=THIN_RTOL)
    assert jet.iyy == pytest.approx(ref["iyy"], rel=THIN_RTOL)
    if webs == "none":
        # The cut's walls are not trimmed at webs (R7.24); with none they are the jet's.
        cut = geo.section_at(0.5).integrals()
        assert cut.area == pytest.approx(jet.area, rel=1e-12)
        assert cut.iyy == pytest.approx(jet.iyy, rel=1e-12)


@needs_data
def test_wang_isotropic_bredt_constant_against_the_published_torsional_stiffness():
    geo, ref = _wang("none")
    cut = geo.section_at(0.5)
    suction, pressure = cut.walls_of("skin")
    ring = np.vstack([suction.xy, pressure.xy[1:-1]])  # one closed mid-line, anticlockwise
    bredt = thin_wall_integrals(ring, float(suction.thickness)).bredt
    assert bredt == pytest.approx(ref["J"], rel=BREDT_RTOL)


# --------------------------------------------------------------- Werthen et al. 2024
def _werthen_box():
    case = _case("werthen_2024")
    box = case["geometry"]["box"]
    if box.get("width_mm") is None or box.get("height_mm") is None:
        pytest.skip("box dimensions not in the case file")
    b, h = _num(box["width_mm"]) * 1e-3, _num(box["height_mm"]) * 1e-3
    t = _num(case["materials"]["aluminium"]["thickness_mm"]) * 1e-3
    # The dimensions are read from the paper's figure; the contour length is in its text.
    assert 2.0 * (b + h) == pytest.approx(_num(box["contour_length_mm"]) * 1e-3, rel=1e-12)
    return b, h, t


def _rectangle(width: float, height: float, n: int = 200) -> np.ndarray:
    """The outline from the trailing face's upper corner forward over the top, LE first."""
    up, lo = 0.5 * height, -0.5 * height

    def edge(p, q, k):
        return np.linspace(p, q, k, endpoint=False)

    return np.vstack([edge([width, up], [0.0, up], 2 * n), edge([0.0, up], [0.0, lo], n),
                      edge([0.0, lo], [width, lo], 2 * n), edge([width, lo], [width, up], n)])


def _tube(b: float, h: float, t: float) -> tuple[float, float, float]:
    """Closed form: area and centroidal Ixx, Iyy of the rectangular tube on mid-line b by h."""
    B, H, bi, hi = b + t, h + t, b - t, h - t
    return B * H - bi * hi, (B * H**3 - bi * hi**3) / 12.0, (H * B**3 - hi * bi**3) / 12.0


@needs_data
def test_werthen_box_section_is_the_rectangular_tube():
    b, h, t = _werthen_box()
    outline = _rectangle(b + t, h + t)
    spec = SectionSpec.from_kwargs(resolve_system_type("0A-LC-0R"), AirfoilSDF(outline, chord=b + t),
                                   skin_thickness=t, spar_cap_thickness=0.0, shear_web_thickness=0.0,
                                   pitch_axis=0.5)
    props = SectionGeometry(spec, SectionOptions(outputs=("properties",))).execute().get_results().properties_map
    walls = [p for k, p in props.items() if not k.startswith("sandwich_core")]
    area = sum(p["area"] for p in walls)
    cx = sum(p["area"] * p["cx"] for p in walls) / area
    cy = sum(p["area"] * p["cy"] for p in walls) / area
    ixx = sum(p["Ixx"] + p["area"] * (p["cy"] - cy) ** 2 for p in walls)
    iyy = sum(p["Iyy"] + p["area"] * (p["cx"] - cx) ** 2 for p in walls)
    exact = _tube(b, h, t)
    assert area == pytest.approx(exact[0], rel=1e-12)
    assert ixx == pytest.approx(exact[1], rel=1e-12)
    assert iyy == pytest.approx(exact[2], rel=1e-12)


@needs_data
@pytest.mark.xfail(strict=True, reason="#565: an Airfoil holds y(x) surfaces, which cannot hold a flat leading face (V8)")
def test_werthen_box_through_the_loft_is_the_rectangular_tube():
    b, h, t = _werthen_box()
    B = b + t
    airfoil = Airfoil(_rectangle(1.0, (h + t) / B), name="box")
    stations = [Station(0.0, B, airfoil, pitch_axis=0.5), Station(1.0, B, airfoil, pitch_axis=0.5)]
    geo = BladeGeometry(stations, "0A-LC-0R", t, pitch_axis=0.5, n_airfoil_points=N_AIRFOIL_POINTS)
    cut = geo.section_at(0.5)
    # Every wall point inside the outline, the mid-line as long as the contour.
    for wall in cut.walls:
        assert np.all(np.abs(wall.xy[:, 1]) <= 0.5 * h + 1e-9), wall.label
    assert _contour_length(cut) == pytest.approx(2.0 * (b + h), rel=1e-9)
    area, ixx, iyy = _walls(probe(BladeField(geo), 0.5).regions())
    exact = _tube(b, h, t)
    assert area == pytest.approx(exact[0], rel=1e-6)
    assert ixx == pytest.approx(exact[1], rel=1e-6)
    assert iyy == pytest.approx(exact[2], rel=1e-6)


@needs_data
def test_werthen_naca2412_builds_three_cells_with_the_published_contour():
    case = _case("werthen_2024")
    spec = case["geometry"]["naca2412"]
    if spec.get("chord_m") is None:
        pytest.skip("NACA 2412 chord not in the case file")
    chord, t = _num(spec["chord_m"]), _num(spec["wall_thickness_mm"]) * 1e-3
    webs = tuple(_num(x) for x in spec["webs_x_over_c"])
    geo = _prism(Airfoil.naca4("2412", n=161, closed_te=False), chord, "2A-F-LC-0R", t,
                 shear_web_thickness=t, web_positions=webs)
    cut = geo.section_at(0.5)
    assert len(cut.walls_of("web")) == 2
    assert len(cut.cells) == 3
    feet = sorted(float(np.mean(w.xy[:, 0])) / chord + 0.25 for w in cut.walls_of("web"))
    np.testing.assert_allclose(feet, webs, atol=1e-9)
    assert _contour_length(cut) == pytest.approx(_num(spec["contour_length_mm"]) * 1e-3, rel=CONTOUR_RTOL)
