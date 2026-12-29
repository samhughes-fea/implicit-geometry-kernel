"""Published blades against their own definitions (plan row LT2, #482; V10).

A windIO 2 blade file defines its own geometry: the aerofoils and where they sit,
the planform, the section's thickness ratio along the span (``rthick``) and, in its
anchors, each spar cap's arc on the outer mould line. These checks build every
windIO 2 blade of the data checkout that gives those through
``BladeGeometry.from_windio`` and compare what the kernel builds with what the file
says. Every test skips without a data checkout, and nothing computed from the files
is committed: V10 states the checks and the bounds asserted.

* Spar caps: the ends of each cap's mid-surface, placed on the outer mould line, lie
  on the file's arcs, in the arc measure the file uses (SG-050), and a section has no
  cap where the file has no cap layer (BG-182).
* Wall gauges: each section's skin, each side's cap and each web are as thick as the
  file's layers for that wall added at that span fraction (BG-181).
* Thickness between aerofoil positions: the section's peak ``t/c`` follows the
  file's ``rthick`` from one station's aerofoil to the next (R3.21, BG-180).
* Outline at each aerofoil position: the section's outer mould line and the file's
  points are close both ways, and the outline turns no more sharply than the file's
  own points do, so it does not fold where a blunt nose is drawn with few points
  (BG-184).
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest

yaml = pytest.importorskip("yaml")

from implicit_geometry_kernel import BladeGeometry  # noqa: E402
from implicit_geometry_kernel.blade.windio_blade import _webs_le_to_te  # noqa: E402
from implicit_geometry_kernel.blade.windio_report import windio_import_report  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]

#: Cap ends against the file's arcs, as a fraction of the local chord. The kernel
#: reads a cap window on the cap's mid-surface (``cap_edge_reference="midplane"``),
#: the file gives it on the outer mould line, and the end is put back on the outer
#: mould line here by its nearest point: those differ by the skin and half the cap
#: times the surface's turn across the cap.
CAP_ARC_TOL = 1e-2

#: Peak ``t/c`` between aerofoil positions against ``rthick`` carried onto the two
#: aerofoils (R3.21). The peak is read on the loft's 161 chord samples, the blend
#: sets it on 401: their difference near a round leading edge, and nothing else.
RTHICK_TOL = 1e-3

#: Wall gauges against the file's layers added. The kernel reads each layer's
#: thickness linearly on its own grid, as this check does, so they agree to round-off
#: of a sum of a few layers.
GAUGE_RTOL = 1e-9

#: Outline against the file's points, both ways, in chords. The kernel's outline is a
#: spline through the points and the file's a polygon through them, so they part by
#: the polygon's chordal error, largest on the sparsest blunt sections.
OUTLINE_TOL = 2.5e-3

#: How much more sharply, in degrees, the outline may turn at one vertex than the
#: file's points turn at their sharpest: the outline is sampled more finely, so a
#: corner the file draws in one step it may draw in several, never in more turn.
TURN_MARGIN_DEG = 5.0

#: Span fractions sampled, and how far in from each end the arcs are compared. At the tip, files give cap
#: widths in metres that their own arcs no longer meet; that is the file's fault and
#: is listed in V8.
N_SPAN = 49
END_MARGIN = 0.02


def _windio_files() -> list[Path]:
    env = os.environ.get("PRIVATE_DATA_DIR")
    roots = ([Path(env)] if env else []) + [ROOT / "private_data"]
    out: list[Path] = []
    for root in roots:
        wind = root / "wind"
        if not wind.is_dir():
            continue
        for path in sorted(wind.glob("*/*.yaml")):
            try:
                doc = yaml.safe_load(path.read_text(encoding="utf-8"))
            except Exception:  # noqa: BLE001 - not every YAML file is a blade
                continue
            blade = (doc or {}).get("components", {}).get("blade", {}) if isinstance(doc, dict) else {}
            if str(doc.get("windIO_version", "")).startswith("2") and "outer_shape" in blade:
                out.append(path)
        if out:
            break
    return out


FILES = _windio_files()
pytestmark = pytest.mark.skipif(not FILES, reason="no data checkout with windIO blades")


def _ids(paths):
    return [p.parent.name + "/" + p.stem for p in paths]


def _pchip(block):
    from scipy.interpolate import PchipInterpolator

    return PchipInterpolator(np.asarray(block["grid"], float), np.asarray(block["values"], float))


def _arc(oml: np.ndarray, convention: str, open_base: bool):
    """The outer mould line as windIO's arc: from the suction side's trailing edge
    round the leading edge to the pressure side's, through the base's mid-point
    with ``"with_base"``. ``oml`` is a ring; its last piece is the base where that is open and the end of
    the pressure side where not (BG-300). Returns the path and its cumulative length."""
    if not open_base:
        path = oml
    elif convention == "surface":
        path = oml[:-1]
    else:
        mid = 0.5 * (oml[0] + oml[-2])
        path = np.vstack([mid, oml[:-1], mid])
    cum = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))])
    return path, cum


def _nd_of(path, cum, p) -> float:
    a, seg = path[:-1], np.diff(path, axis=0)
    length2 = np.maximum((seg**2).sum(1), 1e-300)
    t = np.clip(((p - a) * seg).sum(1) / length2, 0.0, 1.0)
    i = int(np.argmin(np.linalg.norm(a + t[:, None] * seg - p, axis=1)))
    return float((cum[i] + t[i] * np.sqrt(length2[i])) / cum[-1])


def _anchors(doc):
    structure = doc["components"]["blade"].get("structure") or {}
    return {a["name"]: a for a in structure.get("anchors") or ()}


def _cap_anchors(doc):
    out = {}
    for name, anchor in _anchors(doc).items():
        side = (anchor.get("plane_intersection") or {}).get("side")
        tables = all(isinstance(anchor.get(k), dict) and "grid" in anchor[k] for k in ("start_nd_arc", "end_nd_arc"))
        if "cap" in name.lower() and side in ("suction", "pressure") and tables:
            out[side] = anchor
    return out if set(out) == {"suction", "pressure"} else {}


def _cases(kind: str):
    out = []
    for path in FILES:
        doc = yaml.safe_load(path.read_text(encoding="utf-8"))
        outer = doc["components"]["blade"]["outer_shape"]
        if kind == "caps" and _cap_anchors(doc):
            out.append(path)
        if kind == "rthick" and outer.get("rthick"):
            out.append(path)
    return out


@pytest.mark.slow
@pytest.mark.parametrize("path", _cases("caps"), ids=_ids(_cases("caps")))
def test_spar_caps_lie_on_the_files_arcs(path):
    doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    geo = BladeGeometry.from_windio(path)
    convention = windio_import_report(doc).arc.convention
    blade = doc["components"]["blade"]
    z_of = _pchip(blade["reference_axis"]["z"])
    chord_of = _pchip(blade["outer_shape"]["chord"])
    caps = _cap_anchors(doc)
    grids = [
        layer["thickness"]["grid"]
        for layer in blade["structure"].get("layers") or ()
        if "cap" in str(layer.get("name", "")).lower() and isinstance(layer.get("thickness"), dict)
    ]
    span = (min(min(g) for g in grids), max(max(g) for g in grids)) if grids else (0.0, 1.0)
    worst = 0.0
    checked = 0
    for s in np.linspace(0.0, 1.0, N_SPAN):
        z = float(z_of(s))
        cut = geo.section_at(z)
        if not span[0] <= s <= span[1]:
            # no cap layer here in the file, so no cap in the section (BG-182)
            assert not cut.walls_of("cap"), s
            continue
        if not END_MARGIN <= s <= 1.0 - END_MARGIN:
            continue
        *_, (_x, upper, lower) = geo.interpolate(z)
        path_, cum = _arc(geo.oml_polyline(z)[:, :2], convention, bool(upper[-1] - lower[-1] > 1e-9))
        for wall in cut.walls_of("cap"):
            anchor = caps[wall.side]
            g0 = np.asarray(anchor["start_nd_arc"]["grid"], float)
            if not g0[0] <= s <= g0[-1]:
                continue
            start = float(np.interp(s, g0, anchor["start_nd_arc"]["values"]))
            end = float(np.interp(s, anchor["end_nd_arc"]["grid"], anchor["end_nd_arc"]["values"]))
            if end == start:
                continue  # no width here in the file
            ends = sorted(_nd_of(path_, cum, p) for p in wall.xy[[0, -1]])
            miss = max(abs(ends[0] - min(start, end)), abs(ends[1] - max(start, end))) * cum[-1]
            worst = max(worst, miss / float(chord_of(s)))
            checked += 1
    assert checked > 0
    assert worst <= CAP_ARC_TOL


@pytest.mark.slow
@pytest.mark.parametrize("path", _cases("rthick"), ids=_ids(_cases("rthick")))
def test_thickness_between_aerofoils_follows_rthick(path):
    doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    geo = BladeGeometry.from_windio(path)
    blade = doc["components"]["blade"]
    z_of = _pchip(blade["reference_axis"]["z"])
    rthick = _pchip(blade["outer_shape"]["rthick"])

    def peak(z):
        *_, (_x, upper, lower) = geo.interpolate(float(z))
        return float(np.max(upper - lower))

    zs = np.array([st.z for st in geo.stations])
    s_of = np.interp  # z -> s through the reference axis table
    s_grid = np.asarray(blade["reference_axis"]["z"]["grid"], float)
    z_grid = np.asarray(blade["reference_axis"]["z"]["values"], float)
    worst = 0.0
    for za, zb in zip(zs[:-1], zs[1:]):
        sa, sb = s_of(za, z_grid, s_grid), s_of(zb, z_grid, s_grid)
        ra, rb = float(rthick(sa)), float(rthick(sb))
        if abs(rb - ra) < 1e-6:
            continue
        ta, tb = peak(za), peak(zb)
        for f in (0.25, 0.5, 0.75):
            s = sa + f * (sb - sa)
            target = ta + (float(rthick(s)) - ra) / (rb - ra) * (tb - ta)
            worst = max(worst, abs(peak(z_of(s)) - target))
    assert worst <= RTHICK_TOL


def _live(block, s: float) -> float:
    grid = np.asarray(block["grid"], float)
    return float(np.interp(s, grid, block["values"])) if grid[0] <= s <= grid[-1] else 0.0


def _is_core(name: str) -> bool:
    text = name.lower()
    return any(w in text for w in ("foam", "filler", "balsa", "sandwich")) or text.endswith("_core")


def _file_gauges(blade, s: float) -> dict:
    """The file's own wall gauges at ``s``: its skin layers (named shell, skin or
    triax) and each side's spar-cap layers added, cores left out, and each web's
    layers added with its core, by web name (a web's core is in its wall, BG-275)."""
    layers = [x for x in blade["structure"].get("layers") or () if not _is_core(str(x.get("name", "")))]
    skin = sum(
        _live(x["thickness"], s)
        for x in layers
        if not x.get("web")
        and any(k in x["name"].lower() for k in ("shell", "skin", "triax"))
        and not x["name"].lower().startswith("dp")
    )
    caps = {}
    for x in layers:
        name = x["name"].lower()
        if x.get("web") or "spar_cap" not in name:
            continue
        side = "suction" if ("_ss" in name or "suction" in name) else "pressure"
        caps[side] = caps.get(side, 0.0) + _live(x["thickness"], s)
    webs = {}
    for x in blade["structure"].get("layers") or ():
        if x.get("web"):
            webs[x["web"]] = webs.get(x["web"], 0.0) + _live(x["thickness"], s)
    return {"skin": skin, "cap": caps, "web": webs}


@pytest.mark.slow
@pytest.mark.parametrize("path", _cases("caps"), ids=_ids(_cases("caps")))
def test_wall_gauges_are_the_files_layers(path):
    doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    geo = BladeGeometry.from_windio(path)
    blade = doc["components"]["blade"]
    z_of = _pchip(blade["reference_axis"]["z"])
    checked = 0
    # between the sample points of the other checks, so no sample sits on the end of a
    # layer's grid, where a layer steps to nothing
    edges = np.linspace(END_MARGIN, 1.0 - END_MARGIN, N_SPAN + 1)
    # the section's webs are named shear_web_<i> in the layout's order of the file's webs
    order = _webs_le_to_te(blade["structure"]) or ()
    for s in 0.5 * (edges[:-1] + edges[1:]):
        want = _file_gauges(blade, float(s))
        cut = geo.section_at(float(z_of(s)))
        for wall in cut.walls:
            if wall.kind == "cap":
                target = want["cap"].get(wall.side, 0.0)
            elif wall.kind == "web":
                i = int(str(wall.region).rsplit("_", 1)[-1])
                target = want["web"].get(order[i], 0.0) if i < len(order) else 0.0
            elif wall.kind == "skin":
                target = want["skin"]
            else:
                continue
            if target <= 0.0:
                continue  # no layer here: the kernel's floor stands in
            assert wall.thickness == pytest.approx(target, rel=GAUGE_RTOL), (s, wall.kind, wall.side)
            checked += 1
    assert checked > 0


def _to_polyline(points: np.ndarray, poly: np.ndarray) -> float:
    """Largest distance from ``points`` to the polyline ``poly``."""
    a, b = poly[:-1], poly[1:]
    d = b - a
    dd = np.maximum(np.einsum("ij,ij->i", d, d), 1e-300)
    worst = 0.0
    for p in points:
        t = np.clip(np.einsum("ij,ij->i", p - a, d) / dd, 0.0, 1.0)
        worst = max(worst, float(np.min(np.linalg.norm(a + t[:, None] * d - p, axis=1))))
    return worst


def _sharpest_turn_deg(points: np.ndarray) -> float:
    d = np.diff(points, axis=0)
    d = d[np.linalg.norm(d, axis=1) > 1e-12]
    a = np.arctan2(d[:, 1], d[:, 0])
    return float(np.degrees(np.max(np.abs((np.diff(a) + np.pi) % (2.0 * np.pi) - np.pi))))


def _outline_cases():
    out = []
    for path in FILES:
        doc = yaml.safe_load(path.read_text(encoding="utf-8"))
        if any("coordinates" in a for a in doc.get("airfoils", ())):
            out.append(path)
    return out


@pytest.mark.slow
@pytest.mark.parametrize("path", _outline_cases(), ids=_ids(_outline_cases()))
def test_outline_at_each_aerofoil_is_the_files_without_a_fold(path):
    from implicit_geometry_kernel.blade.loft.loft_tables import side_curves

    doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    foils = {a["name"]: np.column_stack([a["coordinates"]["x"], a["coordinates"]["y"]]).astype(float)
             for a in doc["airfoils"] if "coordinates" in a}
    geo = BladeGeometry.from_windio(path)
    checked = 0
    for station in geo.stations:
        file_pts = foils.get(station.airfoil.name)
        if file_pts is None:
            continue
        *_, surfaces = geo.interpolate(float(station.z))
        xu, yu, xl, yl = side_curves(surfaces)
        outline = np.vstack([np.column_stack([xu[::-1], yu[::-1]]), np.column_stack([xl[1:], yl[1:]])])
        name = station.airfoil.name
        assert _to_polyline(file_pts, outline) <= OUTLINE_TOL, name
        assert _to_polyline(outline, file_pts) <= OUTLINE_TOL, name
        assert _sharpest_turn_deg(outline) <= _sharpest_turn_deg(file_pts) + TURN_MARGIN_DEG, name
        checked += 1
    assert checked


#: Layer widths read with two numbers of aerofoil points, as a share of the outline. The file writes its arcs to
#: three decimals, so half a unit of the last one is as closely as it places an edge. The chord error of the coarser
#: outline is well under that (1.6e-5 for a circle), so a larger change is a fault of the reader (BG-298, BG-300).
ARC_DECIMALS_TOL = 5e-4


def _layer_widths(path, points):
    from implicit_geometry_kernel.blade import blade_from_windio, layer_extents_from_windio

    geo = blade_from_windio(path, cap_id="between_webs", trailing_edge="pinch", n_airfoil_points=points)
    extents, _ = layer_extents_from_windio(path, geo)
    out = {}
    for s in np.linspace(END_MARGIN, 1.0 - END_MARGIN, 2 * N_SPAN - 1):
        z = float(s) * geo.stations[-1].z
        length = {r.name: float(np.linalg.norm(np.diff(np.asarray(r.points, float)[:, :2], axis=0), axis=1).sum())
                  for r in geo.section_at(z).shell_graph().loop}
        around = sum(length.values())
        for e in extents:
            if e.host in length and e.z_range[0] <= z <= e.z_range[1]:
                key = (e.layer, round(float(s), 3))
                out[key] = out.get(key, 0.0) + length[e.host] * float(np.ptp(e.t_window(z))) / around
    return out


@pytest.mark.slow
@pytest.mark.parametrize("path", _cases("caps"), ids=_ids(_cases("caps")))
def test_layer_widths_do_not_depend_on_the_number_of_aerofoil_points(path):
    coarse, fine = _layer_widths(path, 161), _layer_widths(path, 241)
    assert coarse
    worst = max(set(coarse) | set(fine), key=lambda k: abs(coarse.get(k, 0.0) - fine.get(k, 0.0)))
    assert abs(coarse.get(worst, 0.0) - fine.get(worst, 0.0)) <= ARC_DECIMALS_TOL, worst
