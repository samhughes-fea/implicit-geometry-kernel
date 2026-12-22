"""Mapped loft: identity, zones, web drop, cap flicker, TE wrap, rib faces."""

import os
from pathlib import Path

import numpy as np
import pytest

from implicit_geometry_kernel import (
    Airfoil,
    BladeGeometry,
    Station,
)
from implicit_geometry_kernel.blade.concepts import BladeConcept
from implicit_geometry_kernel.blade.topology import (
    Anchor,
    Region,
    ShellTopologyTemplate,
    WallRegionGraph,
    WebMember,
    place_station_keys,
    rib_cell_polygons_from_samples,
    sample_region_polylines,
    te_opening,
    te_ridge_point,
)
from implicit_geometry_kernel.blade.topology.map_walk import (
    hold_te_blunt,
    te_blunt_flags_for_cuts,
    te_blunt_eps,
    te_blunt_of_cut,
    te_is_blunt,
)
from implicit_geometry_kernel.blade.topology.graph import _cluster_web_members, _regularise_anchors
from implicit_geometry_kernel.blade.topology.map_walk import (
    _chord_fracs,
    _skin_mid_loop,
    _te_corner_indices,
    _te_wrap_arc,
)
from implicit_geometry_kernel.blade.topology.ribs import _template_from_cut


def _geo(key="2D-F-LC-0R", **kwargs):
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
    ]
    kw = dict(pitch_axis=0.3, spar_cap_thickness=0.008, shear_web_thickness=0.004)
    kw.update(kwargs)
    return BladeGeometry(stations, key, 0.004, **kw)


def _templates(geo, zs, n_chord=8):
    cuts = [geo.section_at(float(z)) for z in zs]
    flags = te_blunt_flags_for_cuts(cuts)
    out = []
    samples = []
    for cut, blunt in zip(cuts, flags):
        sg = cut.shell_graph()
        t = _template_from_cut(
            geo.region_graph, cut, float(cut.z), n_chord, te_blunt=blunt,
        )
        out.append(t)
        samples.append(sample_region_polylines(cut, sg, t, geo.region_graph))
    return out, samples


def _assert_keyed_seams(geo, z, n_chord=10):
    cut = geo.section_at(float(z))
    sg = cut.shell_graph()
    t = _template_from_cut(geo.region_graph, cut, float(z), n_chord)
    samples = sample_region_polylines(cut, sg, t, geo.region_graph)
    keys = place_station_keys(
        cut, sg, geo.region_graph, float(z),
        te_blunt=any(b.wrap for b in t.loop),
    )
    su = [b for b in t.loop if b.side == "suction" and not b.wrap]
    pr = [b for b in t.loop if b.side == "pressure" and not b.wrap]
    for chain in (su, pr):
        for a, b in zip(chain, chain[1:]):
            assert a.end == b.start
            assert a.name in samples and b.name in samples
            assert np.allclose(samples[a.name][-1], samples[b.name][0], atol=1e-12)
            assert np.linalg.norm(samples[a.name][-1] - samples[b.name][0]) == 0.0
    loop_vids = {b.start for b in t.loop} | {b.end for b in t.loop}
    assert all(v[0] != "web" for v in t.vertices)
    for web in t.webs:
        assert web.suction in loop_vids and web.pressure in loop_vids
        assert web.suction in t.vertices and web.pressure in t.vertices
        assert web.name in samples
        su_ft = keys[(f"web_{web.index}", "suction")]
        pr_ft = keys[(f"web_{web.index}", "pressure")]
        ends = samples[web.name][0], samples[web.name][-1]
        d00 = np.linalg.norm(ends[0] - su_ft) + np.linalg.norm(ends[1] - pr_ft)
        d01 = np.linalg.norm(ends[0] - pr_ft) + np.linalg.norm(ends[1] - su_ft)
        assert min(d00, d01) == 0.0
        wall = np.vstack([samples[b.name] for b in t.loop if b.name in samples])
        for end in ends:
            assert np.min(np.linalg.norm(wall - end, axis=1)) == 0.0
        if len(samples[web.name]) > 2:
            interior = samples[web.name][1:-1]
            assert not np.all(np.min(np.linalg.norm(wall[:, None] - interior, axis=2), axis=0) == 0.0)
    return t, samples, keys


def _web_kink_deg(pts: np.ndarray) -> float:
    pts = np.asarray(pts, float)
    if len(pts) < 2:
        return 0.0
    axis = pts[-1] - pts[0]
    nrm = float(np.linalg.norm(axis[:2]))
    if nrm < 1e-12:
        return 0.0
    axis = axis[:2] / nrm
    segs = np.diff(pts[:, :2], axis=0)
    lengths = np.linalg.norm(segs, axis=1)
    keep = lengths > 1e-12
    if not np.any(keep):
        return 0.0
    directions = segs[keep] / lengths[keep, None]
    cross = np.abs(directions[:, 0] * axis[1] - directions[:, 1] * axis[0])
    return float(np.degrees(np.arcsin(np.clip(cross, 0.0, 1.0))).max())


def test_conformal_webs_stay_straight_on_5d_stations_07_11():
    """SG-002 analogue: loft sampler must not relocate emitted web feet (csg_mesh 07–11)."""
    geo = _09_geo("5D-F-PA-10R")
    zs = np.linspace(float(geo.stations[0].z), float(geo.stations[-1].z), 16)
    tpls, samples = _templates(geo, zs[6:11], n_chord=8)
    n_webs = 0
    for tmpl, samp in zip(tpls, samples):
        for web in tmpl.webs:
            assert web.name in samp
            n_webs += 1
            worst = _web_kink_deg(samp[web.name])
            assert worst <= 0.05, (
                f"z={tmpl.z:.1f} m {web.name}: conformal web leans {worst:.3f} deg "
                "off its axis — feet were relocated onto chord-fraction skin keys"
            )
    assert n_webs >= 1


def test_te_opening_classifies_ellipse_naca_flatback():
    naca = _geo(web_positions=(0.18, 0.48))
    cut = naca.section_at(4.0)
    pts = _skin_mid_loop(cut.shell_graph(), float(cut.z))
    assert not te_is_blunt(cut, pts)
    assert not te_blunt_of_cut(cut)
    assert te_opening(cut, pts) <= te_blunt_eps(cut)

    stations = [
        Station(0.0, 2.0, Airfoil.ellipse(1.0), pitch_axis=0.5),
        Station(10.0, 1.0, Airfoil.ellipse(1.0), pitch_axis=0.5),
    ]
    ell = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                        shear_web_thickness=0.004, web_positions=(0.25, 0.50), pitch_axis=0.5)
    ecut = ell.section_at(0.0)
    assert te_blunt_of_cut(ecut)
    assert te_opening(ecut, _skin_mid_loop(ecut.shell_graph(), 0.0)) > 0.04 * 2.0

    blunt = Airfoil.naca4("0018").with_te_thickness(0.05, spacing="uniform")
    fb = BladeGeometry(
        [Station(0.0, 2.0, blunt, pitch_axis=0.3), Station(10.0, 1.0, blunt, pitch_axis=0.3)],
        "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
        web_positions=(0.18, 0.48), pitch_axis=0.3,
    )
    fcut = fb.section_at(0.0)
    assert te_blunt_of_cut(fcut)


def _thin_face_blade():
    """A NACA whose trailing face is real and still under the blunt cutoff."""
    foil = Airfoil.naca4("0012").with_te_thickness(0.004, spacing="uniform")
    stations = [
        Station(0.0, 2.0, foil, pitch_axis=0.3),
        Station(10.0, 1.0, foil, pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, "2D-F-LC-0R", 0.004, pitch_axis=0.3,
        spar_cap_thickness=0.008, shear_web_thickness=0.004,
        web_positions=(0.18, 0.48),
    )


def test_a_short_trailing_face_shares_the_midpoint_of_its_corners():
    geo = _thin_face_blade()
    cut = geo.section_at(4.0)
    graph = cut.shell_graph()
    pts = _skin_mid_loop(graph, float(cut.z))
    opening = te_opening(cut, pts)
    assert 1e-4 < opening < te_blunt_eps(cut)
    _i_le, i_su, i_pr = _te_corner_indices(pts, cut)
    assert i_su != i_pr
    ridge = te_ridge_point(pts, cut, i_su, i_pr)
    assert np.allclose(ridge, 0.5 * (pts[i_su] + pts[i_pr]))
    keys = place_station_keys(cut, graph, geo.region_graph, float(cut.z), te_blunt=False)
    assert np.allclose(keys[("te", "suction")], ridge)
    assert np.allclose(keys[("te", "pressure")], ridge)

    flipped = pts[::-1].copy()
    _le, s2, p2 = _te_corner_indices(flipped, cut)
    assert np.linalg.norm(te_ridge_point(flipped, cut, s2, p2) - ridge) < 1e-9

    nudged = pts.copy()
    frac = _chord_fracs(cut, pts)
    loser = i_su if frac[i_su] <= frac[i_pr] else i_pr
    away = pts[loser, :2] - pts[_i_le, :2]
    away = away / max(float(np.linalg.norm(away)), 1e-12)
    nudged[loser, 0] += 1e-9 * away[0]
    nudged[loser, 1] += 1e-9 * away[1]
    _le, s3, p3 = _te_corner_indices(nudged, cut)
    assert np.linalg.norm(te_ridge_point(nudged, cut, s3, p3) - ridge) < 1e-9


def test_a_sharp_ridge_is_the_vertex_and_a_flatback_keeps_both_corners():
    naca = _geo(web_positions=(0.18, 0.48))
    cut = naca.section_at(4.0)
    graph = cut.shell_graph()
    pts = _skin_mid_loop(graph, float(cut.z))
    _i_le, i_su, i_pr = _te_corner_indices(pts, cut)
    keys = place_station_keys(cut, graph, naca.region_graph, float(cut.z), te_blunt=False)
    assert np.allclose(keys[("te", "suction")], pts[i_su])
    assert np.allclose(keys[("te", "pressure")], pts[i_pr])

    blunt = Airfoil.naca4("0018").with_te_thickness(0.05, spacing="uniform")
    fb = BladeGeometry(
        [Station(0.0, 2.0, blunt, pitch_axis=0.3), Station(10.0, 1.0, blunt, pitch_axis=0.3)],
        "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
        web_positions=(0.18, 0.48), pitch_axis=0.3,
    )
    fcut = fb.section_at(0.0)
    fkeys = place_station_keys(
        fcut, fcut.shell_graph(), fb.region_graph, 0.0, te_blunt=True,
    )
    assert np.linalg.norm(fkeys[("te", "suction")] - fkeys[("te", "pressure")]) > 0.04


def test_sampled_skins_end_on_the_shared_ridge():
    geo = _thin_face_blade()
    cut = geo.section_at(4.0)
    graph = cut.shell_graph()
    pts = _skin_mid_loop(graph, float(cut.z))
    _i_le, i_su, i_pr = _te_corner_indices(pts, cut)
    ridge = te_ridge_point(pts, cut, i_su, i_pr)
    template = _template_from_cut(geo.region_graph, cut, float(cut.z), 8, te_blunt=False)
    sampled = sample_region_polylines(cut, graph, template, geo.region_graph)
    assert "te_su" in sampled and "te_pr" in sampled
    assert np.allclose(sampled["te_su"][-1], ridge)
    assert np.allclose(sampled["te_pr"][-1], ridge)


def test_hold_te_blunt_hysteresis():
    assert hold_te_blunt([2.0, 0.8, 0.4, 0.2, 1.2], 1.0) == [
        True, False, False, False, True,
    ]
    assert hold_te_blunt([0.2, 0.9, 1.1], 1.0) == [False, False, True]
    assert hold_te_blunt([1.1, 1.0, 0.9], 1.0) == [True, False, False]


def test_catalogue_2df_consecutive_loop_keys_shared():
    _assert_keyed_seams(_geo(web_positions=(0.18, 0.48)), 4.0)


def test_catalogue_0a_and_1cf_seams():
    _assert_keyed_seams(_geo("0A-LC-0R"), 3.0)
    _assert_keyed_seams(_geo("1C-F-LC-0R", web_positions=(0.30,)), 3.0)


def test_ellipse_root_taper_seams():
    stations = [
        Station(0.0, 2.0, Airfoil.ellipse(1.0), pitch_axis=0.5),
        Station(4.0, 1.6, Airfoil.naca4("0018"), pitch_axis=0.3),
        Station(10.0, 1.0, Airfoil.naca4("0012"), pitch_axis=0.3),
    ]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                        shear_web_thickness=0.004, web_positions=(0.25, 0.50), pitch_axis=0.3)
    _assert_keyed_seams(geo, 0.0)
    _assert_keyed_seams(geo, 5.0)


def test_blade_concept_authors_same_key_graph_as_layout():
    concept = BladeConcept("2D-F-LC-0R")
    authored = concept.region_graph()
    direct = WallRegionGraph.from_section_layout("2D-F-LC-0R")
    assert tuple(r.name for r in authored.regions) == tuple(r.name for r in direct.regions)
    assert tuple(a.name for a in authored.anchors) == tuple(a.name for a in direct.anchors)
    t = ShellTopologyTemplate.from_region_graph(authored, 1.0, n_chord=6)
    su = [b for b in t.loop if b.side == "suction" and not b.wrap]
    for a, b in zip(su, su[1:]):
        assert a.end == b.start


def test_family_c_template_has_pad_patches_and_inter_pad_bay():
    graph = WallRegionGraph.from_section_layout("2C-F-LC-0R")
    t = ShellTopologyTemplate.from_region_graph(graph, 0.0, n_chord=6)
    su = [b for b in t.loop if b.side == "suction" and not b.wrap]
    caps = [b.name for b in su if b.name.startswith("cap_")]
    bays = [b.name for b in su if b.name.startswith("bay_")]
    assert len(caps) == 4
    assert bays
    for a, b in zip(su, su[1:]):
        assert a.end == b.start


def test_synthetic_windio_keyed_sampler():
    z_of_s = np.column_stack([[0.0, 1.0], [0.0, 10.0]])
    structure = {
        "webs": [
            {"name": "w0", "start_nd_arc": {"grid": [0.0, 1.0], "values": [0.3, 0.3]},
             "end_nd_arc": {"grid": [0.0, 1.0], "values": [0.7, 0.7]}},
            {"name": "w1", "start_nd_arc": {"grid": [0.0, 1.0], "values": [0.2, 0.2]},
             "end_nd_arc": {"grid": [0.0, 1.0], "values": [0.8, 0.8]}},
        ],
        "layers": [
            {"name": "Shell_skin",
             "start_nd_arc": {"grid": [0.0, 1.0], "values": [0.0, 0.0]},
             "end_nd_arc": {"grid": [0.0, 1.0], "values": [1.0, 1.0]},
             "thickness": {"grid": [0.0, 1.0], "values": [0.004, 0.003]}},
        ],
    }
    graph = WallRegionGraph.from_windio_structure(structure, z_of_s)
    geo = _geo(web_positions=(0.18, 0.48), region_graph=graph)
    _assert_keyed_seams(geo, 2.0)


def test_sharp_te_has_no_wrap_branch():
    t, samples, keys = _assert_keyed_seams(_geo(web_positions=(0.18, 0.48)), 4.0)
    assert next((b for b in t.loop if b.wrap), None) is None
    assert "te" not in samples
    a, b = keys[("te", "suction")], keys[("te", "pressure")]
    assert float(np.linalg.norm(a - b)) < 1e-6 * 2.0


def test_ellipse_root_omits_fat_te_wrap():
    stations = [
        Station(0.0, 2.0, Airfoil.ellipse(1.0), pitch_axis=0.5),
        Station(10.0, 1.0, Airfoil.naca4("0012"), pitch_axis=0.3),
    ]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                        shear_web_thickness=0.004, web_positions=(0.25, 0.50), pitch_axis=0.3)
    t, samples, keys = _assert_keyed_seams(geo, 0.0, n_chord=12)
    wrap = next(b for b in t.loop if b.wrap)
    assert wrap.name in samples
    a, b = keys[("te", "suction")], keys[("te", "pressure")]
    assert float(np.linalg.norm(a - b)) > 0.04 * 2.0


def test_le_te_loop_still_holds_web_keys_on_skin():
    graph = WallRegionGraph(
        anchors=(Anchor("le", 0.0), Anchor("te", 1.0), Anchor("web_0", 0.25), Anchor("web_1", 0.55)),
        regions=(
            Region("te", "te", "te", False, "te", wrap=True),
            Region("le_su", "le", "te", False, "suction"),
            Region("le_pr", "le", "te", False, "pressure"),
        ),
        webs=(WebMember(0, 0.25, name="fore_web"), WebMember(1, 0.55, name="rear_web")),
    )
    geo = _geo(web_positions=(0.25, 0.55), region_graph=graph)
    t, samples, _keys = _assert_keyed_seams(geo, 3.0, n_chord=12)
    assert "te" not in samples
    assert next((b for b in t.loop if b.wrap), None) is None
    names = {b.name for b in t.loop}
    assert "le_su" in names
    assert any(n.startswith("bay_") or n.startswith("te_") for n in names)
    wall = np.vstack([samples[b.name] for b in t.loop if b.name in samples])
    for web in t.webs:
        for end in (samples[web.name][0], samples[web.name][-1]):
            assert np.min(np.linalg.norm(wall - end, axis=1)) == 0.0


def test_09_5d_foil_stations_have_no_te_spur():
    geo = _09_geo("5D-F-PA-10R")
    for z in (3.2, 4.0):
        t, samples, _keys = _assert_keyed_seams(geo, z)
        assert next((b for b in t.loop if b.wrap), None) is None
        assert "te" not in samples
        assert "te_su" in samples and "te_pr" in samples
        assert any(b.side == "suction" and b.name in samples for b in t.loop)
        assert any(b.side == "pressure" and b.name in samples for b in t.loop)
        oml = np.asarray(geo.oml_polyline(float(z)), float)
        te_x = float(np.max(oml[:, 0]))
        chord = float(geo.section_at(float(z)).chord)
        xs = np.concatenate([np.asarray(p, float)[:, 0] for p in samples.values() if len(p)])
        assert float(np.max(xs)) <= te_x + 1e-3 * chord


def test_09_te_wrap_held_without_flicker():
    geo = _09_geo("2D-F-PA-10R")
    zs = np.linspace(0.0, 12.0, 41)
    tpls, samples = _templates(geo, zs, n_chord=8)
    flags = [any(b.wrap for b in t.loop) for t in tpls]
    n_flip = sum(a != b for a, b in zip(flags, flags[1:]))
    assert n_flip <= 1
    if True in flags and False in flags:
        i = flags.index(False)
        assert all(flags[:i]) and not any(flags[i:])
    for wrap_on, samp in zip(flags, samples):
        if wrap_on:
            assert "te" in samp
        else:
            assert "te" not in samp


def test_catalogue_2df_te_trace_is_smooth():
    tpls, samples = _templates(_geo(web_positions=(0.18, 0.48)), np.linspace(0.0, 10.0, 21), n_chord=8)
    tes = np.array([s["te_pr"][-1, :2] for s in samples])
    jumps = np.linalg.norm(np.diff(tes, axis=0), axis=1)
    assert float(np.max(jumps)) < 0.25


def test_te_corners_stop_at_the_flatback():
    """A chordwise run inside the trailing band is the skin, not the flatback."""
    from types import SimpleNamespace

    pts = np.array([
        [0.0, 0.0, 0.0],
        [0.5, 0.10, 0.0],
        [0.996, 0.022, 0.0],
        [1.0, 0.02, 0.0],
        [1.0, -0.02, 0.0],
        [0.996, -0.02, 0.0],
        [0.5, -0.10, 0.0],
    ])
    cut = SimpleNamespace(twist=0.0, offset=(0.0, 0.0), chord=1.0, pitch_axis=0.3)
    _i_le, i_su, i_pr = _te_corner_indices(pts, cut)
    assert pts[i_su, 1] == pytest.approx(0.02)
    assert pts[i_pr, 1] == pytest.approx(-0.02)
    i_te = int(np.argmax(_chord_fracs(cut, pts)))
    arc = _te_wrap_arc(pts, pts[i_su], pts[i_pr], _i_le, i_te)
    assert arc is not None
    assert not any(np.allclose(p[:2], [0.996, -0.02]) for p in arc)
    across = arc[:, 1] - arc[0, 1]
    assert np.all(np.diff(across) <= 1e-12)


def test_flatback_wrap_is_monotone_and_does_not_jump():
    blunt = Airfoil.naca4("0018").with_te_thickness(0.05, spacing="uniform")
    stations = [
        Station(0.0, 4.0, blunt, pitch_axis=0.3),
        Station(10.0, 3.0, blunt, pitch_axis=0.3),
    ]
    geo = BladeGeometry(
        stations, "2D-F-LC-0R", 0.04,
        spar_cap_thickness=0.02, shear_web_thickness=0.01,
        web_positions=(0.25, 0.55), pitch_axis=0.3,
    )
    lengths = []
    for z in (4.0, 4.5):
        cut = geo.section_at(float(z))
        pts = _skin_mid_loop(cut.shell_graph(), float(cut.z))
        i_le, i_su, i_pr = _te_corner_indices(pts, cut)
        i_te = int(np.argmax(_chord_fracs(cut, pts)))
        arc = _te_wrap_arc(pts, pts[i_su], pts[i_pr], i_le, i_te)
        assert arc is not None and len(arc) >= 2
        steps = np.linalg.norm(np.diff(arc[:, :2], axis=0), axis=1)
        assert np.all(steps > 1e-9)
        axis = pts[i_pr, :2] - pts[i_su, :2]
        progress = (arc[:, :2] - pts[i_su, :2]) @ axis
        assert np.all(np.diff(progress) >= -1e-9)
        lengths.append(float(np.sum(steps)))
    assert abs(lengths[1] - lengths[0]) / max(lengths) < 0.10


def _iea15_yaml() -> Path | None:
    env = os.environ.get("PRIVATE_DATA_DIR")
    roots = ([Path(env)] if env else []) + [
        Path(__file__).resolve().parents[1] / "private_data",
    ]
    for path in roots:
        yaml = path / "wind" / "iea15" / "IEA-15-240-RWT.yaml"
        if yaml.is_file():
            return yaml
    return None


@pytest.mark.skipif(_iea15_yaml() is None, reason="private blade data not cloned")
def test_iea15_flatback_wrap_is_monotone_near_16_percent():
    import runpy

    root = Path(__file__).resolve().parents[1]
    ns = runpy.run_path(str(root / "examples" / "_shared" / "private_data.py"))
    _name, geo, _z = ns["load_windio"](_iea15_yaml())
    span = float(geo.stations[-1].z)
    lengths = []
    for frac in (0.163, 0.169, 0.180):
        cut = geo.section_at(frac * span)
        pts = _skin_mid_loop(cut.shell_graph(), float(cut.z))
        i_le, i_su, i_pr = _te_corner_indices(pts, cut)
        i_te = int(np.argmax(_chord_fracs(cut, pts)))
        arc = _te_wrap_arc(pts, pts[i_su], pts[i_pr], i_le, i_te)
        assert arc is not None and len(arc) >= 2
        steps = np.linalg.norm(np.diff(arc[:, :2], axis=0), axis=1)
        assert np.all(steps > 1e-9)
        axis = pts[i_pr, :2] - pts[i_su, :2]
        progress = (arc[:, :2] - pts[i_su, :2]) @ axis
        assert np.all(np.diff(progress) >= -1e-9)
        lengths.append(float(np.sum(steps)))
    for left, right in zip(lengths, lengths[1:]):
        assert abs(right - left) / max(left, right) < 0.10


def test_flatback_te_wrap_samples_skin_arc():
    blunt = Airfoil.naca4("0018").with_te_thickness(0.05, spacing="uniform")
    stations = [
        Station(0.0, 2.0, blunt, pitch_axis=0.3),
        Station(10.0, 1.0, blunt, pitch_axis=0.3),
    ]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                        shear_web_thickness=0.004, web_positions=(0.18, 0.48), pitch_axis=0.3)
    t, samples, keys = _assert_keyed_seams(geo, 4.0, n_chord=12)
    su, pr = keys[("te", "suction")], keys[("te", "pressure")]
    assert float(np.linalg.norm(su - pr)) > 1e-4
    wrap = next(b for b in t.loop if b.wrap)
    assert wrap.name in samples
    ends = samples[wrap.name][0], samples[wrap.name][-1]
    d00 = np.linalg.norm(ends[0] - su) + np.linalg.norm(ends[1] - pr)
    d01 = np.linalg.norm(ends[0] - pr) + np.linalg.norm(ends[1] - su)
    assert min(d00, d01) == pytest.approx(0.0, abs=1e-12)


def test_te_plug_web_is_omitted_from_template():
    graph = WallRegionGraph(
        anchors=(Anchor("le", 0.0), Anchor("te", 1.0), Anchor("web_0", 0.25), Anchor("web_te", 0.99)),
        regions=(
            Region("te", "te", "te", False, "te", wrap=True),
            Region("le_su", "le", "web_0", False, "suction"),
            Region("te_su", "web_0", "te", False, "suction"),
            Region("le_pr", "le", "web_0", False, "pressure"),
            Region("te_pr", "web_0", "te", False, "pressure"),
        ),
        webs=(WebMember(0, 0.25, name="fore_web"), WebMember(1, 0.99, name="web_te")),
    )
    t = ShellTopologyTemplate.from_region_graph(graph, 1.0, n_chord=6)
    assert [w.name for w in t.webs] == ["fore_web"]


def _ptset(pts) -> set[tuple]:
    return {tuple(np.round(np.asarray(p, float), 9)) for p in pts}


def test_rib_ngons_use_loft_skin_and_web_nodes():
    geo = _geo(web_positions=(0.18, 0.48))
    tpls, samples = _templates(geo, [10.0], n_chord=8)
    rings = rib_cell_polygons_from_samples(tpls[0], samples[0], "tip_closure")
    assert rings
    assert all(len(ring) > 4 for _n, ring in rings)
    tmpl, samp = tpls[0], samples[0]
    from implicit_geometry_kernel.blade.topology.map import _key_name
    from implicit_geometry_kernel.blade.topology.ribs import _group_skin_branches

    web_keys = {_key_name(w.suction) for w in tmpl.webs}
    su_g = _group_skin_branches(
        [b for b in tmpl.loop if b.side == "suction" and not b.wrap], web_keys)
    pr_g = _group_skin_branches(
        [b for b in tmpl.loop if b.side == "pressure" and not b.wrap], web_keys)
    for k, ((sbs, pbs), (_name, ring)) in enumerate(zip(zip(su_g, pr_g), rings)):
        wanted = set()
        for b in (*sbs, *pbs):
            if b.name in samp:
                wanted |= _ptset(samp[b.name])
        aft = next((w for w in tmpl.webs if w.suction == sbs[-1].end or w.pressure == sbs[-1].end), None)
        fwd = next((w for w in tmpl.webs if w.suction == sbs[0].start or w.pressure == sbs[0].start), None)
        if aft is not None and aft.name in samp:
            wanted |= _ptset(samp[aft.name])
        if fwd is not None and fwd.name in samp:
            wanted |= _ptset(samp[fwd.name])
        wrap = next((b for b in tmpl.loop if b.wrap), None)
        if wrap is not None and wrap.name in samp and _key_name(sbs[-1].end) == "te":
            wanted |= _ptset(samp[wrap.name])
        got = _ptset(ring)
        assert wanted <= got, (k, sorted(wanted - got)[:4])
    if len(tmpl.webs) and tmpl.webs[0].name in samp and len(rings) >= 2:
        interior = np.asarray(samp[tmpl.webs[0].name], float)[len(samp[tmpl.webs[0].name]) // 2]
        hit = [_ptset(r) for _n, r in rings]
        n_hit = sum(tuple(np.round(interior, 9)) in s for s in hit)
        assert n_hit == 2


def _barycentric(tri: np.ndarray, n: int = 4) -> np.ndarray:
    pts = []
    for i in range(n + 1):
        for j in range(n + 1 - i):
            k = n - i - j
            pts.append((i * tri[0] + j * tri[1] + k * tri[2]) / n)
    return np.asarray(pts)


def _09_stations():
    s = 12.0 / 20.0
    root, foil = Airfoil.ellipse(1.0), Airfoil.naca4("0024")
    return [
        Station(0.0 * s, 1.80 * s, root, twist=12.0, pitch_axis=0.50),
        Station(1.0 * s, 1.88 * s, Airfoil.blend(root, foil, 0.15, spacing="uniform"), twist=11.5, pitch_axis=0.47),
        Station(2.5 * s, 2.05 * s, Airfoil.blend(root, foil, 0.50, spacing="uniform"), twist=10.0, pitch_axis=0.40),
        Station(4.0 * s, 2.28 * s, Airfoil.blend(root, foil, 0.85, spacing="uniform"), twist=8.8, pitch_axis=0.33),
        Station(5.0 * s, 2.40 * s, foil, twist=8.0, pitch_axis=0.30),
        Station(6.5 * s, 2.20 * s, Airfoil.naca4("0022"), twist=6.5, pitch_axis=0.30),
        Station(8.5 * s, 1.85 * s, Airfoil.naca4("0020"), twist=4.8, pitch_axis=0.30),
        Station(11.0 * s, 1.50 * s, Airfoil.naca4("0018"), twist=2.8, pitch_axis=0.30),
        Station(14.0 * s, 1.10 * s, Airfoil.naca4("0015"), twist=1.0, pitch_axis=0.30),
        Station(17.0 * s, 0.90 * s, Airfoil.naca4("0013"), twist=-0.6, pitch_axis=0.30),
        Station(20.0 * s, 0.75 * s, Airfoil.naca4("0012"), twist=-2.0, pitch_axis=0.30),
    ]


def _09_geo(key: str) -> BladeGeometry:
    st = _09_stations()
    sc = 12.0 / 20.0
    return BladeGeometry.from_concept(
        BladeConcept(key), st, 0.004 * sc,
        spar_cap_thickness=0.008 * sc, shear_web_thickness=0.004 * sc,
        pitch_axis=([sta.z for sta in st], [sta.pitch_axis for sta in st]),
    )


@pytest.mark.parametrize("key", ["4D-F-PA-10R", "5D-F-PA-10R"])
def test_interrupted_aft_face_keeps_web_bays_conforming_through_max_chord(key):
    """BG-127: a new web covers part of the round aft arc before it physically pinches."""
    from implicit_geometry_kernel.mesh import shell_mesh

    geo = _09_geo(key)
    zs = [0.0, 0.078, 0.16, 0.4, 0.8, 1.15, 1.2, 1.5, 1.8, 2.0, 2.24, 2.45, 2.8, 2.84, 3.0, 6.6, 10.2, 10.28, 12.0]
    # strict checks shared skin/web/rib nodes, actual foot offsets and signed Jacobians.
    mesh = shell_mesh(geo, h=0.08, zs=zs, strict=True)
    feet = {(line.member, line.key[2]): line for line in mesh.skeleton if line.kind == "junction"}
    for (web, _end), line in feet.items():
        if line.node[0] < 0 or not line.held[0]:
            continue
        first = next(j for j, nid in enumerate(line.node) if nid >= 0 and not line.held[j])
        seed = mesh.stations[first]
        assert web not in {w.name for w in geo.section_at(seed - 5e-6).shell_graph().webs}
    # The cylinder and the airfoil have different active web sets. On both
    # sides a patch uses the actual longitudinal edge of EACH bounding web.
    for z in (0.0, 2.8):
        j = mesh.stations.index(z)
        webs = [w.name for w in geo.section_at(z).shell_graph().webs]
        for side in ("suction_surface", "pressure_surface"):
            patches = {}
            for i, name in enumerate(mesh.name):
                if mesh.bay[i] == j and mesh.side[i] == side and ":between:" in name:
                    host, pair = name.split(":between:")
                    assert host == mesh.partition[i]
                    edges = patches.setdefault(pair, set())
                    elem = mesh.elements[i]
                    edges.update(tuple(sorted(edge)) for edge in zip(elem, elem[1:] + elem[:1]))
            assert set(patches) == {":".join(sorted(pair)) for pair in zip(webs, webs[1:])}
            for pair, edges in patches.items():
                for web in pair.split(":"):
                    assert any(tuple(sorted(feet[web, end].node[j:j + 2])) in edges for end in (0, 1))
    skin = [i for i, (surface, e) in enumerate(zip(mesh.surface, mesh.elements))
            if surface == "skin" and len(e) == 4 and mesh.z0[i] < 3.0]
    quality = mesh.element_quality[skin]
    assert quality["angle_min"].min() > 50.0
    assert quality["angle_max"].max() < 130.0
    # An ended aft web frees space in the surviving bay. Sampling an 80-mm
    # strip outboard catches ghost columns squeezed together along the tip.
    outboard = [i for i, surface in enumerate(mesh.surface) if surface == "skin" and mesh.z0[i] == 10.2]
    assert np.percentile(mesh.element_quality["aspect"][outboard], 95) < 100.0


@pytest.mark.parametrize(("key", "aspect95_limit"), [("4D-F-PA-10R", 15), ("5D-F-PA-10R", 9)])
def test_secondary_web_ends_bound_the_actual_aft_skin_patches(key, aspect95_limit):
    """A web absent at both ends of the blade needs two geometric mesh stations."""
    from implicit_geometry_kernel.mesh import shell_mesh

    geo = _09_geo(key)
    mesh = shell_mesh(geo, h=0.08, strict=True)
    zs = np.asarray(mesh.stations)
    web_bays = {}
    for j, surface, part in zip(mesh.bay, mesh.surface, mesh.partition):
        if surface == "web":
            web_bays.setdefault(part, set()).add(j)
    primary = {w.name for w in geo.section_at(zs[0]).shell_graph().webs}
    feet = {(line.member, line.key[2]): line for line in mesh.skeleton if line.kind == "junction"}
    for web in web_bays.keys() - primary:
        bays = web_bays[web]
        start, stop = min(bays), max(bays) + 1
        assert bays == set(range(start, stop))
        # Each skin guide ends at its own real foot. Check every row on the
        # way to the root, including the narrow aft arcs before either web enters.
        for end in (0, 1):
            line = feet[web, end]
            assert all(n >= 0 for n in line.node[:start + 1])
            assert all(line.held[:start]) and not line.held[start]
            fractions = [_chord_fracs(geo.section_at(z), mesh.nodes[[nid]])[0]
                         for z, nid in zip(zs[:start + 1], line.node)]
            np.testing.assert_allclose(fractions, fractions[-1], rtol=0, atol=1e-8)
        # Probe either side of the actual first/last web row. Picking a
        # nearby regular mesh station would move the termination with h.
        for j, direction in ((start, 1), (stop, -1)):
            for sign in (-1, 1):
                probe = zs[j] + sign * direction * 5e-6
                live = {w.name for w in geo.section_at(probe).shell_graph().webs}
                assert (web in live) == (sign == 1)
        for side in ("suction_surface", "pressure_surface"):
            named = {j for j, name, host in zip(mesh.bay, mesh.name, mesh.side)
                     if host == side and ":between:" in name and web in name.split(":between:")[1].split(":")}
            assert named == bays
    assert web_bays.keys() - primary
    # Gallery resolution, on the aft quarter of the chord from root to maximum
    # chord. Inverted-element checks alone passed the original crowded mesh.
    aft = []
    is_quad = np.array([s == "skin" and len(e) == 4 for s, e in zip(mesh.surface, mesh.elements)])
    bay = np.asarray(mesh.bay)
    z_max_chord = max(geo.stations, key=lambda s: s.chord).z
    for j in np.flatnonzero(zs < z_max_chord):
        selected = np.flatnonzero(is_quad & (bay == j))
        centers = mesh.nodes[np.array([mesh.elements[i] for i in selected])].mean(axis=1)
        aft.extend(selected[_chord_fracs(geo.section_at(zs[j]), centers) > 0.75])
    q = mesh.element_quality[aft]
    assert min(q["angle_min"].min(), 180 - q["angle_max"].max()) > 60
    assert np.percentile(q["aspect"], 95) < aspect95_limit
    # On the seed the cap can reach the TE vertex on one side. The exposed
    # opposite arc still has a closure and the entering web retains both feet.
    first = min(min(bays) for web, bays in web_bays.items() if web not in primary)
    cut = geo.section_at(zs[first])
    assert cut._te_measures.closure
    assert any(r.name == "trailing_edge_closure" for r in cut.shell_graph().loop)


def test_cluster_keeps_pa_lattice_on_cylinder():
    webs = tuple(WebMember(i, 0.2 * (i + 1), name=f"web_{i}") for i in range(4))
    out = _cluster_web_members(webs, 0.0, min_sep=0.08, t_c=1.0)
    assert [w.index for w in out] == [0, 1, 2, 3]


def test_regularise_keeps_web_over_nearby_cap():
    got = _regularise_anchors(
        (("le", 0.0), ("cap_lo", 0.2469), ("web_0", 0.2488), ("te", 1.0)),
        te_arc=0.03, min_gap=0.002,
    )
    names = [n for n, _ in got]
    assert "web_0" in names
    assert "cap_lo" not in names


def test_te_wrap_arc_includes_oml_ridge():
    th = np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False)
    pts = np.stack([np.cos(th), np.sin(th), np.zeros_like(th)], axis=1)
    i_le = int(np.argmin(pts[:, 0]))
    i_te = int(np.argmax(pts[:, 0]))
    a = pts[(i_te + 2) % 36]
    b = pts[(i_te - 2) % 36]
    arc = _te_wrap_arc(pts, a, b, i_le, i_te)
    assert arc is not None
    assert any(np.allclose(p, pts[i_te]) for p in arc)


def test_09_pa_4d_loft_keeps_live_webs_on_cylinder():
    geo = _09_geo("4D-F-PA-10R")
    zs = (0.0, 0.3, 0.6, 1.5)
    _tpls, samples = _templates(geo, zs, n_chord=8)
    for z, samp in zip(zs, samples):
        cut = geo.section_at(float(z))
        live = {int(n.rsplit("_", 1)[1]) for n in samp if n.startswith("web_")}
        expected = set(range(4)) - set(cut.dropped_web_indices)
        assert live == expected, (z, live, expected, cut.dropped_web_indices)


def test_09_pa_4d_loft_tracks_pitch_offset_not_catalogue():
    geo = _09_geo("4D-F-PA-10R")
    z_mid = 3.0
    cut = geo.section_at(z_mid)
    authored = geo.region_graph.webs[0].at(z_mid)
    expect = float(cut.pitch_axis) + float(geo._web_x_from_pitch[0]) / float(cut.chord)
    assert authored == pytest.approx(expect, abs=1e-6)
    assert authored < 0.20
    _tpls, samples = _templates(geo, [z_mid], n_chord=8)
    assert "web_0" in samples[0]
    root = geo.section_at(0.0)
    assert 3 in root.dropped_web_indices
    assert 3 not in cut.dropped_web_indices
    _t0, s0 = _templates(geo, [0.0], n_chord=8)
    assert "web_3" not in s0[0]
    assert "web_3" in samples[0]


def _assert_all_quad_and_shared(faces, samples):
    """A web onset or drop band is all quads and uses every skin node of both stations."""
    assert all(len(f) == 4 for _n, f, _c in faces)
    used = {tuple(np.round(p, 9)) for _n, f, _c in faces for p in f}
    for smp in samples:
        skin = {tuple(np.round(p, 9)) for name, pts in smp.items() if not name.startswith("web")
                for p in np.asarray(pts, float)}
        assert skin <= used


def test_09_pa_loft_keeps_surviving_web_index():
    geo = _09_geo("2D-F-PA-10R")
    zs = np.linspace(0.0, 12.0, 21)
    tpls, samples = _templates(geo, zs, n_chord=8)
    for z, samp in zip(zs, samples):
        cut = geo.section_at(float(z))
        names = set(samp)
        for i in (0, 1):
            label = f"web_{i}"
            if i in cut.dropped_web_indices:
                assert label not in names, (z, names, cut.dropped_web_indices)
            else:
                assert label in names, (z, names, cut.dropped_web_indices)


def test_09_le_loft_tracks_web_indices():
    geo = _09_geo("2D-F-LE-10R")
    zs = np.linspace(0.0, 12.0, 21)
    _tpls, samples = _templates(geo, zs, n_chord=8)
    for z, samp in zip(zs, samples):
        cut = geo.section_at(float(z))
        names = set(samp)
        for i in (0, 1):
            label = f"web_{i}"
            if i in cut.dropped_web_indices:
                assert label not in names, (z, names, cut.dropped_web_indices)
            else:
                assert label in names, (z, names, cut.dropped_web_indices)


@pytest.mark.parametrize("key", [
    "0A-LC-0R", "0B-LC-0R", "1B-F-LC-10R", "2A-F-LC-10R", "2C-F-LC-10R", "2D-CN-LC-10R",
])
def test_09_extra_keys_build(key):
    geo = _09_geo(key)
    assert float(geo.stations[-1].z) == pytest.approx(12.0)
    cut = geo.section_at(3.0)
    assert cut is not None


@pytest.mark.parametrize("key,z,n_patches", [
    ("2A-F-LC-10R", 6.0, 3),
    ("2C-F-LC-10R", 6.0, 3),
    ("2D-F-LC-10R", 6.0, 3),
    ("1B-F-LC-10R", 6.0, 2),
    ("2D-F-PA-10R", 6.0, 3),
])
def test_rib_patches_split_only_at_live_webs(key, z, n_patches):
    from implicit_geometry_kernel.blade.stations import TransverseMember

    geo = _09_geo(key)
    tpls, samples = _templates(geo, [z], n_chord=8)
    member = next((m for m in geo.transverse if str(m.name).startswith("rib")),
                  TransverseMember("rib", z, 0.01))
    rings = rib_cell_polygons_from_samples(tpls[0], samples[0], member)
    assert len(tpls[0].webs) + 1 == n_patches
    assert len(rings) == n_patches
    if key == "2C-F-LC-10R":
        n_su = sum(1 for b in tpls[0].loop if b.side == "suction" and not b.wrap)
        assert n_su > n_patches


def test_rib_patches_follow_dropped_pa_webs():
    geo = _09_geo("2D-F-PA-10R")
    tpls, samples = _templates(geo, [11.5], n_chord=8)
    rings = rib_cell_polygons_from_samples(tpls[0], samples[0], "rib_tip")
    assert len(rings) == len(tpls[0].webs) + 1


def test_rib_patches_zero_webs_one_ring():
    from implicit_geometry_kernel.blade.stations import TransverseMember

    geo = _09_geo("0B-LC-0R")
    tpls, samples = _templates(geo, [6.0], n_chord=8)
    assert tpls[0].webs == ()
    n_su = sum(1 for b in tpls[0].loop if b.side == "suction" and not b.wrap)
    assert n_su > 1
    rings = rib_cell_polygons_from_samples(
        tpls[0], samples[0], TransverseMember("rib_x", 6.0, 0.01))
    assert len(rings) == 1
    assert rings[0][0] == "rib_x"


def test_09_3df_le_tip_anchors_one_web():
    cut = _09_geo("3D-F-LE-10R").section_at(12.0)
    assert len(cut.walls_of("web")) >= 1
    cut_pa = _09_geo("3D-F-PA-10R").section_at(12.0)
    assert len(cut_pa.walls_of("web")) >= 1

