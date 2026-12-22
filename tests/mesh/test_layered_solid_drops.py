"""A layer that stops along the span in the layered solid (decision 0050 rule 7).

The geometry's thickness law gives the ramp; ``layers=`` says which sub-layer stops and
where. Its elements end on a face at the drop station, the sub-layers inside it follow
the ramp back onto the ones outside it, the wedge between them is left open, and past
the ramp the two share their nodes. A skin or a cap keeps its outer mould line; a web
stays on its mid-line and both its faces move.
"""

from collections import Counter

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import solid_regions
from implicit_geometry_kernel.mesh import SpanLayer, TopologyChangeError, layered_solid_mesh

H = 0.08
Z_DROP, RAMP = 1.5, 0.5
ZS = [0.5, 1.0, 1.5, 2.0, 2.5]
PLY = 0.001
_HEX_FACES = ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
_WEDGE_FACES = ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))


def _skin(z: float) -> float:
    """4 mm, less one ply over the ramp after the drop station."""
    return 0.004 - PLY * min(max((z - Z_DROP) / RAMP, 0.0), 1.0)


def _blade(layout: str = "2D-F-LC-0R"):
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(4.0, 1.0, af, pitch_axis=0.3)]
    return BladeGeometry(stations, layout, _skin, 0.008, 0.002, pitch_axis=0.3, trailing_edge="pinch")


def _layers(geo, dropped: int, z_end: float = Z_DROP):
    """Three sub-layers of every skin layer, innermost first; ``dropped`` is the 1 mm one that stops."""
    graph = geo.section_at(1.0).shell_graph()
    keys = sorted({key for run in graph.loop for key in run.layers if key.startswith("skin_")})
    thick = [0.0015, 0.0015, 0.0015]
    thick[dropped] = PLY
    return {key: [SpanLayer(t, (0.0, z_end) if j == dropped else None) for j, t in enumerate(thick)] for key in keys}


def _area(geo, z: float) -> float:
    return sum(r.area for r in solid_regions(geo.section_at(z)))


@pytest.fixture(scope="module", params=[(0, 1), (1, 2), (2, 1)], ids=["innermost", "middle-quadratic", "outermost"])
def dropped(request):
    which, order = request.param
    geo = _blade()
    return geo, which, layered_solid_mesh(geo, h=H, zs=ZS, order=order, layers=_layers(geo, which))


def test_the_layer_ends_on_a_face_at_its_drop_station(dropped):
    geo, which, mesh = dropped
    keys = set(_layers(geo, which))
    sub = np.asarray(mesh.section.sublayer)[mesh.section_element]
    own = np.array([lay in keys and s == which for lay, s in zip(mesh.layer, sub)])
    assert set(np.asarray(mesh.bay)[own]) == {0, 1}            # only up to z = 1.5
    assert np.all(mesh.min_jacobian() > 0.0)
    # its faces on the drop station's plane are free: nothing is joined to them
    count: Counter = Counter()
    for el, kind in zip(mesh.elements, mesh.kinds):
        for f in (_HEX_FACES if kind.startswith("Hex") else _WEDGE_FACES):
            count[tuple(sorted(int(el[i]) for i in f))] += 1
    assert set(count.values()) <= {1, 2}
    k_drop = ZS.index(Z_DROP)
    ends = 0
    for e in np.flatnonzero(own & (np.asarray(mesh.bay) == k_drop - 1)):
        el, kind = mesh.elements[e], mesh.kinds[e]
        for f in (_HEX_FACES if kind.startswith("Hex") else _WEDGE_FACES):
            ids = [int(el[i]) for i in f]
            if all(int(mesh.node_station[i]) == k_drop for i in ids):
                assert count[tuple(sorted(ids))] == 1
                ends += 1
    assert ends == int(np.sum(own & (np.asarray(mesh.bay) == k_drop - 1)))


def test_the_ramp_leaves_the_pocket_open_and_the_rest_is_filled(dropped):
    geo, which, mesh = dropped
    volume = mesh.volumes()
    bay = np.asarray(mesh.bay)
    sub = np.asarray(mesh.section.sublayer)[mesh.section_element]
    keys = set(_layers(geo, which))
    own = np.array([lay in keys and s == which for lay, s in zip(mesh.layer, sub)])
    full = float(volume[bay == 0].sum())
    # the section's area does not change along this blade; straight-edged elements are under it by their chords
    assert full == pytest.approx(0.5 * _area(geo, 1.0), rel=5e-3)  # R14.4: the mesh's chord error
    ply = float(volume[own & (bay == 1)].sum())        # the sub-layer's volume in a bay
    assert ply == pytest.approx(0.5 * PLY * 2.03, rel=0.02)  # R14.4: about its length round the loop
    for k in (1, 3):
        assert float(volume[bay == k].sum()) == pytest.approx(full, rel=1e-4)  # R14.6: the row lines moved
    # over the ramp the wedge between the end face and the sub-layers that close on it
    # is open: half the sub-layer's volume
    assert full - float(volume[bay == 2].sum()) == pytest.approx(0.5 * ply, rel=0.02)  # R14.6: the pocket


def test_past_the_ramp_the_sub_layers_share_their_nodes(dropped):
    _, _, mesh = dropped
    # no two nodes at one place: where the row lines have closed there is one node
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    used = np.zeros(mesh.n_nodes, bool)
    for el in mesh.elements:
        used[el] = True
    assert used.all()


def test_a_drop_off_the_stations_or_off_the_geometry_is_refused():
    geo = _blade()
    with pytest.raises(TopologyChangeError, match="must be a station"):
        layered_solid_mesh(geo, h=H, zs=ZS, order=1, layers=_layers(geo, 1, z_end=1.7))
    thick = {key: [SpanLayer(0.003), SpanLayer(0.002)] for key in _layers(geo, 1)}
    with pytest.raises(ValueError, match="margin"):
        layered_solid_mesh(geo, h=H, zs=ZS, order=1, layers=thick)
    with pytest.raises(ValueError, match="positive"):
        SpanLayer(0.0)


# ---------------------------------------------------------------------- a cap's sub-layer
CAP_PLY = 0.002


def _cap(z: float) -> float:
    return 0.008 - CAP_PLY * min(max((z - Z_DROP) / RAMP, 0.0), 1.0)


def _cap_blade(layout: str):
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(4.0, 1.0, af, pitch_axis=0.3)]
    return BladeGeometry(stations, layout, 0.003, _cap, 0.002, pitch_axis=0.3, trailing_edge="pinch")


def _face_count(mesh) -> Counter:
    """How many elements use each face, a face being its distinct nodes (a shut edge makes a quadrilateral a triangle)."""
    count: Counter = Counter()
    for el, kind in zip(mesh.elements, mesh.kinds):
        for f in (_HEX_FACES if kind.startswith("Hex") else _WEDGE_FACES):
            ids = tuple(sorted({int(el[i]) for i in f}))
            if len(ids) >= 3:
                count[ids] += 1
    return count


@pytest.fixture(scope="module", params=[("2D-F-LC-0R", 1, 2), ("2D-F-LC-0R", 2, 1), ("3C-F-LC-0R", 0, 1)],
                ids=["on-webs-middle-quadratic", "on-webs-outermost", "free-faces-innermost"])
def cap_dropped(request):
    layout, which, order = request.param
    geo = _cap_blade(layout)
    keys = sorted({run.layers[0] for run in geo.section_at(1.0).shell_graph().loop if run.kind == "cap"})
    thick = [0.003, 0.003, 0.003]
    thick[which] = CAP_PLY
    layers = {key: [SpanLayer(t, (0.0, Z_DROP) if j == which else None) for j, t in enumerate(thick)] for key in keys}
    return geo, keys, which, layered_solid_mesh(geo, h=H, zs=ZS, order=order, layers=layers)


def test_a_caps_sub_layer_that_stops_closes_the_rows_beside_it(cap_dropped):
    """The web's or the core's row beside the sub-layer closes with it: wedges, and core
    wedges with one edge shut, flagged; every element stays valid and the mesh conforms."""
    geo, keys, which, mesh = cap_dropped
    assert len(mesh.collapsed) == mesh.n_elements and mesh.collapsed.any()
    assert np.all(mesh.min_jacobian() > 0.0) and np.all(mesh.volumes() > 0.0)
    k_drop = ZS.index(Z_DROP)
    for e in np.flatnonzero(mesh.collapsed):
        nc = 6
        corners = [int(i) for i in mesh.elements[e][:nc]]
        assert mesh.kinds[e].startswith("Wedge") and mesh.region_kind[e] == "core"
        assert len(set(corners)) == nc - 1 and int(mesh.bay[e]) == k_drop     # shut at the ramp's far station
    assert set(_face_count(mesh).values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    sub = np.asarray(mesh.section.sublayer)[mesh.section_element]
    own = np.array([lay in keys and s == which for lay, s in zip(mesh.layer, sub)])
    assert set(np.asarray(mesh.bay)[own]) == {0, 1}


def test_a_caps_drop_keeps_the_regions_volumes(cap_dropped):
    geo, keys, which, mesh = cap_dropped
    volume = mesh.volumes()
    bay = np.asarray(mesh.bay)
    cap = np.array([kind == "cap" for kind in mesh.region_kind])
    sub = np.asarray(mesh.section.sublayer)[mesh.section_element]
    own = np.array([lay in keys and s == which for lay, s in zip(mesh.layer, sub)])
    ply = float(volume[own & (bay == 1)].sum())
    full = float(volume[bay == 0].sum())
    assert full - float(volume[bay == 2].sum()) == pytest.approx(0.5 * ply, rel=0.02)  # R14.6: the pocket
    assert float(volume[bay == 3].sum()) == pytest.approx(full, rel=1e-4)  # R14.6: the row lines moved
    for k, z in ((0, 0.75), (3, 2.25)):
        want = 0.5 * sum(r.area for r in solid_regions(geo.section_at(z)) if r.kind == "cap")
        assert float(volume[cap & (bay == k)].sum()) == pytest.approx(want, rel=5e-3)  # R14.4: the mesh's chord error


# ---------------------------------------------------------------------- a web's sub-layer
WEB = 0.006
WEB_CASES = {
    # sub-layers across the web (first face to last), which stop, and the order
    "both-faces": ([0.001, 0.004, 0.001], (0, 2), 1),
    "middle-quadratic": ([0.002, 0.002, 0.002], (1,), 2),
    "one-face": ([0.001, 0.004, 0.001], (0,), 1),
}


def _web_blade(drop: float, layout: str = "2D-F-LC-0R"):
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(4.0, 1.0, af, pitch_axis=0.3)]

    def web(z: float) -> float:
        return WEB - drop * min(max((z - Z_DROP) / RAMP, 0.0), 1.0)
    return BladeGeometry(stations, layout, 0.004, 0.008, web, pitch_axis=0.3, trailing_edge="pinch")


def _web_layers(geo, thick, stops):
    keys = [run.name for run in geo.section_at(1.0).shell_graph().webs]
    return {key: [SpanLayer(t, (0.0, Z_DROP) if j in stops else None) for j, t in enumerate(thick)] for key in keys}


@pytest.fixture(scope="module", params=list(WEB_CASES), ids=list(WEB_CASES))
def web_dropped(request):
    thick, stops, order = WEB_CASES[request.param]
    geo = _web_blade(sum(thick[j] for j in stops))
    layers = _web_layers(geo, thick, stops)
    return geo, set(layers), thick, stops, layered_solid_mesh(geo, h=H, zs=ZS, order=order, layers=layers)


def test_a_webs_sub_layer_that_stops_ends_on_a_face_and_the_mesh_conforms(web_dropped):
    geo, keys, thick, stops, mesh = web_dropped
    assert np.all(mesh.min_jacobian() > 0.0) and np.all(mesh.volumes() > 0.0)
    sub = np.asarray(mesh.section.sublayer)[mesh.section_element]
    own = np.array([lay in keys and s in stops for lay, s in zip(mesh.layer, sub)])
    assert set(np.asarray(mesh.bay)[own]) == {0, 1}            # only up to the drop station
    assert set(_face_count(mesh).values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    # the strip of wall between the feet of two row lines that close shuts with them: wedges
    k_drop = ZS.index(Z_DROP)
    wall = np.array([kind != "core" for kind in mesh.region_kind])
    wedges = np.array([kind.startswith("Wedge") for kind in mesh.kinds])
    bay = np.asarray(mesh.bay)
    n_wedges = [int(np.sum(wall & wedges & (bay == k))) for k in range(len(ZS) - 1)]   # the trailing edge has some
    assert n_wedges[k_drop] > n_wedges[0] == n_wedges[k_drop - 1] == n_wedges[k_drop + 1]


def test_a_web_that_thins_stays_on_its_mid_line(web_dropped):
    """Both faces of the web move (decision 0036 keeps a skin's outer mould line; a web has none)."""
    geo, keys, thick, stops, mesh = web_dropped
    bay = np.asarray(mesh.bay)
    left = WEB - sum(thick[j] for j in stops)
    for key in sorted(keys):
        of_web = np.array([name == key for name in mesh.region])
        normal = mesh.e3[np.flatnonzero(of_web)[0]]
        spans = []
        for b, station in ((0, 0), (3, 4)):
            ids = np.unique(np.concatenate([mesh.elements[e] for e in np.flatnonzero(of_web & (bay == b))]))
            ids = ids[np.asarray(mesh.node_station)[ids] == station]
            off = mesh.nodes[ids] @ normal
            spans.append((float(off.min()), float(off.max())))
        (a0, b0), (a1, b1) = spans
        assert b0 - a0 == pytest.approx(WEB, abs=1e-9) and b1 - a1 == pytest.approx(left, abs=1e-9)
        assert 0.5 * (a1 + b1) == pytest.approx(0.5 * (a0 + b0), abs=1e-9)


def test_a_webs_drop_keeps_the_volumes(web_dropped):
    geo, keys, thick, stops, mesh = web_dropped
    volume = mesh.volumes()
    bay = np.asarray(mesh.bay)
    sub = np.asarray(mesh.section.sublayer)[mesh.section_element]
    of_web = np.array([lay in keys for lay in mesh.layer])
    own = of_web & np.isin(sub, stops)
    ply = float(volume[own & (bay == 1)].sum())
    kept = float(volume[of_web & ~own & (bay == 0)].sum())
    # its share of the web, to the slope of the skins the web's rows end on
    assert ply / (ply + kept) == pytest.approx(sum(thick[j] for j in stops) / WEB, rel=5e-3)  # R14.6: a row's height
    for k in (2, 3):
        # the sub-layers that stay keep their thickness through the ramp and past it
        assert float(volume[of_web & (bay == k)].sum()) == pytest.approx(kept, rel=1e-3)  # R14.6: the web's height moved
    full = float(volume[bay == 0].sum())
    assert float(volume[bay == 3].sum()) == pytest.approx(full, rel=1e-3)  # R14.4: the mesh's chord error
    assert full - float(volume[bay == 2].sum()) == pytest.approx(0.5 * ply, rel=0.02)  # R14.6: the pocket


def test_a_web_whose_mid_line_moves_into_another_sub_layer_is_refused():
    thick, stops = [0.0025, 0.0005, 0.003], (1,)
    geo = _web_blade(0.0005)
    with pytest.raises(TopologyChangeError, match="mid-line"):
        layered_solid_mesh(geo, h=H, zs=ZS, order=1, layers=_web_layers(geo, thick, stops))


# ---------------------------------------------------------------------- a step of the geometry
Z_STEP = 1.5


def _stepped_cap_blade():
    """Caps 4 mm thick up to the station at 1.5 m and 8 mm from it on: a step, no ramp."""
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(4.0, 1.0, af, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, lambda z: 0.004 if z < Z_STEP else 0.008, 0.006,
                         pitch_axis=0.3, trailing_edge="pinch")


def _cap_keys(geo):
    return sorted({run.layers[0] for run in geo.section_at(1.0).shell_graph().loop if run.kind == "cap"})


@pytest.fixture(scope="module")
def stepped():
    geo = _stepped_cap_blade()
    keys = _cap_keys(geo)
    # innermost first: the half next to the cavity starts at the step
    layers = {key: [SpanLayer(0.004, (Z_STEP, 10.0)), SpanLayer(0.004)] for key in keys}
    return geo, keys, layered_solid_mesh(geo, h=H, zs=ZS, order=1, layers=layers)


def test_a_sub_layer_that_starts_at_a_step_has_the_cavity_beside_its_end_face(stepped):
    """No ramp, so no pocket: the bay before the step is filled, its row there is the core's."""
    geo, keys, mesh = stepped
    assert np.all(mesh.min_jacobian() > 0.0) and np.all(mesh.volumes() > 0.0)
    assert set(_face_count(mesh).values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    volume = mesh.volumes()
    bay = np.asarray(mesh.bay)
    sub = np.asarray(mesh.section.sublayer)[mesh.section_element]
    started = np.array([lay in keys and s == 0 for lay, s in zip(mesh.layer, sub)])
    k_step = ZS.index(Z_STEP)
    assert set(bay[started]) == set(range(k_step, len(ZS) - 1))     # the cap's from the step on
    core = np.array([kind == "core" for kind in mesh.region_kind])
    full = float(volume[bay == 0].sum())
    for k in range(1, len(ZS) - 1):
        assert float(volume[bay == k].sum()) == pytest.approx(full, rel=1e-6)     # every bay is filled
    # the cavity is the same up to the step: the wedges beside the end face are the core's
    assert float(volume[core & (bay == k_step - 1)].sum()) == pytest.approx(float(volume[core & (bay == 0)].sum()), rel=1e-6)
    cap = np.array([lay in keys for lay in mesh.layer])
    thin, thick = float(volume[cap & (bay == 0)].sum()), float(volume[cap & (bay == k_step)].sum())
    assert float(volume[cap & (bay == k_step - 1)].sum()) == pytest.approx(thin, rel=1e-6)
    assert float(volume[cap & (bay == k_step + 1)].sum()) == pytest.approx(thick, rel=1e-6)
    assert thick / thin == pytest.approx(2.0, rel=1e-3)  # R14.6: twice as thick, to the end faces' slant


def test_a_step_with_a_layer_inside_it_is_refused():
    geo = _stepped_cap_blade()
    # the half against the skin starts at the step: the half inside it would have to jump
    layers = {key: [SpanLayer(0.004), SpanLayer(0.004, (Z_STEP, 10.0))] for key in _cap_keys(geo)}
    with pytest.raises(TopologyChangeError, match="step of the"):
        layered_solid_mesh(geo, h=H, zs=ZS, order=1, layers=layers)


# ------------------------------------------------------------------ a cap that steps in width
def _width_step_blade(windows=((0.25, 0.45), (0.25, 0.40)), z_step=Z_STEP, tip_chord=1.0):
    """Caps over the first chord window up to ``z_step`` and over the second from it on: a step, no ramp."""
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(4.0, tip_chord, af, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, 0.008, 0.006, pitch_axis=0.3, trailing_edge="pinch",
                         cap_windows=lambda z: [windows[0]] * 2 if z < z_step else [windows[1]] * 2)


def _layer_volumes(mesh, keys):
    volume = mesh.volumes()
    bay = np.asarray(mesh.bay)
    cap = np.array([lay in keys for lay in mesh.layer])
    core = np.array([kind == "core" for kind in mesh.region_kind])
    n = int(bay.max()) + 1
    return ([float(volume[bay == k].sum()) for k in range(n)], [float(volume[cap & (bay == k)].sum()) for k in range(n)],
            [float(volume[core & (bay == k)].sum()) for k in range(n)])


@pytest.fixture(scope="module")
def width_step():
    geo = _width_step_blade()
    return geo, _cap_keys(geo), layered_solid_mesh(geo, h=H, zs=ZS, order=1)


def test_a_cap_that_steps_in_width_is_joined_at_its_station(width_step):
    """Both end faces are columns at every station: the cap is at its full width up to the
    step's station and narrow from it, on nodes the two sides share."""
    geo, keys, mesh = width_step
    assert np.all(mesh.min_jacobian() > 0.0) and np.all(mesh.volumes() > 0.0)
    assert set(_face_count(mesh).values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    total, cap, core = _layer_volumes(mesh, keys)
    k_step = ZS.index(Z_STEP)
    for k in range(1, len(ZS) - 1):
        assert total[k] == pytest.approx(total[0], rel=1e-6)
    # not a ramp over the bay before the step: that bay has the wide cap, the next the narrow
    assert cap[k_step - 1] == pytest.approx(cap[0], rel=2e-3)  # R14.6: a face is put on its run end, a fraction of the wall away
    assert cap[k_step + 1] == pytest.approx(cap[k_step], rel=1e-6)
    assert cap[k_step] / cap[0] == pytest.approx(0.15 / 0.20, rel=5e-3)  # R14.6: the windows' widths, to the faces' places
    # the space the cap leaves is the cavity's
    assert core[k_step] - core[0] == pytest.approx(cap[0] - cap[k_step], rel=1e-2)  # R14.6: as the line above
    wide_only = {r for r, kind, k in zip(mesh.region, mesh.region_kind, mesh.bay) if kind == "cap" and k < k_step}
    assert wide_only == {r for r, kind, k in zip(mesh.region, mesh.region_kind, mesh.bay) if kind == "cap" and k >= k_step}


def test_a_cap_that_widens_at_a_station_on_a_tapered_blade_in_quadratic_elements():
    geo = _width_step_blade(windows=((0.25, 0.40), (0.25, 0.45)), tip_chord=0.8)
    mesh = layered_solid_mesh(geo, h=H, zs=ZS, order=2)
    assert np.all(mesh.min_jacobian() > 0.0)
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    _, cap, _ = _layer_volumes(mesh, _cap_keys(geo))
    k_step = ZS.index(Z_STEP)
    chord = [1.0 - 0.2 * (0.5 * (ZS[k] + ZS[k + 1])) / 4.0 for k in range(len(ZS) - 1)]
    # the cap's volume over its bay's chord: one value each side of the step, in the windows' ratio
    share = [c / x for c, x in zip(cap, chord)]
    assert share[k_step - 1] == pytest.approx(share[0], rel=5e-3)  # R14.6: the faces' places, and the taper's second order
    assert share[k_step + 1] == pytest.approx(share[k_step], rel=5e-3)  # R14.6: as above
    assert share[k_step] / share[0] == pytest.approx(0.20 / 0.15, rel=1e-2)  # R14.6: as above


def test_a_cap_whose_end_face_leaves_a_webs_foot_at_a_station():
    """The wide cap ends on a web's face: past the step the web stands where it stood, and
    the cap's rows between its new face and the web are the cavity's."""
    geo = _width_step_blade(windows=((0.2, 0.5), (0.2, 0.4)))
    keys = _cap_keys(geo)
    mesh = layered_solid_mesh(geo, h=H, zs=ZS, order=1)
    assert np.all(mesh.min_jacobian() > 0.0)
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    total, cap, core = _layer_volumes(mesh, keys)
    k_step = ZS.index(Z_STEP)
    for k in range(1, len(ZS) - 1):
        assert total[k] == pytest.approx(total[0], rel=1e-5)   # the outline's chords: a face column stands 0.2 mm apart on the two sides
    assert cap[k_step - 1] == pytest.approx(cap[0], rel=1e-5)
    assert cap[k_step + 1] == pytest.approx(cap[k_step], rel=1e-5)
    assert cap[k_step] / cap[0] == pytest.approx(0.2 / 0.3, rel=1e-2)  # R14.6: the windows' widths, less the web's half thickness
    volume, bay = mesh.volumes(), np.asarray(mesh.bay)
    web = np.array([kind == "web" for kind in mesh.region_kind])
    webs = [float(volume[web & (bay == k)].sum()) for k in range(len(ZS) - 1)]
    assert webs == pytest.approx([webs[0]] * len(webs), rel=5e-5)   # its face line's foot is the step's column, 0.2 mm apart on the two sides


def test_a_width_step_inside_a_bay_is_on_the_nearer_station_and_says_so():
    geo = _width_step_blade()
    zs = [0.5, 1.0, 1.4, 2.0, 2.5]
    mesh = layered_solid_mesh(geo, h=H, zs=zs, order=1)
    _, cap, _ = _layer_volumes(mesh, _cap_keys(geo))
    length = np.diff(zs)
    assert cap[2] / length[2] == pytest.approx(0.75 * cap[1] / length[1], rel=5e-3)  # R14.6: narrow from the station at 1.4
    moved = [e for e in mesh.provenance()["events"] if e["kind"] == "clamp" and "step" in e["message"]]
    assert moved and all(abs(e["data"]["moved_m"] - 0.1) < 2e-3 for e in moved)  # R14.6: the bay's length over 2^10


def test_an_end_face_that_steps_twice_is_refused():
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(4.0, 1.0, af, pitch_axis=0.3)]

    def windows(z):
        hi = 0.45 if z < 1.0 else 0.40 if z < 2.0 else 0.35
        return [(0.25, hi)] * 2
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, 0.008, 0.006, pitch_axis=0.3, trailing_edge="pinch",
                        cap_windows=windows)
    with pytest.raises(TopologyChangeError, match="steps at z = 1 and again"):
        layered_solid_mesh(geo, h=H, zs=ZS, order=1)


# ----------------------------------------------------------------- a cap where a web ends

WEB_END_ZS = [1.8, 1.9, 1.96, 2.1]
WEB_END_H = 0.06


def _web_end_blade():
    """Five webs on a tapered blade: the aft web ends near z = 1.946, where the cavity at
    it closes. The caps thin to a sliver up to there (the section's feasibility clamp), then
    the part between the last two webs stops and the rest is at its 8 mm again."""
    foil = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "5D-F-LE-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, trailing_edge="pinch")


def _layer_areas(geo, z: float) -> Counter:
    """Each layer's area in the section at ``z``, and ``"all"`` for the material and the cavities together."""
    out: Counter = Counter()
    for region in solid_regions(geo.section_at(z)):
        out["all"] += region.polygon.area
        shared = 0.0
        for key, share in region.partials:
            out[key] += share.area
            shared += share.area
        if region.kind != "core":
            out[region.layers[-1] if region.partials else region.layers[0]] += region.polygon.area - shared
    return out


def _bay_volumes(mesh, select) -> list[float]:
    volume = mesh.volumes()
    bay = np.asarray(mesh.bay)
    return [float(volume[select & (bay == k)].sum()) for k in range(int(bay.max()) + 1)]


@pytest.fixture(scope="module")
def web_end():
    geo = _web_end_blade()
    return geo, layered_solid_mesh(geo, h=WEB_END_H, zs=WEB_END_ZS, order=1)


def test_a_cap_part_that_stops_where_a_web_ends_is_joined(web_end):
    """The chunk across the web's end is one mesh on shared nodes: five webs before the
    event's station and four from it, hexahedra and wedges only, and the event is said."""
    geo, mesh = web_end
    assert set(mesh.kinds) <= {"Hex8", "Wedge6"}
    assert np.all(mesh.min_jacobian() > 0.0) and np.all(mesh.volumes() > 0.0)
    assert set(_face_count(mesh).values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    webs = [{r for r, kind, k in zip(mesh.region, mesh.region_kind, mesh.bay) if kind == "web" and k == bay}
            for bay in range(len(WEB_END_ZS) - 1)]
    assert [len(w) for w in webs] == [5, 4, 4] and webs[1] == webs[2] < webs[0]
    events = [e["data"] for e in mesh.provenance()["events"] if e["kind"] == "clamp" and "sliver_m" in e["data"]]
    assert sorted(e["layer"] for e in events) == ["spar_cap_pressure_surface", "spar_cap_suction_surface"]
    for e in events:
        assert e["z_station"] == WEB_END_ZS[2] and 0.0 < e["moved_m"] < WEB_END_ZS[2] - WEB_END_ZS[1]
        assert 0.0 < e["sliver_m"] < 0.1 * 0.008


def test_the_caps_on_both_sides_of_a_webs_end_have_their_sections_volumes(web_end):
    """Away from the event's bay each layer has the volume its sections give: the thin
    caps with four parts before, the full caps with three after, and the wall under the
    part that stopped is the skin's. In the event's bay the thin cap closes on the station."""
    geo, mesh = web_end
    exact = [_layer_areas(geo, z) for z in WEB_END_ZS]
    dz = np.diff(WEB_END_ZS)
    for key in ("spar_cap_suction_surface", "spar_cap_pressure_surface"):
        cap = _bay_volumes(mesh, np.array([lay == key for lay in mesh.layer]))
        for k in (0, 2):
            assert cap[k] == pytest.approx(0.5 * (exact[k][key] + exact[k + 1][key]) * dz[k], rel=2e-3)  # R14.6: faces on run ends
        assert exact[2][key] > 3.0 * exact[1][key]
        assert cap[1] == pytest.approx(0.5 * exact[1][key] * dz[1], rel=1e-2)  # R14.6: the sliver left at the event closes
    skin = _bay_volumes(mesh, np.array([lay.startswith("skin_") for lay in mesh.layer]))
    web = _bay_volumes(mesh, np.array([kind == "web" for kind in mesh.region_kind]))
    total = _bay_volumes(mesh, np.ones(mesh.n_elements, bool))
    for k in (0, 2):
        want = {name: 0.5 * (exact[k][name] + exact[k + 1][name]) * dz[k] for name in exact[k] | exact[k + 1]}
        assert skin[k] == pytest.approx(sum(v for name, v in want.items() if name.startswith("skin_")), rel=1e-2)  # R14.4: the wedge's skins
        assert web[k] == pytest.approx(sum(v for name, v in want.items() if name.startswith("shear_web")), rel=2e-3)  # R14.6: as the caps
        assert total[k] == pytest.approx(want["all"], rel=5e-3)  # R14.4: the outline's chords at this element size


def test_a_webs_end_in_quadratic_elements():
    geo = _web_end_blade()
    mesh = layered_solid_mesh(geo, h=WEB_END_H, zs=WEB_END_ZS[1:], order=2)
    assert set(mesh.kinds) <= {"Hex20", "Wedge15"}
    assert np.all(mesh.min_jacobian() > 0.0)
    assert set(_face_count(mesh).values()) <= {1, 2}

