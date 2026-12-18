"""A layer that stops along the span in the layered solid (decision 0050 rule 7).

The geometry's thickness law gives the ramp; ``layers=`` says which sub-layer stops and
where. Its elements end on a face at the drop station, the sub-layers inside it follow
the ramp back onto the ones outside it, the wedge between them is left open, and past
the ramp the two share their nodes.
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
    assert full - float(volume[bay == 2].sum()) == pytest.approx(0.5 * ply, rel=0.02)  # R14.6: the pocket (R14.9)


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
    web = {"shear_web_0": [SpanLayer(0.001), SpanLayer(0.001, (0.0, Z_DROP))]}
    with pytest.raises(NotImplementedError, match="web's layer"):
        layered_solid_mesh(geo, h=H, zs=ZS, order=1, layers=web)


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
    assert full - float(volume[bay == 2].sum()) == pytest.approx(0.5 * ply, rel=0.02)  # R14.6: the pocket (R14.9)
    assert float(volume[bay == 3].sum()) == pytest.approx(full, rel=1e-4)  # R14.6: the row lines moved
    for k, z in ((0, 0.75), (3, 2.25)):
        want = 0.5 * sum(r.area for r in solid_regions(geo.section_at(z)) if r.kind == "cap")
        assert float(volume[cap & (bay == k)].sum()) == pytest.approx(want, rel=5e-3)  # R14.4: the mesh's chord error
