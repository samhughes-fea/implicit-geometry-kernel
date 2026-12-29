"""How fast layer shares change with a layer's edges (R9.47), against differences of the shares."""

from dataclasses import replace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, host_width, probe
from implicit_geometry_kernel.blade.cut_layers import _segment_extents
from implicit_geometry_kernel.blade.hosts import region_of
from implicit_geometry_kernel.mesh import assign_layer_extents, layer_share_rates, shell_mesh
from implicit_geometry_kernel.mesh.shell.fields import _covered_share
from implicit_geometry_kernel.mesh.shell.share_rates import _edge_rates
from implicit_geometry_kernel.structure import Inset, LayerExtent
from implicit_geometry_kernel.structure.laws import TableLaw
from tests.test_shell_topology import _09_geo

HOST = "spar_cap_suction_surface"
STEP = 1e-6


# -- one element -------------------------------------------------------------------

class _Window:
    """A layer with straight edges between ``z = 0`` and ``z = 1``."""

    z_range = None

    def __init__(self, start, end):
        self.start, self.end = np.asarray(start, float), np.asarray(end, float)

    def t_window(self, z):
        z = np.asarray(z, float)
        return tuple(e[0] + z * (e[1] - e[0]) for e in (self.start, self.end))


def _differences(p, start, end, k):
    """One-sided differences of the covered share with edge ``k`` at each row, as ``(backward, forward)``."""
    def share(d):
        ends = [np.asarray(start, float), np.asarray(end, float)]
        ends[k] = ends[k] + d
        return _covered_share(_Window(*ends), p[:, 0], p[:, 1], 0.5)

    here, unit = share(np.zeros(2)), np.eye(2)
    return (np.array([(here - share(-STEP * u)) / STEP for u in unit]),
            np.array([(share(STEP * u) - here) / STEP for u in unit]))


QUAD = np.array([[0.4, 0.0], [0.5, 0.0], [0.5, 1.0], [0.4, 1.0]])
SKEW = np.array([[0.4, 0.0], [0.52, 0.0], [0.47, 1.0], [0.41, 1.0]])
TRIANGLE = np.array([[0.4, 0.0], [0.5, 0.0], [0.44, 1.0]])
PENTAGON = np.array([[0.4, 0.0], [0.45, 0.0], [0.5, 0.0], [0.5, 1.0], [0.4, 1.0]])
MID_BAY = np.array([[0.4, 0.0], [0.5, 0.0], [0.47, 0.5], [0.43, 1.0]])


@pytest.mark.parametrize("p", [QUAD, QUAD[::-1], SKEW, TRIANGLE, PENTAGON, MID_BAY],
                         ids=["quad", "reversed", "skew", "triangle", "pentagon", "mid-bay node"])
@pytest.mark.parametrize("edge", [
    (0.45, 0.45), (0.43, 0.46), (0.46, 0.42), (0.38, 0.47), (0.35, 0.55), (0.55, 0.35), (0.3, 0.3), (0.6, 0.62),
], ids=["straight", "slanted", "slanted back", "enters", "crosses", "crosses back", "before", "past"])
def test_an_edge_has_the_rate_of_the_share_at_each_row(p, edge):
    for k, (start, end) in enumerate([(edge, (0.9, 0.9)), ((0.1, 0.1), edge)]):
        got = _edge_rates(p, np.array(start), np.array(end), k)
        want = _differences(p, start, end, k)
        np.testing.assert_allclose(got, want, atol=2e-3)  # one-sided, of a share of curvature 1/width^2 (R9.12)


def test_an_edge_along_a_side_changes_the_element_it_moves_into_and_no_other():
    before = QUAD - [0.1, 0.0]
    edge, far = np.array([0.4, 0.4]), np.array([0.9, 0.9])
    for p, inside in ((QUAD, 1), (before, 0)):
        for k, sign in ((0, -1.0), (1, 1.0)):
            rates = _edge_rates(p, *((edge, far) if k == 0 else (0.0 * far, edge)), k)
            np.testing.assert_allclose(rates[inside], sign * 5.0, rtol=1e-9)
            np.testing.assert_allclose(rates[1 - inside], 0.0)


def test_an_edge_along_a_slanted_side_is_one_sided_and_one_that_touches_a_corner_is_not():
    edge, far = SKEW[[0, 3], 0], np.array([0.9, 0.9])
    back, fore = _edge_rates(SKEW, edge, far, 0)
    np.testing.assert_allclose(back, 0.0)
    np.testing.assert_allclose(fore, _differences(SKEW, edge, far, 0)[1], atol=2e-3)  # (R9.12)
    back, fore = _edge_rates(SKEW, SKEW[[0, 2], 0], far, 0)  # corner to corner
    np.testing.assert_allclose(back, fore)
    assert np.all(back < 0.0)


def test_the_two_edges_of_a_thin_layer_do_not_pass_each_other():
    """A layer of no width can open from either edge; neither edge can turn it over."""
    at = np.array([0.45, 0.45])
    back, fore = _edge_rates(QUAD, at, at, 0)
    assert np.all(back < 0.0) and np.all(fore == 0.0)
    back, fore = _edge_rates(QUAD, at, at, 1)
    assert np.all(back == 0.0) and np.all(fore > 0.0)
    start, end = np.array([0.44, 0.46]), np.array([0.46, 0.44])  # edges that cross half way along
    for k in (0, 1):
        np.testing.assert_allclose(_edge_rates(QUAD, start, end, k), _differences(QUAD, start, end, k), atol=2e-3)  # (R9.12)


# -- a blade's mesh ----------------------------------------------------------------

@pytest.fixture(scope="module")
def geo():
    stations = [Station(0.0, 1.0, Airfoil.naca4("2424"), pitch_axis=0.3),
                Station(5.0, 0.6, Airfoil.naca4("2418"), pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02,
                         shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.fixture(scope="module")
def mesh(geo):
    return shell_mesh(geo, h=0.08, zs=[1.0, 1.5, 2.0, 2.5])


def _slanted(**kw):
    return LayerExtent("ply", HOST, (TableLaw([1.0, 2.5], [0.13, 0.41]), TableLaw([1.0, 2.5], [0.93, 0.66])), 0.001, **kw)


def _shares(mesh, geo, extents, name):
    """Every element's share of the extent ``name``, 0 where it has none; keys are the names."""
    a = assign_layer_extents(mesh, geo, extents)
    return np.array([dict(zip(k, s)).get(name, 0.0) for k, s in zip(a.layers, a.layer_shares)])


def _moved(e, k, zs, metres, geo):
    """``e`` with edge ``k`` moved ``metres[j]`` along the host at station ``zs[j]``."""
    edge = np.asarray(e.t_window(np.asarray(zs))[k], float) + np.asarray(metres) / host_width(geo, HOST, zs)
    return replace(e, t_range=tuple(TableLaw(zs, edge) if j == k else v for j, v in enumerate(e.t_range)))


def _change(rates, n, metres_at, side):
    """The change of every element's share the rates give for a motion of ``metres_at(z)``."""
    out = np.zeros(n)
    for r in rates:
        out[r.item] += np.dot(getattr(r, side), [metres_at(z) for z in r.z])
    return out


@pytest.mark.parametrize("k,edge", [(0, "start"), (1, "end")])
def test_a_slanted_edge_moved_at_one_station_changes_the_shares_by_its_rates(geo, mesh, k, edge):
    ply = _slanted(mesh_lines="span")
    rates = [r for r in layer_share_rates(mesh, geo, [ply]) if r.edge == edge]
    zs = np.asarray(mesh.stations)
    assert rates and not any(r.on_boundary or r.mesh_follows or r.rounded for r in rates)
    for j in range(len(zs)):
        d = np.where(np.arange(len(zs)) == j, STEP, 0.0)
        change = (_shares(mesh, geo, [_moved(ply, k, zs, d, geo)], "ply")
                  - _shares(mesh, geo, [_moved(ply, k, zs, -d, geo)], "ply")) / 2.0
        want = _change(rates, len(mesh.elements), lambda z: np.interp(z, zs, d), "forward")
        assert np.abs(want).max() > STEP
        np.testing.assert_allclose(change, want, atol=1e-3 * STEP)  # (R9.12)


def test_a_metric_edge_moved_a_metre_moves_by_the_rate_on_the_mesh_and_on_the_cut(geo, mesh):
    def ply(d):
        return LayerExtent("ply", HOST, (Inset("start", 0.03 + d), Inset("end", 0.05)), 0.001, mesh_lines="span")

    rates = [r for r in layer_share_rates(mesh, geo, [ply(0.0)]) if r.edge == "start"]
    change = (_shares(mesh, geo, [ply(STEP)], "ply") - _shares(mesh, geo, [ply(-STEP)], "ply")) / 2.0
    np.testing.assert_allclose(change, _change(rates, len(change), lambda z: STEP, "forward"), atol=1e-3 * STEP)  # (R9.12)
    cut = probe(BladeField(geo), 1.7)
    a, b = (cut.layer_assignment([ply(d)]) for d in (-STEP, STEP))
    change = np.array([sum(y) - sum(x) for x, y in zip(a.layer_shares, b.layer_shares)]) / 2.0
    rates = [r for r in cut.layer_share_rates([ply(0.0)]) if r.edge == "start"]
    assert len(rates) == 1 and rates[0].z == (1.7,)
    np.testing.assert_allclose(change, _change(rates, len(change), lambda z: STEP, "forward"), atol=1e-3 * STEP)  # (R9.12)


def test_an_edge_along_a_mesh_line_changes_one_side_for_each_direction(geo):
    ply = LayerExtent("ply", HOST, (0.3, 0.7), 0.001)
    mesh = shell_mesh(geo, h=0.08, zs=[1.0, 1.5, 2.0], sub_partitions=[ply])
    zs = np.asarray(mesh.stations)
    rates = [r for r in layer_share_rates(mesh, geo, [ply]) if r.edge == "end"]
    assert rates and all(r.mesh_follows and r.on_boundary for r in rates)
    # inside the layer: only -t changes it; outside: only +t, and the layer is not in its stack yet
    for r in rates:
        inside = r.index is not None
        assert np.all(np.array(r.backward) > 0.0) == inside and np.all(np.array(r.forward) > 0.0) != inside
    assert {r.index for r in rates} == {0, None}
    fixed = replace(ply, mesh_lines="span")
    here = _shares(mesh, geo, [fixed], "ply")
    for side, sign in (("backward", -1.0), ("forward", 1.0)):
        change = _shares(mesh, geo, [_moved(fixed, 1, zs, np.full(len(zs), sign * STEP), geo)], "ply") - here
        want = _change(rates, len(change), lambda z: sign * STEP, side)
        assert np.count_nonzero(want) == len(rates) / 2
        np.testing.assert_allclose(change, want, atol=1e-3 * STEP)  # (R9.12)


def test_an_edge_at_the_end_of_its_host_has_no_rate_outwards(geo, mesh):
    ply = LayerExtent("ply", HOST, (0.0, 1.0), 0.001)
    rates = layer_share_rates(mesh, geo, [ply])
    assert {r.edge for r in rates} == {"start", "end"}
    for r in rates:
        outward, inward = (r.backward, r.forward) if r.edge == "start" else (r.forward, r.backward)
        assert r.on_boundary and r.host == HOST and r.index == 0
        assert outward == (0.0, 0.0) and np.all(np.array(inward) != 0.0)
    cut = probe(BladeField(geo), 1.7)
    for r in cut.layer_share_rates([ply]):
        outward, inward = (r.backward, r.forward) if r.edge == "start" else (r.forward, r.backward)
        assert r.on_boundary and outward == (0.0,) and inward[0] != 0.0


def test_the_rates_name_the_layers_place_in_the_stack(geo, mesh):
    """Two extents may share a key; the index is of the reported stack, whatever covers the element."""
    stack = [LayerExtent("all", HOST, (0.0, 1.0), 0.002, position=0, mesh_lines="span"),
             LayerExtent("fore", HOST, (0.0, 0.33), 0.001, position=1, layer="ud", mesh_lines="span"),
             LayerExtent("aft", HOST, (0.61, 1.0), 0.001, position=2, layer="ud", mesh_lines="span")]
    for report, rates in (
            (assign_layer_extents(mesh, geo, stack), layer_share_rates(mesh, geo, stack)),
            (probe(BladeField(geo), 1.7).layer_assignment(stack), probe(BladeField(geo), 1.7).layer_share_rates(stack))):
        inner = [r for r in rates if r.extent in ("fore", "aft") and not r.on_boundary]
        assert {(r.extent, r.edge) for r in inner} == {("fore", "end"), ("aft", "start")}
        for r in inner:
            assert r.layer == "ud" and r.index == 1 and report.layers[r.item][r.index] == "ud"
            assert (r.forward[0] > 0.0) == (r.edge == "end")


def test_the_rates_are_those_of_the_share_before_it_is_rounded(geo, mesh):
    """With ``mesh_lines="all"`` on a mesh without its lines, the share is all or none and the rate is not."""
    fixed, whole = _slanted(mesh_lines="span"), _slanted(mesh_lines="all")
    a, b = (layer_share_rates(mesh, geo, [e]) for e in (fixed, whole))
    assert [(r.item, r.edge, r.backward, r.forward) for r in a] == [(r.item, r.edge, r.backward, r.forward) for r in b]
    assert not any(r.rounded for r in a) and all(r.rounded and r.mesh_follows for r in b)
    reached = _shares(mesh, geo, [whole], "ply") > 0.0
    assert all((r.index is not None) == reached[r.item] for r in b)


def _retreat(r):
    return r.forward if r.edge == "start" else r.backward


def test_an_item_the_layer_has_not_reached_has_no_rate_for_a_retreat(geo):
    """On the mesh and on the cut, unless a part of the layer there was rounded to none."""
    ply = LayerExtent("ply", HOST, (0.3, 0.7), 0.001)
    lined = shell_mesh(geo, h=0.08, zs=[1.0, 1.5, 2.0], sub_partitions=[ply])
    cut = probe(BladeField(geo), 1.7)
    whole = LayerExtent("all", HOST, (0.0, 1.0), 0.001)
    ts = sorted((t0, t1) for _run, _length, on in _segment_extents(cut.cut, geo, [whole]) for _e, t0, t1 in on)
    k = len(ts) // 3
    on_points = LayerExtent("ply", HOST, (ts[k][0], ts[-k - 1][1]), 0.001)
    for rates in (layer_share_rates(lined, geo, [ply]), cut.layer_share_rates([on_points])):
        beyond = [r for r in rates if r.index is None]
        assert {r.edge for r in beyond} == {"start", "end"}
        for r in beyond:
            advance = r.backward if r.edge == "start" else r.forward
            assert not r.rounded and not np.any(_retreat(r)) and np.all(np.array(advance) != 0.0)


def test_a_part_of_a_layer_rounded_to_none_can_retreat(geo, mesh):
    """The rates are the unrounded ones, so ``index`` alone does not say that a retreat changes nothing."""
    rates = layer_share_rates(mesh, geo, [_slanted(mesh_lines="all")])
    beyond = [r for r in rates if r.index is None]
    assert beyond and all(r.rounded and np.any(_retreat(r)) for r in beyond)


def test_the_index_is_the_place_in_the_reports_layers(geo, mesh):
    """Every entry, for overlapping layers given out of stacking order, on the mesh and on the cut."""
    stack = [LayerExtent("c", HOST, (0.22, 0.71), 0.001, position=3, mesh_lines="span"),
             LayerExtent("a", HOST, (0.0, 0.57), 0.001, position=1),
             LayerExtent("d", HOST, (0.36, 1.0), 0.001, position=4, mesh_lines="span"),
             LayerExtent("b", HOST, (0.31, 0.88), 0.001, position=2, mesh_lines="span")]
    cut = probe(BladeField(geo), 1.7)
    for report, rates in ((assign_layer_extents(mesh, geo, stack), layer_share_rates(mesh, geo, stack)),
                          (cut.layer_assignment(stack), cut.layer_share_rates(stack))):
        assert len({r.index for r in rates if r.index is not None}) >= 3
        for r in rates:
            layers = report.layers[r.item]
            assert r.index == (layers.index(r.layer) if r.layer in layers else None)


def test_a_span_window_ends_the_rates_and_extents_are_checked(geo, mesh):
    ply = _slanted(mesh_lines="span", z_range=(1.0, 2.0))
    assert max(z for r in layer_share_rates(mesh, geo, [ply]) for z in r.z) == pytest.approx(2.0)
    assert layer_share_rates(mesh, geo, []) == ()
    with pytest.raises(ValueError, match="duplicate"):
        layer_share_rates(mesh, geo, [ply, ply])


@pytest.mark.parametrize("transitions", ["quad", "pentagon"])
def test_the_rates_hold_where_the_column_count_changes(transitions):
    """Elements with a node inside the bay, and five-node ones, against differences."""
    stations = [Station(0.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3),
                Station(4.0, 0.4, Airfoil.naca4("0018"), pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02,
                        shear_web_thickness=0.004, pitch_axis=0.3)
    mesh = shell_mesh(geo, h=0.025, zs=[0.5, 2.0, 3.5], transitions=transitions)
    zs = np.asarray(mesh.stations)
    on = [i for i, p in enumerate(mesh.partition) if p == HOST]
    z = np.asarray(mesh.nodes)[:, 2]
    odd = {i for i in on if len(mesh.elements[i]) == 5
           or any(np.abs(zs - z[n]).min() > STEP for n in mesh.elements[i])}
    assert odd
    hit = set()
    for t in np.linspace(0.12, 0.88, 5):
        ply = LayerExtent("ply", HOST, (0.01, TableLaw([0.5, 3.5], [t, 0.97 - t])), 0.001, mesh_lines="span")
        rates = [r for r in layer_share_rates(mesh, geo, [ply]) if r.edge == "end"]
        hit |= odd & {r.item for r in rates}
        d = np.array([0.0, STEP, 0.0])
        change = (_shares(mesh, geo, [_moved(ply, 1, zs, d, geo)], "ply")
                  - _shares(mesh, geo, [_moved(ply, 1, zs, -d, geo)], "ply")) / 2.0
        width = host_width(geo, HOST, zs)
        bump = d / width  # in t, linear between stations as the edge is
        want = _change(rates, len(change),
                       lambda s: np.interp(s, zs, bump) / np.interp(s, zs, 1.0 / width), "forward")
        np.testing.assert_allclose(change, want, atol=1e-3 * STEP)  # (R9.12)
    assert hit


# -- an element on two partitions, and a region in pieces ----------------------------

def _against_differences(mesh, geo, make, metres_at=lambda z: STEP):
    """The rates of ``make(0.0)``'s end edge, checked against ``make(d)``, its edge ``d`` metres further along ``+t``.

    ``metres_at`` gives the motion that ``make(STEP)`` is at a span position, if not ``STEP`` everywhere.
    """
    rates = [r for r in layer_share_rates(mesh, geo, [make(0.0)]) if r.edge == "end"]
    change = (_shares(mesh, geo, [make(STEP)], "ply") - _shares(mesh, geo, [make(-STEP)], "ply")) / 2.0
    want = _change(rates, len(change), metres_at, "forward")
    plain = np.ones(len(change), bool)
    plain[[r.item for r in rates if r.rounded or r.on_boundary]] = False  # the report there is a whole layer or none
    assert np.abs(want[plain]).max() > STEP
    np.testing.assert_allclose(change[plain], want[plain], atol=1e-3 * STEP)  # (R9.12)
    return rates


def test_an_element_that_covers_a_strip_of_the_next_partition_has_the_rate_at_its_share():
    """The layer ends inside a strip of the cap too narrow for elements, which the skin's elements cover (R9.42)."""
    geo = BladeGeometry([Station(z, 3.0, Airfoil.ellipse(0.4), pitch_axis=0.5) for z in (0.0, 6.0)], "2D-F-LC-0R", 0.03,
                        spar_cap_thickness=0.06, shear_web_thickness=0.03, web_positions=(0.35, 0.60),
                        pitch_axis=0.5, cap_windows=((0.40, 0.612),) * 2)
    mesh = shell_mesh(geo, h=0.5)
    # the cap's points run from the trailing side or to it: try both ends of the host
    hit = 0
    for ref in ("start", "end"):
        def ply(d):
            edge = Inset("start", 0.015 + d) if ref == "start" else Inset("end", 0.015 - d)
            return LayerExtent("ply", HOST, (Inset("start", 0.0), edge), 0.001, mesh_lines="span")

        on_strip = [r for r in _against_differences(mesh, geo, ply) if mesh.partition[r.item] != HOST]
        assert all(len(mesh.partition_shares[r.item]) > 1 for r in on_strip)
        hit += len(on_strip)
    assert hit


@pytest.fixture(scope="module")
def split_cap():
    """A gallery blade whose suction cap is split by a web's foot along part of the span (R9.43)."""
    geo = _09_geo("2C-F-PA-0R")
    return geo, shell_mesh(geo, h=0.4, zs=[7.0, 7.6, 8.0, 8.4])


def region_only(mesh, i, region):
    """Whether element ``i`` covers no piece of ``region``, only ``region`` whole."""
    shares = mesh.partition_shares[i] if mesh.partition_shares else ()
    return all(name == region or region_of(name) != region for name, _share in shares)


@pytest.mark.parametrize("t", [0.2, 0.45, 0.8])
def test_a_layer_on_a_region_in_pieces_has_the_rate_of_the_regions_own_length(split_cap, t):
    geo, mesh = split_cap
    cap = "spar_cap_suction_surface_0"

    def ply(d):
        return LayerExtent("ply", cap, (0.0, Inset(t, d)), 0.001, mesh_lines="span")

    rates = _against_differences(mesh, geo, ply)
    assert any(mesh.partition[r.item] != cap for r in rates) and {r.host for r in rates} == {cap}
    lined = layer_share_rates(mesh, geo, [LayerExtent("ply", cap, (0.0, t), 0.001, mesh_lines="all")])
    # the mesh has no line of the layer on a piece, so it does not follow the layer there
    on_piece = [r for r in lined if region_of(mesh.partition[r.item]) == cap != mesh.partition[r.item]]
    assert on_piece and not any(r.mesh_follows for r in on_piece)
    # nor on an element of the bay where the cap splits, which covers a piece as well (BG-240)
    whole = [r for r in lined if mesh.partition[r.item] == cap and region_only(mesh, r.item, cap)]
    assert whole and all(r.mesh_follows for r in whole)


def test_a_layer_on_a_skin_in_panels_has_the_rate_of_their_summed_length(geo, mesh):
    """A skin is in panels at every section, so its length is that of the panels, on the mesh and on the cut."""
    skin, z = "skin_suction_surface", 1.7
    graph = geo.section_at(z).shell_graph()
    length = sum(np.linalg.norm(np.diff(np.asarray(r.points)[:, :2], axis=0), axis=1).sum()
                 for r in graph.loop if r.name.split(":")[0] == skin)
    cut = probe(BladeField(geo), z)
    for t in (0.1, 0.5, 0.9):
        ply = [LayerExtent("ply", skin, (0.0, t + d), 0.001, mesh_lines="span") for d in (0.0, -STEP, STEP)]
        rates = [r for r in cut.layer_share_rates(ply[:1]) if r.edge == "end"]
        a, b = (cut.layer_assignment([p]) for p in ply[1:])
        change = np.array([sum(y) - sum(x) for x, y in zip(a.layer_shares, b.layer_shares)]) / 2.0
        want = _change(rates, len(change), lambda _z: STEP * length, "forward")
        assert np.count_nonzero(want) == 1
        np.testing.assert_allclose(change, want, atol=1e-3 * STEP * length)  # (R9.12)
    zs = np.asarray(mesh.stations)
    rates = layer_share_rates(mesh, geo, [ply[0]])
    assert rates and {r.host for r in rates} == {skin} and not any(r.mesh_follows for r in rates)
    moved = (_shares(mesh, geo, [ply[2]], "ply") - _shares(mesh, geo, [ply[1]], "ply")) / 2.0
    lengths = np.array([sum(np.linalg.norm(np.diff(np.asarray(r.points)[:, :2], axis=0), axis=1).sum()
                            for r in geo.section_at(s).shell_graph().loop if r.name.split(":")[0] == skin) for s in zs])
    want = _change([r for r in rates if r.edge == "end"], len(moved), lambda s: STEP / np.interp(s, zs, 1.0 / lengths), "forward")
    plain = np.ones(len(moved), bool)
    plain[[r.item for r in rates if r.rounded or r.on_boundary]] = False
    np.testing.assert_allclose(moved[plain], want[plain], atol=1e-3 * STEP * lengths.max())  # (R9.12)


# -- a ply end beside a mesh row (R9.45) ---------------------------------------------

@pytest.mark.parametrize("window, share", [
    ((1.0, 1.507), 0.07), ((1.0, 1.593), 0.93), ((1.593, 2.0), 0.07), ((1.507, 2.0), 0.93),
], ids=["ends past the row", "ends before the next", "starts before the next", "starts past the row"])
@pytest.mark.parametrize("mesh_lines", ["span", "all"])
def test_a_ply_end_carried_over_part_of_a_bay_has_the_rate_at_the_share_of_the_bay(geo, window, share, mesh_lines):
    """The edge moves more towards the tip, so its rates belong to the edge inside the window, not at the far row."""
    zs = [1.0, 1.5, 1.6, 2.0]

    def ply(d, lines="span"):
        metres = TableLaw([0.0, 4.0], [0.0, 4.0 * d])
        return LayerExtent("ply", HOST, (0.0, Inset(0.43, metres)), 0.001, z_range=window, mesh_lines=lines)

    # with a line at the edge, the edge is a side of the elements: the rates are one-sided there
    mesh = shell_mesh(geo, h=0.08, zs=zs, sub_partitions=[ply(0.0, mesh_lines)])
    assert np.abs(np.asarray(mesh.stations) - (window[1] if window[0] == 1.0 else window[0])).min() > 1e-3
    z = np.asarray(mesh.nodes)[:, 2]
    if mesh_lines == "span":
        rates = _against_differences(mesh, geo, ply, lambda s: STEP * s)
    else:
        rates = [r for r in layer_share_rates(mesh, geo, [ply(0.0)]) if r.edge == "end"]
        here = _shares(mesh, geo, [ply(0.0)], "ply")
        for side, sign in (("backward", -1.0), ("forward", 1.0)):
            change = _shares(mesh, geo, [ply(sign * STEP)], "ply") - here
            want = _change(rates, len(change), lambda s: sign * STEP * s, side)
            np.testing.assert_allclose(change, want, atol=1e-3 * STEP)  # (R9.12)
        lined = layer_share_rates(mesh, geo, [ply(0.0, "all")])
        assert lined and all(r.mesh_follows for r in lined)
    in_bay = [r for r in rates if abs(z[list(mesh.elements[r.item])].min() - 1.5) < 1e-9]
    assert in_bay and all(window[0] <= v <= window[1] for r in rates for v in r.z)
    whole = layer_share_rates(mesh, geo, [replace(ply(0.0), z_range=None)])
    for r in in_bay:
        full = next(w for w in whole if w.item == r.item and w.edge == "end")
        for got, all_span in ((r.backward, full.backward), (r.forward, full.forward)):
            assert sum(got) == pytest.approx(share * sum(all_span), rel=0.02)  # (R9.12): the host narrows by 1 % over the bay


@pytest.mark.parametrize("end, carried", [(1.5005, False), (1.5995, True)])
def test_a_ply_end_rounded_to_a_row_has_the_rates_of_the_report(geo, end, carried):
    """A window that covers under 1 % of a bay has no layer there and no rate; one that leaves under 1 % has all of both."""
    def ply(d):
        return LayerExtent("ply", HOST, (0.0, Inset(0.4, 0.03 + d)), 0.001, z_range=(1.0, end), mesh_lines="span")

    mesh = shell_mesh(geo, h=0.08, zs=[1.0, 1.5, 1.6, 2.0], sub_partitions=[ply(0.0)])
    rates = _against_differences(mesh, geo, ply)
    z = np.asarray(mesh.nodes)[:, 2]
    assert not any(r.rounded for r in rates)
    assert any(z[list(mesh.elements[r.item])].min() > 1.4 for r in rates) == carried


def test_a_carried_ply_end_on_a_region_in_pieces_has_the_regions_rate_at_the_share_of_the_bay(split_cap):
    geo, mesh = split_cap
    cap = "spar_cap_suction_surface_0"

    def ply(d):
        return LayerExtent("ply", cap, (0.0, Inset(0.45, d)), 0.001, z_range=(7.0, 8.03), mesh_lines="span")

    rates = _against_differences(mesh, geo, ply)
    z = np.asarray(mesh.nodes)[:, 2]
    assert any(z[list(mesh.elements[r.item])].min() > 7.9 and mesh.partition[r.item] != cap for r in rates)
