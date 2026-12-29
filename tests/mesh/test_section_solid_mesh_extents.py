"""Layers that end inside a wall, in the section solid mesh (R14 Section 3.7, issue #569).

Closure checks: each layer's meshed area is its share of the cut (computed here from the
run's own points and the layer's depth, not from the mesher), the mesh conforms and no
element is inside out, and a wall whose extents are its own layers meshes as it does
without them.
"""

import dataclasses
from collections import Counter
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.interpolate import CubicSpline

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeField, probe
from implicit_geometry_kernel.blade.hosts import piece_map, region_of
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.mesh import section_solid_mesh
from implicit_geometry_kernel.mesh.solid.layer_areas import GivenAreas
from implicit_geometry_kernel.mesh.solid.layer_cover import holes
from implicit_geometry_kernel.mesh.solid.overlaps import check_overlaps, overlap_area
from implicit_geometry_kernel.mesh.solid.section import _Loop
from implicit_geometry_kernel.provenance import capture_events
from implicit_geometry_kernel.structure import GridThickness, LayerExtent, TableLaw
from tests.test_shell_topology import _09_geo

H = 0.02
Z = 3.0  # a station of the blade field, where the field is the cut
SKIN, CAP, WEB = 0.003, 0.008, 0.002


def _geo(layout: str, trailing_edge: str = "medial") -> BladeGeometry:
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, layout, SKIN, CAP, WEB, pitch_axis=0.3, trailing_edge=trailing_edge)


def _own_layers(graph):
    """The walls' own layers, as extents over the whole of each run."""
    return [LayerExtent(f"{key}@{run.name}", run.name, (0, 1), t, position=j, layer=key)
            for run in (*graph.loop, *graph.webs) for j, (key, t) in enumerate(zip(run.layers, run.layer_thicknesses_m))]


def _plies(graph, grow=None, shift=0.0, ramp=False):
    """Three skin plies, four stepped cap plies and a four-ply web, some ending part-way."""
    grow = grow or {}
    out = []

    def add(name, run, window, thickness, position):
        if not callable(thickness):
            thickness = thickness + grow.get(name, 0.0)
        out.append(LayerExtent(f"{name}@{run.name}", run.name, window, thickness, position=position, layer=name))

    for run in graph.loop:
        at_te = "trailing_edge" in run.name
        add("s0", run, (0.0, 1.0), 0.0010, 12)
        add("s1", run, (0.0, 1.0 if at_te else 0.55), 0.0012, 11)
        inner = GridThickness([0.0, 0.3, 0.5, 1.0], [0.0, 6.0], [[1e-4] * 2, [1e-4] * 2, [8e-4] * 2, [8e-4] * 2])
        add("s2", run, (0.3 + shift, 1.0), inner if ramp else 0.0008, 10)
        if len(run.layers) > 1:
            for q in range(4):
                add(f"c{q}", run, (0.04 + 0.03 * (3 - q), 0.96 - 0.04 * (3 - q)), 0.0020, q)
    for run in graph.webs:
        for q, t in enumerate((0.0003, 0.0014, 0.0003)):
            add(f"w{q}", run, (0.0, 1.0), t, q)
        add("wm", run, (0.3 + shift, 0.7), 0.0007, 1.5)
    return out


def _edges(mesh):
    count, mids = Counter(), {}
    for el, kind in zip(mesh.elements, mesh.kinds):
        n = 4 if kind.startswith("Q") else 3
        for i in range(n):
            a, b = int(el[i]), int(el[(i + 1) % n])
            count[min(a, b), max(a, b)] += 1
            if mesh.order == 2:
                mids.setdefault((min(a, b), max(a, b)), set()).add(int(el[n + i]))
    return count, mids


def _assert_sound(mesh):
    """No element inside out, every side shared by at most two elements with one mid-side node, one outline."""
    assert mesh.min_jacobians().min() > 0.0
    count, mids = _edges(mesh)
    assert max(count.values()) == 2
    assert all(len(m) == 1 for m in mids.values())
    assert len(np.unique(np.concatenate([np.asarray(el) for el in mesh.elements]))) == mesh.n_nodes
    free = [side for side, n in count.items() if n == 1]
    assert set(Counter(k for side in free for k in side).values()) == {2}
    # the free sides are one closed line: the section's outline, no slit and no hole
    after = {}
    for a, b in free:
        after.setdefault(a, []).append(b)
        after.setdefault(b, []).append(a)
    seen, todo = set(), [free[0][0]]
    while todo:
        k = todo.pop()
        if k not in seen:
            seen.add(k)
            todo += after[k]
    assert len(seen) == len(after)


def _by_run_and_layer(mesh):
    out: dict = {}
    for run, layer, area in zip(mesh.element_run, mesh.layer, mesh.element_areas()):
        out[run, layer] = out.get((run, layer), 0.0) + float(area)
    return out


def _band_area(run, inside, t0, t1, outer, inner):
    """The area between two depths under the outer mould line, from the run's points alone."""
    points = np.asarray(run.points, float)[:, :2]
    curve = CubicSpline(run_t(points), points)
    t = np.linspace(t0, t1, 800)
    at, along = curve(t), curve(t, 1)
    normal = np.column_stack([along[:, 1], -along[:, 0]]) / np.linalg.norm(along, axis=1)[:, None]
    normal *= np.sign(np.sum(normal[len(t) // 2] * (at[len(t) // 2] - inside)))
    ring = np.vstack([at + (0.5 * SKIN - outer) * normal, (at + (0.5 * SKIN - inner) * normal)[::-1]])
    x, y = ring.T
    return 0.5 * abs(float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)))


CASES = [("2D-F-LC-0R", "medial"), ("2D-F-LC-0R", "pinch"), ("4C-CN-LC-0R", "medial"), ("5D-CN-LC-0R", "pinch")]


@pytest.fixture(scope="module", params=CASES, ids=["-".join(c) for c in CASES])
def stepped(request):
    cut = _geo(*request.param).section_at(Z)
    extents = _plies(cut.shell_graph())
    return cut, extents, section_solid_mesh(cut, element_size=H, extents=extents)


def test_layers_that_end_mesh_soundly(stepped):
    _assert_sound(stepped[2])


def test_each_layers_area_is_its_share_of_the_cut(stepped):
    """Skins and caps against the band between the layer's depths, on the runs no web cuts
    into and off the trailing edge's wedge; webs against thickness times length."""
    cut, extents, mesh = stepped
    graph = cut.shell_graph()
    got = _by_run_and_layer(mesh)
    inside = np.mean(np.vstack([np.asarray(r.points)[:, :2] for r in graph.loop]), axis=0)
    checked = 0
    for run in graph.loop:
        if "trailing_edge" in run.name:
            continue
        mine = sorted((e for e in extents if e.host == run.name), key=lambda e: -e.position)
        cuts = sorted({t for e in mine for t in e.t_range} | {0.0, 1.0})
        want: dict = {}
        for t0, t1 in zip(cuts[:-1], cuts[1:]):
            depth = 0.0
            for e in mine:
                if e.t_range[0] <= t0 and t1 <= e.t_range[1]:
                    want[e.layer] = want.get(e.layer, 0.0) + _band_area(run, inside, t0, t1, depth, depth + e.thickness)
                    depth += e.thickness
        # the runs end on the mitre of two normals, not on their own, at the leading edge;
        # a web that stands through a cap takes its width out of it
        webs = sum(np.min(np.linalg.norm(np.asarray(run.points)[1:-1, :2] - np.asarray(w.points)[end, :2], axis=1)) < SKIN
                   for w in graph.webs for end in (0, -1))
        for layer, area in want.items():
            if layer.startswith("c") and webs:
                continue
            assert got[run.name, layer] == pytest.approx(area, rel=1e-3), (run.name, layer)  # R14.7: the elements' chords
            checked += 1
    assert checked >= 6
    for run in graph.webs:
        length = float(np.linalg.norm(np.diff(np.asarray(run.points)[[0, -1], :2], axis=0)))
        assert got[run.name, "wm"] == pytest.approx(0.0007 * 0.4 * length, rel=1e-9)


def test_the_outer_mould_line_does_not_move(stepped):
    """The layers step on the inside: the section's outline is the plain mesh's to the elements' chords."""
    cut, _, mesh = stepped
    plain = section_solid_mesh(cut, element_size=H)
    assert mesh.element_areas().sum() == pytest.approx(plain.element_areas().sum(), rel=1e-5)


def test_the_elements_carry_their_stack(stepped):
    """Each wall element's stack holds its own layer at its position, and is what the extents give there."""
    _, extents, mesh = stepped
    t0 = {(e.host, e.layer): e for e in extents}
    walls = 0
    for e in range(mesh.n_elements):
        if mesh.region_kind[e] == "core":
            assert mesh.element_stack[e] == -1
            continue
        stack = mesh.wall_stacks[mesh.element_stack[e]]
        assert mesh.layer[e] in [key for key, _ in stack]
        walls += 1
        run, t = mesh.element_run[e], float(mesh.element_t[e])
        if run.startswith("skin") and "leading_edge" in run and min(abs(t - 0.55), abs(t - 0.3)) > 0.05:
            want = tuple(key for key in ("s2", "s1", "s0") if t0[run, key].t_range[0] <= t <= t0[run, key].t_range[1])
            assert tuple(key for key, _ in stack) == want
    assert walls > 200


def test_a_hole_in_a_layer_is_found_bg276():
    """A layer whose elements are taken away over part of its window has a hole there; whole, it has none."""
    cut = _geo("2D-F-LC-0R").section_at(Z)
    graph = cut.shell_graph()
    mesh = section_solid_mesh(cut, element_size=H, extents=_own_layers(graph))
    length = max(b for _, b in graph.arc_intervals().values())
    cap = next(r.name for r in graph.loop if r.name.startswith("spar_cap_suction"))
    start, end = graph.arc_intervals()[cap]
    window = [("spar_cap_suction_surface", cap, start, end)]
    assert holes(mesh, window, length, 1e-6) == []
    at = [q for q, (r, key) in enumerate(zip(mesh.region, mesh.layer)) if r == cap and key == window[0][0]]
    middle = [q for q in at if abs(mesh.node_a[mesh.elements[q][:4]].mean() - 0.5 * (start + end)) < 0.2 * (end - start)]
    keep = [q for q in range(len(mesh.elements)) if q not in middle]
    less = dataclasses.replace(mesh, **{f: tuple(getattr(mesh, f)[q] for q in keep) for f in
                                        ("elements", "kinds", "region", "layer")})
    ((layer, run, u, v),) = holes(less, window, length, 1e-6)
    ends = np.concatenate([mesh.node_a[mesh.elements[q][:4]] for q in middle])
    assert (layer, run) == window[0][:2] and (u, v) == pytest.approx((ends.min(), ends.max()), abs=1e-9)


def _layer_areas(mesh):
    out = {}
    for key, area in zip(mesh.layer, mesh.element_areas()):
        out[key] = out.get(key, 0.0) + float(area)
    return out


@pytest.mark.parametrize("tilt", [0.0, 6.0])
def test_a_cap_layer_runs_on_under_a_web_that_passes_through_the_cap_bg276(tilt):
    """Two sandwich webs, each 6 % of the cap's width, stand on the caps: every cap layer keeps its whole
    area, thickness times arc, and the webs end on the wall's inner face. The caps were 12 % short, with no error."""
    af = Airfoil.naca4("2418")
    geo = BladeGeometry([Station(z, 1.0, af, pitch_axis=0.3) for z in (0.0, 6.0)], "2D-F-LC-0R", SKIN, CAP, 0.018,
                        pitch_axis=0.3, web_positions=(0.24, 0.42), cap_windows=((0.18, 0.48),) * 2, web_tilt_deg=tilt)
    cut = geo.section_at(Z)
    graph = cut.shell_graph()
    extents = [e for e in _own_layers(graph) if not e.host.startswith("shear_web")]
    for run in graph.webs:
        extents += [LayerExtent(f"{key}@{run.name}", run.name, (0.0, 1.0), t, position=q, layer=key)
                    for q, (key, t) in enumerate((("fore", 0.002), ("foam", 0.014), ("aft", 0.002)))]
    mesh = section_solid_mesh(cut, element_size=H, extents=extents)
    _assert_sound(mesh)
    areas = _layer_areas(mesh)
    for side in ("suction", "pressure"):
        runs = [r for r in graph.loop if r.name.startswith(f"spar_cap_{side}")]
        arc = sum(float(np.linalg.norm(np.diff(np.asarray(r.points)[:, :2], axis=0), axis=1).sum()) for r in runs)
        cap = sum(a for key, a in areas.items() if key.startswith(f"spar_cap_{side}"))
        assert cap == pytest.approx(CAP * arc, rel=0.02)         # R14.4: the cap lies inside the mid-line it is measured on


@pytest.mark.parametrize("layout, trailing_edge", CASES)
def test_the_walls_own_layers_as_extents_change_nothing(layout, trailing_edge):
    cut = _geo(layout, trailing_edge).section_at(2.5)
    plain = section_solid_mesh(cut, element_size=H)
    mesh = section_solid_mesh(cut, element_size=H, extents=_own_layers(cut.shell_graph()))
    assert mesh.layer == plain.layer and mesh.kinds == plain.kinds
    assert all(np.array_equal(a, b) for a, b in zip(mesh.elements, plain.elements))
    assert np.allclose(mesh.nodes, plain.nodes, atol=1e-14)
    # (a node on the trailing edge's medial axis is as near either skin; here each is read
    # on the skin whose column it closes)
    same = np.array([a == b for a, b in zip(mesh.node_run, plain.node_run)])
    assert same.mean() > 0.99
    # a node at a run's end is placed to the shell graph's own tolerance, 1e-9 of the section's
    # scale, and the two calls may land on either side of it (seen at the trailing edge's tip)
    assert np.allclose(mesh.node_t[same], plain.node_t[same], atol=1e-8, equal_nan=True)
    assert np.allclose(mesh.node_fraction[same], plain.node_fraction[same], atol=1e-6, equal_nan=True)


@pytest.mark.parametrize("options", [dict(order=1), dict(rows_per_layer=2),
                                     dict(split={"s0": [1, 2], "c1": [1, 1], "w1": [1, 1], "wm": [1, 3]})],
                         ids=["linear", "two-rows", "split"])
def test_the_meshers_options_hold_with_extents(options):
    cut = _geo("2D-F-LC-0R").section_at(Z)
    mesh = section_solid_mesh(cut, element_size=H, extents=_plies(cut.shell_graph()), **options)
    _assert_sound(mesh)
    plain = _by_run_and_layer(section_solid_mesh(cut, element_size=H, extents=_plies(cut.shell_graph())))
    # the linear elements' chords cut the curved layers short
    rel = 2e-2 if options.get("order") == 1 else 1e-6  # R14.7: straight edges at order 1
    for key, area in _by_run_and_layer(mesh).items():
        if key[1]:
            assert area == pytest.approx(plain[key], rel=rel), key


def test_a_layer_that_ramps_along_the_wall():
    """Its elements follow the thickness: the area is the integral of the ramp."""
    cut = _geo("2D-F-LC-0R").section_at(Z)
    graph = cut.shell_graph()
    mesh = section_solid_mesh(cut, element_size=H, extents=_plies(graph, ramp=True))
    _assert_sound(mesh)
    run = next(r for r in graph.loop if r.kind == "skin" and "suction_surface:leading_edge" in r.name)
    got = _by_run_and_layer(mesh)[run.name, "s2"]
    length = float(np.sum(np.linalg.norm(np.diff(np.asarray(run.points)[:, :2], axis=0), axis=1)))
    # (0.1 + 0.8) / 2 mm over a fifth of the run and 0.8 mm over half, on a curved wall
    assert got == pytest.approx(length * (0.2 * 0.45e-3 + 0.5 * 0.8e-3), rel=2e-2)  # R14.7: the wall's curvature left out


def test_random_layups_mesh_soundly():
    """Plies that end anywhere, on the layouts whose webs stand at slanted cap faces."""
    for layout, seed in (("4C-CN-LC-0R", 1), ("4C-CN-LC-0R", 4), ("5D-CN-LC-0R", 13)):
        rng = np.random.default_rng(seed)
        cut = _geo(layout).section_at(2.5)
        extents = []
        for run in cut.shell_graph().loop:
            for q in range(3):
                window = (0.0, 1.0) if q == 2 or "trailing_edge" in run.name else tuple(np.sort(rng.uniform(0, 1, 2)))
                extents.append(LayerExtent(f"s{q}@{run.name}", run.name, window, 0.001, position=10 + q, layer=f"s{q}"))
            if len(run.layers) > 1:
                for q in range(3):
                    window = (rng.uniform(0.0, 0.45), rng.uniform(0.55, 1.0)) if q else (0.0, 1.0)
                    extents.append(LayerExtent(f"c{q}@{run.name}", run.name, window, CAP / 3, position=q, layer=f"c{q}"))
        for run in cut.shell_graph().webs:
            for q in range(4):
                extents.append(LayerExtent(f"w{q}@{run.name}", run.name, (0.0, 1.0), WEB / 4, position=q, layer=f"w{q}"))
            window = tuple(np.sort(rng.uniform(0.25, 0.75, 2)))
            extents.append(LayerExtent(f"wm@{run.name}", run.name, window, 0.0007, position=1.5, layer="wm"))
        mesh = section_solid_mesh(cut, element_size=H, extents=extents)
        _assert_sound(mesh)
        got = sum(a for (_, layer), a in _by_run_and_layer(mesh).items() if layer == "wm")
        runs = {r.name: r for r in cut.shell_graph().webs}
        want = sum(0.0007 * (e.t_range[1] - e.t_range[0])
                   * float(np.linalg.norm(np.diff(np.asarray(runs[e.host].points)[[0, -1], :2], axis=0)))
                   for e in extents if e.layer == "wm")
        assert got == pytest.approx(want, rel=1e-9)


# --------------------------------------------------------------------------- records and rates
def _layer_rates(mesh, velocity, step=1e-6):
    moved = [dataclasses.replace(mesh, nodes=mesh.nodes + s * step * velocity).element_areas() for s in (1, -1)]
    out: dict = {}
    for layer, rate in zip(mesh.layer, (moved[0] - moved[1]) / (2.0 * step)):
        out[layer] = out.get(layer, 0.0) + float(rate)
    return out


def _layer_areas(mesh):
    out: dict = {}
    for layer, area in zip(mesh.layer, mesh.element_areas()):
        out[layer] = out.get(layer, 0.0) + float(area)
    return out


def test_node_records_place_the_nodes_on_the_field():
    geo = _geo("2D-F-LC-0R")
    cut = geo.section_at(Z)
    mesh = section_solid_mesh(cut, element_size=H, extents=_plies(cut.shell_graph()))
    miss = np.linalg.norm(mesh.node_positions(BladeField(geo)) - mesh.nodes, axis=1)
    miss = miss[~np.isnan(miss)]
    assert len(miss) > 0.3 * mesh.n_nodes
    assert np.percentile(miss, 98) < 1e-5
    assert miss.max() < 0.5 * SKIN  # the trailing-edge corner's own columns, as without extents


@pytest.mark.parametrize("layout", ["2D-F-LC-0R", "5D-CN-LC-0R"])
def test_thickness_velocities_of_layers_that_end(layout):
    """A layer's area rate for its own thickness, against the mesh of a layer that is thicker."""
    cut = _geo(layout).section_at(Z)
    graph = cut.shell_graph()
    mesh = section_solid_mesh(cut, element_size=H, extents=_plies(graph))
    step = 1e-6
    for key in ("s0", "s2", "c1", "c3", "wm"):
        velocity = mesh.thickness_velocities(key)
        assert np.all(np.isfinite(velocity))
        up, down = (_layer_areas(section_solid_mesh(cut, element_size=H, extents=_plies(graph, grow={key: s * step})))
                    for s in (1, -1))
        got = _layer_rates(mesh, velocity)
        assert got[key] == pytest.approx((up[key] - down[key]) / (2.0 * step), rel=1e-2), key  # R14.7: the rate at fixed columns


def test_span_rates_follow_an_edge_that_moves():
    """An extent whose end moves along the span: the nodes on it go with it."""
    geo = _geo("2D-F-LC-0R")
    graph = geo.section_at(Z).shell_graph()
    run = next(r for r in graph.loop if "suction_surface:leading_edge" in r.name)
    slope = -0.1  # of the run per metre: the layer loses 0.2 mm² for each millimetre of span

    def extents():
        own = [e for e in _own_layers(graph) if e.host != run.name]
        return own + [LayerExtent("out", run.name, (0.0, 1.0), 0.002, position=2),
                      LayerExtent("in", run.name, (0.0, TableLaw([0.0, 6.0], [0.5 - 3 * slope, 0.5 + 3 * slope])), 0.001,
                                  position=1)]

    mesh = section_solid_mesh(geo.section_at(Z), element_size=H, extents=extents())
    assert mesh.node_edge
    first, _ = mesh.span_rates(BladeField(geo))
    step = 1e-3
    up, down = (_layer_areas(section_solid_mesh(geo.section_at(Z + s * step), element_size=H, extents=extents()))
                for s in (1, -1))
    want = (up["in"] - down["in"]) / (2.0 * step)
    assert abs(want) > 1e-5
    assert _layer_rates(mesh, first)["in"] == pytest.approx(want, rel=2e-2)  # R14.7: the rate at fixed columns


def test_the_normal_plane_takes_extents():
    geo = _geo("2D-F-LC-0R")
    jet = probe(BladeField(geo), Z, plane="normal")
    mesh = section_solid_mesh(jet, element_size=H, extents=_plies(geo.section_at(Z).shell_graph()))
    assert mesh.plane == "normal"
    _assert_sound(mesh)


# --------------------------------------------------------------------------- refusals
def test_what_cannot_be_meshed_is_refused_with_its_reason():
    cut = _geo("2D-F-LC-0R").section_at(Z)
    graph = cut.shell_graph()
    own = _own_layers(graph)
    with pytest.raises(ValueError, match="columns"):
        section_solid_mesh(cut, element_size=H, extents=own, columns=[0.1])
    te = next(r for r in graph.loop if "trailing_edge" in r.name)
    thin = [e for e in own if e.host != te.name] + [LayerExtent("thin", te.name, (0.0, 1.0), 0.0004)]
    with pytest.raises(ValueError, match="does not reach the bond"):
        section_solid_mesh(cut, element_size=H, extents=thin)
    web = graph.webs[0]
    thick = [e for e in own if e.host != web.name] + [LayerExtent("thick", web.name, (0.0, 1.0), 2.0 * WEB)]
    with pytest.raises(ValueError, match="mm thick where a cap ends"):
        section_solid_mesh(cut, element_size=H, extents=thick)


def test_the_extents_are_in_the_provenance():
    cut = _geo("0A-LC-0R").section_at(Z)
    mesh = section_solid_mesh(cut, element_size=H, extents=_own_layers(cut.shell_graph()))
    assert mesh.provenance()["extents"] == [e.name for e in mesh.extents]


def test_a_layer_that_ends_ahead_of_a_drawn_out_tip():
    """The tail's own columns (BG-185) carry the stacks of the two skins, one thinner than the other."""
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 81)))
    y = 0.6 * (0.2969 * np.sqrt(x) - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    aft = x > 0.5
    y[aft] = np.minimum(np.maximum(y, 0.006 + 0.02 * (1.0 - x)), 0.4 * (1.0 - x))[aft]
    foil = Airfoil(np.vstack([np.column_stack([x[::-1], y[::-1]]), np.column_stack([x[1:], -y[1:]])]), "drawn out")
    ends = [Station(z, 1.0, foil, pitch_axis=0.3) for z in (0.0, 2.0)]
    cut = BladeGeometry(ends, "0A-LC-0R", 0.013, 0.0, 0.0, pitch_axis=0.3, trailing_edge="pinch").section_at(1.0)
    extents = [LayerExtent(f"{key}@{run.name}", run.name, (0.2, 1.0) if key == "b" and n == 0 else (0.0, 1.0), t,
                           position=p, layer=key)
               for n, run in enumerate(cut.shell_graph().loop) for p, (key, t) in enumerate((("c", 0.004), ("b", 0.005), ("a", 0.004)))]
    mesh = section_solid_mesh(cut, element_size=H, extents=extents)
    _assert_sound(mesh)
    assert mesh.nodes[:, 0].max() == pytest.approx(0.7, abs=1e-6)
    tail = [i for i, name in enumerate(mesh.node_ident) if name and name[0] == "loop" and name[1][0] in ("tail", "tip")]
    outer = [i for i in tail if mesh.node_ident[i][2] == 0]
    assert len(outer) > 2 and np.abs(mesh.thickness_velocities("b")[outer]).max() < 1e-9


SPLIT_CAP = "spar_cap_suction_surface_0"


@pytest.fixture(scope="module")
def split_cap():
    """A gallery section where a web's foot stands inside the suction cap and parts it into two runs."""
    geo = _09_geo("2C-F-PA-0R")
    z = 8.0
    graph = geo.section_at(z).shell_graph()
    pieces = [r for r in graph.loop if region_of(r.name) == SPLIT_CAP]
    assert len(pieces) == 2 and all(r.name != SPLIT_CAP for r in pieces)
    return geo, z, (*graph.loop, *graph.webs), pieces


@pytest.mark.parametrize("window", [(0.0, 1.0), (0.1, 0.8)])
def test_a_layer_on_a_cap_that_a_web_splits_is_on_both_pieces_bg268(split_cap, window):
    """The layer was in no element, with no error. Its area is its thickness times its length on the cap, and the
    mesh is that of the layer given on each piece."""
    geo, z, runs, pieces = split_cap
    skin = [LayerExtent(f"skin@{r.name}", r.name, (0.0, 1.0), 0.0024, position=2, layer="skin") for r in pieces]
    whole = [LayerExtent("ply", SPLIT_CAP, window, 0.002, position=1, layer="ply")]
    parts = []
    for r in pieces:
        a, b = piece_map(runs, r.name)
        inside = [min(max((w - a) / b, 0.0), 1.0) for w in window]
        parts.append(LayerExtent(f"ply@{r.name}", r.name, tuple(inside), 0.002, position=1, layer="ply"))
    cut = geo.section_at(z)
    on_cap, on_pieces = (section_solid_mesh(cut, element_size=0.05, extents=skin + e) for e in (whole, parts))
    length = sum(float(np.linalg.norm(np.diff(np.asarray(r.points)[:, :2], axis=0), axis=1).sum()) for r in pieces)
    want = 0.002 * (window[1] - window[0]) * length
    # less than on the bare wall: the webs stand through the ply, and it lies inside the wall's bend
    assert 0.8 * want < _layer_areas(on_cap)["ply"] < want
    np.testing.assert_allclose(on_cap.nodes, on_pieces.nodes, atol=1e-12)
    assert on_cap.layer == on_pieces.layer


def test_a_layer_on_a_whole_skin_is_on_every_panel_bg268(split_cap):
    """A skin is always in panels between its caps and webs: a layer hosted on the skin was in none of them."""
    geo, z, runs, _pieces = split_cap
    skin = "skin_pressure_surface"
    panels = [r for r in runs if region_of(r.name) == skin]
    window = (0.05, 0.6)
    base = [LayerExtent(f"base@{r.name}", r.name, (0.0, 1.0), 0.0018, position=2, layer="base") for r in panels]
    parts = []
    for r in panels:
        a, b = piece_map(runs, r.name)
        inside = [min(max((w - a) / b, 0.0), 1.0) for w in window]
        if inside[1] > inside[0]:
            parts.append(LayerExtent(f"ply@{r.name}", r.name, tuple(inside), 0.0006, position=1, layer="ply"))
    whole = LayerExtent("ply", skin, window, 0.0006, position=1, layer="ply")
    on_skin, on_panels = (section_solid_mesh(geo.section_at(z), element_size=0.05, extents=base + e) for e in ([whole], parts))
    assert _layer_areas(on_skin)["ply"] > 0.0
    np.testing.assert_allclose(on_skin.nodes, on_panels.nodes, atol=1e-12)
    assert on_skin.layer == on_panels.layer


def test_span_rates_follow_a_layer_that_ends_on_a_split_cap_bg268(split_cap):
    """The end moves along the cap: the nodes on it go with it, as they do for the same layer given on the pieces with
    the end each piece sees, which moves with the web's foot too."""
    geo, z, _runs, pieces = split_cap
    step = 1e-3
    end = TableLaw([z - step, z + step], [0.8 - 0.05 * step, 0.8 + 0.05 * step])
    skin = [LayerExtent(f"skin@{r.name}", r.name, (0.0, 1.0), 0.0024, position=2, layer="skin") for r in pieces]
    parts = []
    for r in pieces:
        ends = []
        for q in (z - step, z + step):
            graph = geo.section_at(q).shell_graph()
            a, b = piece_map((*graph.loop, *graph.webs), r.name)
            ends.append(min(max((float(end(q)) - a) / b, 0.0), 1.0))
        parts.append(LayerExtent(f"ply@{r.name}", r.name, (0.0, TableLaw([z - step, z + step], ends)), 0.002,
                                 position=1, layer="ply"))
    meshes = [section_solid_mesh(geo.section_at(z), element_size=0.05, extents=skin + e)
              for e in ([LayerExtent("ply", SPLIT_CAP, (0.0, end), 0.002, position=1, layer="ply")], parts)]
    assert meshes[0].node_edge
    field = BladeField(geo)
    whole, given = (m.span_rates(field)[0] for m in meshes)
    edge = sorted({node for node, _k, _end in meshes[0].node_edge})
    assert np.linalg.norm(whole[edge] - np.asarray(given)[edge], axis=1).max() < 1e-3 * np.linalg.norm(whole[edge], axis=1).max()


def test_a_layer_whose_host_is_not_at_the_section_is_recorded(split_cap):
    geo, z, _runs, _pieces = split_cap
    mesh = section_solid_mesh(geo.section_at(z), element_size=0.05,
                              extents=[LayerExtent("ply", "no_such_wall", (0.0, 1.0), 0.002)])
    assert [e.data["host"] for e in mesh.provenance_record().events if "no wall" in e.message] == ["no_such_wall"]


def _held(mesh, layer, run):
    return sum(a for a, k, r in zip(mesh.element_areas(), mesh.layer, mesh.region) if k == layer and r == run)


def _coated_circle(skin, cap):
    """A circle whose thick layer P runs a little onto each cap's end, under a thin coat (BG-293)."""
    th = np.linspace(0.0, 2.0 * np.pi, 81)
    foil = Airfoil(np.c_[0.5 + 0.5 * np.cos(th), 0.5 * np.sin(th)], "circle")
    geo = BladeGeometry([Station(z, 4.6, foil) for z in (0.0, 4.0)], "0B-LC-0R", skin, cap, pitch_axis=0.5,
                        cap_windows=((0.35, 0.65),) * 2, trailing_edge="pinch")
    cut = geo.section_at(2.0)
    ext = []
    for r in cut.shell_graph().loop:
        bands = [("coat", 0.0, 1.0, 0.0005, 9)]
        bands += ([("C", 0.015, 0.985, 0.08, 1), ("P", 0.0, 0.015, 0.08, 1), ("P", 0.985, 1.0, 0.08, 1)]
                  if "cap" in r.name else [("P", 0.0, 1.0, 0.08, 1)])
        ext += [LayerExtent(f"{n}{a}@{r.name}", r.name, (a, b), t, position=p, layer=n) for n, a, b, t, p in bands]
    return cut, ext


@pytest.mark.parametrize("skin, cap", [(0.0005, 0.08), (0.0005, 0.005), (0.0005, 0.0005), (0.04, 0.08), (0.0805, 0.005)])
def test_the_layers_make_the_wall_beside_a_cap_whatever_the_sections_gauges_bg293(skin, cap):
    # equations: every wall is a ring 80.5 mm deep, whose area is pi (R^2 - (R - t)^2)
    cut, ext = _coated_circle(skin, cap)
    mesh = section_solid_mesh(cut, element_size=0.3, regions="walls", extents=ext)
    area, round_off = overlap_area(mesh)
    assert abs(area) <= round_off
    ring = np.pi * (2.3**2 - (2.3 - 0.0805) ** 2)
    assert sum(mesh.element_areas()) == pytest.approx(ring, rel=1.5e-3)  # R14.3, on an outline of 80 sides


@pytest.mark.parametrize("lap", [0.0, 1e-6, 0.25])
def test_the_overlap_of_two_squares_is_its_closed_form_bg293(lap):
    nodes = np.array([(0, 0), (1, 0), (1, 1), (0, 1), (1 - lap, 0), (2, 0), (2, 1), (1 - lap, 1)], float)
    mesh = SimpleNamespace(nodes=nodes, elements=[(0, 1, 2, 3), (4, 5, 6, 7)], kinds=["Q4", "Q4"], region=["a", "b"])
    area, round_off = overlap_area(mesh)
    assert abs(area - lap) <= round_off
    if lap:
        with pytest.raises(ValueError, match=r"lie over each other.*'a' and 'b'.*BG-293"):
            check_overlaps(mesh)
    else:
        check_overlaps(mesh)
    with capture_events() as log:
        check_overlaps(mesh, 1.1 * lap**0.5)            # an overlap within the merging length is reported, not refused
    assert [e.data["area_m2"] for e in log] == ([area] if lap else [])


def test_layers_thicker_than_the_sections_whole_wall_do_not_move_a_caps_end_bg296():
    cut = BladeGeometry([Station(z, 3.0, Airfoil.naca4("2430")) for z in (0.0, 2.0)], "0B-LC-0R", 0.002, 0.005, 0.0,
                        pitch_axis=0.3, cap_windows=((0.2, 0.5),) * 2).section_at(1.0)
    ext = [LayerExtent(f"a@{r.name}", r.name, (0.0, 1.0), 0.04, position=2, layer="a") for r in cut.shell_graph().loop]
    ext += [LayerExtent(f"b@{r.name}", r.name, (0.0, 1.0), 0.02, position=1, layer="b")
            for r in cut.shell_graph().loop if "cap" in r.name]
    mesh = section_solid_mesh(cut, regions="walls", extents=ext)        # BG-297: an IndexError before
    assert np.abs(mesh.nodes[:, :2]).max() < 3.0                        # no node leaves the 3 m chord
    assert set(mesh.layer) == {"a", "b"}


def _cap_layer_on_the_skin(cap, over=0.002):
    """A 50 mm layer C that runs ``over`` past each cap onto the front skin, which has 15 mm of P (BG-302)."""
    front = "skin_pressure_surface:leading_edge"
    cut = BladeGeometry([Station(z, 3.0, Airfoil.naca4("4430"), pitch_axis=0.3) for z in (0.0, 6.0)], "0B-LC-0R", 0.0005,
                        cap, pitch_axis=0.3, cap_windows=((0.3, 0.6),) * 2, trailing_edge="pinch").section_at(3.0)
    ext = []
    for r in cut.shell_graph().loop:
        on = over / np.linalg.norm(np.diff(np.asarray(r.points)[:, :2], axis=0), axis=1).sum() if r.name == front else 0.0
        end = 1.0 if "cap" in r.name else on
        for key, a, b, t, p in (("coat", 0.0, 1.0, 0.0005, 9), ("C", 0.0, end, 0.05, 5), ("P", end, 1.0, 0.015, 1)):
            if b > a:
                ext.append(LayerExtent(f"{key}@{r.name}", r.name, (a, float(b)), t, position=p, layer=key))
    return cut, ext


@pytest.mark.parametrize("cap", [0.005, 0.05])
def test_a_cap_layer_that_runs_onto_the_skin_leaves_the_skin_its_own_bg302(cap):
    cut, ext = _cap_layer_on_the_skin(cap)
    front = "skin_pressure_surface:leading_edge"
    mesh = section_solid_mesh(cut, regions="walls", extents=ext)
    length = np.linalg.norm(np.diff(np.asarray(next(r for r in cut.shell_graph().loop if r.name == front).points)[:, :2],
                                    axis=0), axis=1).sum()
    # R14.14: less than on the bare wall by the wall's bend round the nose, 1.2 % here
    assert _held(mesh, "C", front) == pytest.approx(0.05 * 0.002, rel=0.02)  # R14.3
    assert _held(mesh, "P", front) == pytest.approx(0.015 * (length - 0.002), rel=0.015)  # R14.3


def test_a_layer_meshed_in_place_of_another_is_refused_bg302():
    cut, ext = _cap_layer_on_the_skin(0.05, 0.0)
    mesh = section_solid_mesh(cut, regions="walls", extents=ext)
    loop = _Loop(cut.shell_graph())
    front = "skin_pressure_surface:leading_edge"
    on_cap = ["cap" in r.name for r in loop.runs]
    given = GivenAreas(loop, 0.03, [[] for _ in loop.runs],
                       lambda k, a: [("C", 0.05) if on_cap[k] else ("P", 0.015), ("coat", 0.0005)])
    given.check(mesh)
    swapped = SimpleNamespace(region=mesh.region, layer=["C" if r == front and q == "P" else q for r, q in zip(mesh.region, mesh.layer)],
                              element_areas=mesh.element_areas)
    with pytest.raises(ValueError, match=rf"on '{front}'.*BG-302"):
        given.check(swapped)


def test_the_area_given_to_a_layer_of_a_ring_is_its_closed_form_bg302():
    # a ring's layer between depths d and d + t under an outside radius R: pi ((R - d)^2 - (R - d - t)^2)
    gauge, outer, inner = 0.05, 0.02, 0.03
    th = np.linspace(0.0, 2.0 * np.pi, 721)
    foil = Airfoil(np.c_[0.5 + 0.5 * np.cos(th), 0.5 * np.sin(th)], "circle")
    geo = BladeGeometry([Station(z, 2.0, foil) for z in (0.0, 1.0)], "0A-LC-0R", gauge, 0.0, 0.0, pitch_axis=0.5,
                        trailing_edge="pinch")
    loop = _Loop(geo.section_at(0.5).shell_graph())
    given = GivenAreas(loop, 0.05, [[] for _ in loop.runs], lambda k, a: [("in", inner), ("out", outer)])
    got = {key: sum(p[3] for p in given._parts if p[1] == key) for key in ("in", "out")}
    # (R14.14) on the line the lengths are measured on, an inscribed polygon of 720 sides
    want = {"out": np.pi * (1.0 - (1.0 - outer) ** 2), "in": np.pi * ((1.0 - outer) ** 2 - (1.0 - gauge) ** 2)}
    for key, area in want.items():
        assert got[key] == pytest.approx(area, rel=1e-4)  # R14.3, on a polygon of 720 sides: 1 - pi^2 / (6 * 720^2)


@pytest.mark.parametrize("web,ply,h", [(0.21e-3, 0.0175e-3, 0.03), (0.02, 0.0175e-3, 0.05)])
def test_a_web_ply_thinner_than_the_merge_distance_keeps_its_two_faces_bg288(web, ply, h):
    # the merge distance is 0.001 h: 0.03 and 0.05 mm here, more than the ply
    geo = BladeGeometry([Station(z, 1.0, Airfoil.naca4("2418"), twist=7.0) for z in (0.0, 2.0)], "2D-F-LC-0R", 3e-3, 6e-3, web,
                        pitch_axis=0.3)
    cut = geo.section_at(1.0)
    ext = []
    for r in (*cut.shell_graph().loop, *cut.shell_graph().webs):
        plies = [ply, web - 2.0 * ply, ply] if r in cut.shell_graph().webs else [float(r.thickness)]
        ext += [LayerExtent(f"{p}@{r.name}", r.name, (0.0, 1.0), t, position=p, layer=f"{len(plies)}-{p}") for p, t in enumerate(plies)]
    mesh = section_solid_mesh(cut, element_size=h, extents=ext)
    assert np.all(mesh.min_jacobians() > 0.0)
    for r in cut.shell_graph().webs:
        core = _held(mesh, "3-1", r.name)
        for p in (0, 2):
            # equal lengths of web but for the slant of the feet: half the web's thickness times it, at each end
            assert _held(mesh, f"3-{p}", r.name) == pytest.approx(core * ply / (web - 2.0 * ply), abs=ply * web)
