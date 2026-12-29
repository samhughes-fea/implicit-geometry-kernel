"""The partition-conformal solid mesh of a section (decision 0049, BG-106).

Closure checks against the section's own regions (``blade.solid_regions``): the mesh
covers the same material, element by element inside one region, and conforms (every
interior edge is shared by two elements with the same mid-side node).
"""

from collections import Counter

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import BladeConcept, solid_regions
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.mesh import SectionSolidMesh, section_solid_mesh
from implicit_geometry_kernel.mesh.solid.section import (
    _boundary_rings,
    _check_elements,
    _edge_curvatures,
    _Mesher,
    _spline,
    _without_stubs,
)
from implicit_geometry_kernel.provenance import capture_events
from tests.test_shell_topology import _09_stations

H = 0.01


def _cut(layout: str, trailing_edge: str, foil: str = "2418"):
    af = Airfoil.naca4(foil)
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, layout, 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge=trailing_edge)
    return geo.section_at(2.5)


# one layout per mesher feature: a two-run loop with no webs (0A), plain box spar, a
# pinched trailing edge, a cap face on a run end (1C), four webs and their extra row
# lines (4A), angled webs that cut a cap down to the skin (4C), and a slanted web
# landing on a cap face (5D)
CASES = [
    ("0A-LC-0R", "medial"),
    ("2D-F-LC-0R", "medial"),
    ("2D-F-LC-0R", "pinch"),
    ("1C-F-PA-0R", "medial"),
    ("4A-CN-LC-0R", "medial"),
    ("4C-CN-LC-0R", "medial"),
    ("5D-CN-LC-0R", "medial"),
]


@pytest.fixture(scope="module", params=CASES, ids=["-".join(c) for c in CASES])
def meshed(request):
    cut = _cut(*request.param)
    return cut, section_solid_mesh(cut, element_size=H, order=2), {r.name: r for r in solid_regions(cut)}


def _corner_edges(mesh: SectionSolidMesh):
    for e, el in enumerate(mesh.elements):
        n = 4 if mesh.kinds[e].startswith("Q") else 3
        for i in range(n):
            a, b = int(el[i]), int(el[(i + 1) % n])
            mid = int(el[n + i]) if mesh.order == 2 else -1
            yield e, (min(a, b), max(a, b)), mid


def test_every_element_is_valid(meshed):
    _, mesh, _ = meshed
    assert np.all(mesh.min_jacobians() > 0.0)
    assert set(mesh.kinds) <= {"Q8", "T6"}


def test_the_mesh_covers_the_section_material(meshed):
    """Total area: the regions are chord polylines, the mesh follows the true curves."""
    _, mesh, regions = meshed
    total = sum(r.area for r in regions.values())
    assert sum(mesh.region_areas().values()) == pytest.approx(total, rel=2e-4)  # R7.4: polylines vs true curves
    assert float(mesh.element_areas().sum()) == pytest.approx(sum(mesh.region_areas().values()), rel=1e-12)


def test_every_region_matches_the_mesh(meshed):
    """One region set (decision 0050 rule 2): the regions end on the mesh's columns, split
    the trailing-edge wedge on its medial axis and give a cap whole to its partition, so
    each region's mesh area matches its polygon to the polylines' fidelity."""
    _, mesh, regions = meshed
    areas = mesh.region_areas()
    assert set(areas) == set(regions)
    for name, r in regions.items():
        assert areas[name] == pytest.approx(r.area, rel=3e-3), name  # R7.4: polylines vs true curves


def test_the_mesh_conforms(meshed):
    """Each corner edge is in one element (the outer mould line) or two, with one mid node."""
    _, mesh, _ = meshed
    count = Counter()
    mids: dict[tuple[int, int], set[int]] = {}
    for _, edge, mid in _corner_edges(mesh):
        count[edge] += 1
        mids.setdefault(edge, set()).add(mid)
    assert max(count.values()) == 2
    assert all(len(m) == 1 for m in mids.values())
    # the free edges close into one ring: the outer mould line (cores are filled)
    free = [e for e, c in count.items() if c == 1]
    degree = Counter(k for e in free for k in e)
    assert set(degree.values()) == {2}
    # no hanging nodes: a mid-side node is never a corner
    corners = {k for _, edge, _ in _corner_edges(mesh) for k in edge}
    assert not corners & {m for m in mids_of(mesh)}


def mids_of(mesh: SectionSolidMesh) -> set[int]:
    return {mid for _, _, mid in _corner_edges(mesh) if mid >= 0}


def test_layers_are_recorded(meshed):
    cut, mesh, regions = meshed
    for e in range(mesh.n_elements):
        assert mesh.region[e] in regions
        assert mesh.region_kind[e] == regions[mesh.region[e]].kind
        if mesh.region_kind[e] in ("skin", "cap", "web"):
            assert mesh.layer[e], e


def test_first_order_has_the_same_corners():
    cut = _cut("2D-F-LC-0R", "medial")
    q2 = section_solid_mesh(cut, element_size=H, order=2)
    q1 = section_solid_mesh(cut, element_size=H, order=1)
    assert set(q1.kinds) <= {"Q4", "T3"}
    assert q1.n_elements == q2.n_elements
    corners = {int(k) for e, el in enumerate(q2.elements) for k in el[: (4 if q2.kinds[e] == "Q8" else 3)]}
    np.testing.assert_allclose(q1.nodes, q2.nodes[sorted(corners)], atol=1e-12)
    assert np.all(q1.min_jacobians() > 0.0)


def test_area_converges_with_element_size():
    """The quadratic mesh's area is independent of h to well below the polyline gap."""
    cut = _cut("2D-F-LC-0R", "medial")
    a = [sum(section_solid_mesh(cut, element_size=h, order=2).region_areas().values()) for h in (0.02, 0.01)]
    assert a[0] == pytest.approx(a[1], rel=1e-5)


def test_rows_per_layer_and_walls_only():
    cut = _cut("2D-F-LC-0R", "medial")
    one = section_solid_mesh(cut, element_size=H, order=2)
    two = section_solid_mesh(cut, element_size=H, order=2, rows_per_layer=2)
    walls = section_solid_mesh(cut, element_size=H, order=2, regions="walls")
    area = sum(one.region_areas().values())
    assert sum(two.region_areas().values()) == pytest.approx(area, rel=1e-6)
    assert "core" not in set(walls.region_kind)
    assert all(np.all(m.min_jacobians() > 0.0) for m in (two, walls))
    # each element records its row within its layer (decision 0050 rule 3)
    # (a web's rows are split further where a loop station's line crosses it)
    core = np.asarray([k == "core" for k in two.region_kind])
    loop = np.asarray([k not in ("core", "web") for k in two.region_kind])
    assert set(two.row[loop]) == {0, 1}
    assert set(two.row[core]) == {-1}
    assert np.all(two.row[~core] >= 0)
    for name in {r for r, k in zip(two.region, two.region_kind) if k not in ("core", "web")}:
        rows = two.row[np.asarray(two.region) == name]
        assert np.sum(rows == 0) == np.sum(rows == 1), name


def test_the_mesh_carries_its_provenance():
    """Decision 0050 rules 8 and 11: the geometry digest of the section's shell graph,
    the options, and a clamp event (with its margin) for each cap face moved onto a run end."""
    cut = _cut("1C-F-PA-0R", "medial")
    mesh = section_solid_mesh(cut, element_size=H, order=2)
    record = mesh.provenance()
    assert record["product"] == "section_solid_mesh"
    assert len(record["inputs_digest"]) == 64
    assert record["inputs_digest"] == section_solid_mesh(cut, element_size=2 * H).provenance()["inputs_digest"]
    assert record["element_size"] == H and record["n_elements"] == mesh.n_elements
    clamps = [e for e in record["events"] if e["kind"] == "clamp"]
    assert clamps
    assert all(0.0 < e["data"]["moved_m"] and e["data"]["margin_m"] >= 0.0 for e in clamps)


def test_bad_options_are_refused():
    cut = _cut("2D-F-LC-0R", "medial")
    with pytest.raises(ValueError):
        section_solid_mesh(cut, order=3)
    with pytest.raises(ValueError):
        section_solid_mesh(cut, element_size=-1.0)


def test_wall_frames_are_3d_and_carry_the_tilt():
    """Decision 0050 rule 6 (0044, 0046): each wall element stores its frame E in xyz,
    e3 the field's wall normal and e1 the projected axis tangent. On a twisted, tapered
    blade e1 leaves the section plane (the fibre tilt); on a prismatic one it is the axis.
    A jet brings its own field."""
    from implicit_geometry_kernel.blade import BladeField, probe

    af = Airfoil.naca4("2418")
    twisted = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, twist=0.0, pitch_axis=0.3)]
    prismatic = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(6.0, 1.0, af, pitch_axis=0.3)]
    tilts = []
    for stations in (twisted, prismatic):
        geo = BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="medial")
        mesh = section_solid_mesh(geo.section_at(2.5), element_size=H, field=BladeField(geo))
        frames = mesh.basis
        core = np.array([k == "core" for k in mesh.region_kind])
        loop_or_web = np.array([k in ("skin", "cap", "web") for k in mesh.region_kind])
        assert np.isnan(frames[core]).all() and not np.isnan(frames[loop_or_web]).any()
        f = frames[loop_or_web]
        np.testing.assert_allclose(np.einsum("eij,ekj->eik", f, f), np.broadcast_to(np.eye(3), f.shape), atol=1e-12)
        # the 2D normal is the in-plane trace of e3
        e3 = f[:, 2, :2] / np.linalg.norm(f[:, 2, :2], axis=1)[:, None]
        assert np.min(np.abs(np.einsum("ij,ij->i", e3, mesh.normal[loop_or_web]))) > 0.999
        tilts.append(float(np.abs(f[:, 0, :2]).max()))
        fibres = mesh.fibre_directions(np.radians(45.0))[loop_or_web]
        np.testing.assert_allclose(np.linalg.norm(fibres, axis=1), 1.0, atol=1e-12)
    assert tilts[0] > 1e-3
    assert tilts[1] < 1e-9
    # without a field the frames are unset; a jet brings its own
    assert np.isnan(section_solid_mesh(_cut("2D-F-LC-0R", "medial"), element_size=H).basis).all()
    geo = BladeGeometry(twisted, "2D-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="medial")
    jet_mesh = section_solid_mesh(probe(BladeField(geo), 2.5), element_size=H)
    assert not np.isnan(jet_mesh.e1[np.array([k == "skin" for k in jet_mesh.region_kind])]).any()


# ----------------------------------------------------------------------------- derivatives (decision 0050 rule 10)
Z_STATION = 3.0     # a station of the blade field (its refinement midpoint), where field and builder agree


def _geo(layout: str):
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, layout, 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="medial")


def _area_rates(mesh, velocity, eps=1e-6):
    import dataclasses

    plus = dataclasses.replace(mesh, nodes=mesh.nodes + eps * velocity).region_areas()
    minus = dataclasses.replace(mesh, nodes=mesh.nodes - eps * velocity).region_areas()
    return {k: (plus[k] - minus[k]) / (2 * eps) for k in plus}


def _region_rates(geo, parameter, z, h):
    from implicit_geometry_kernel.blade.parameters import parameter_value, with_parameter

    p0 = parameter_value(geo, parameter)
    plus = {r.name: r.area for r in solid_regions(with_parameter(geo, parameter, p0 + h).section_at(z))}
    minus = {r.name: r.area for r in solid_regions(with_parameter(geo, parameter, p0 - h).section_at(z))}
    return {k: (plus[k] - minus[k]) / (2 * h) for k in plus}


def test_node_records_place_the_wall_nodes_on_the_field():
    """Each wall node is a function of the field through its record (run, t, stack entry,
    fraction): at a field station it reproduces the node to the field's fidelity."""
    from implicit_geometry_kernel.blade import BladeField

    geo = _geo("2D-F-LC-0R")
    field = BladeField(geo)
    assert Z_STATION in field.stations
    mesh = section_solid_mesh(geo.section_at(Z_STATION), element_size=H)
    placed = mesh.node_positions(field)
    wall = ~np.isnan(placed).any(axis=1)
    assert wall.sum() > 0.3 * mesh.n_nodes
    assert set(np.asarray(mesh.region_kind)[[i for i, el in enumerate(mesh.elements)]]) >= {"skin", "web", "core"}
    miss = np.linalg.norm(placed[wall] - mesh.nodes[wall], axis=1)
    assert np.percentile(miss, 99) < 1e-5
    # the worst is a column on a cap's slanted end face, read on its foot's normal
    assert miss.max() < 0.5 * 0.003


@pytest.mark.parametrize("layout", ["2D-F-LC-0R", "4C-CN-LC-0R"])
def test_thickness_velocities_give_the_regions_area_rates(layout):
    """Closure (decision 0045): the web layers' thickness velocities move the web faces
    apart, and the area rates they give are the central differences of the regions'."""
    geo = _geo(layout)
    cut = geo.section_at(Z_STATION)
    mesh = section_solid_mesh(cut, element_size=H)
    velocity = sum(mesh.thickness_velocities(w.layers[0]) for w in cut.shell_graph().webs)
    assert np.all(np.isfinite(velocity))
    got = _area_rates(mesh, velocity)
    want = _region_rates(geo, "shear_web_thickness", Z_STATION, 1e-5)
    for name, rate in want.items():
        if name.startswith(("shear_web", "sandwich_core")):
            assert got[name] == pytest.approx(rate, rel=2e-3), name  # R13.6: region rates by difference
        elif name.startswith("spar_cap") and layout == "2D-F-LC-0R":
            # the caps end at the webs: their end faces slide with the webs' (R5.7). The other
            # layout's webs end on their caps, which stay whole as the walls beside them do
            assert got[name] == pytest.approx(rate, rel=2e-2), name  # R13.6: region rates by difference
        else:
            assert abs(got[name]) < 1e-3 * want["shear_web_0"], name


def test_sub_layer_thickness_velocities_add_up_to_the_layers():
    """One sub-layer's own thickness (a consumer's ply): weighted by the shares the
    sub-layers' velocities are the layer's, on a skin and on a web."""
    cut = _geo("2D-F-LC-0R").section_at(Z_STATION)
    graph = cut.shell_graph()
    skin = next(r.layers[0] for r in graph.loop if r.kind == "skin")
    web = graph.webs[0].layers[0]
    parts = {skin: [1.0, 2.0, 1.0], web: [3.0, 1.0]}
    mesh = section_solid_mesh(cut, element_size=H, split=parts)
    for key, split in parts.items():
        each = [mesh.thickness_velocities(key, sublayer=j) for j in range(len(split))]
        whole = sum(p / sum(split) * v for p, v in zip(split, each))
        assert np.allclose(whole, mesh.thickness_velocities(key), atol=1e-12)
        with pytest.raises(ValueError, match="sub-layer"):
            mesh.thickness_velocities(key, sublayer=len(split))
    # each sub-layer gains area at the rate of its own length and takes it from what lies
    # inside (the skin keeps its outer mould line) or beside (the web keeps its mid-line);
    # the other sub-layers only shift, so their areas change by the wall's curvature alone
    import dataclasses

    def rates(velocity, key, eps=1e-6):
        moved = [dataclasses.replace(mesh, nodes=mesh.nodes + sign * eps * velocity).element_areas() for sign in (1, -1)]
        rate = (moved[0] - moved[1]) / (2 * eps)
        own = [float(rate[(np.asarray(mesh.layer) == key) & (np.asarray(mesh.sublayer) == j)].sum())
               for j in range(len(parts[key]))]
        return own, float(rate.sum())

    for key, split in parts.items():
        lengths = []
        for j in range(len(split)):
            own, total = rates(mesh.thickness_velocities(key, sublayer=j), key)
            lengths.append(own[j])
            others = [abs(r) for i, r in enumerate(own) if i != j]
            assert own[j] > 0.1 and max(others) < 0.02 * own[j]  # the wall's curvature times its thickness
            assert abs(total) < 1e-3 * own[j]  # the section's outline does not move
        assert max(lengths) - min(lengths) < 0.02 * max(lengths)
    # on a web the faces move apart about the mid-line, whichever sub-layer grows
    faces = [i for i in range(mesh.n_nodes) if mesh.node_host[i] == graph.webs[0].name]
    for j in range(2):
        v = mesh.thickness_velocities(web, sublayer=j)[faces]
        along = v @ np.asarray(mesh.normal[next(e for e in range(mesh.n_elements) if mesh.layer[e] == web)])
        assert along.min() == pytest.approx(-0.5, abs=1e-9)
        assert 0.499 < along.max() <= 0.5 + 1e-9  # a foot's corner slides along the skin's inner face


def test_field_velocities_follow_the_field_and_are_a_fixed_topology():
    """Decision 0050 rule 10: velocities for a planform parameter come from the field's
    derivative at fixed records, so no mesh is rebuilt. At a field station they match
    the node motion of the same mesh rebuilt either side (same topology)."""
    from implicit_geometry_kernel.blade import BladeField
    from implicit_geometry_kernel.blade.parameters import parameter_value, with_parameter

    geo = _geo("2D-F-LC-0R")
    field = BladeField(geo)
    mesh = section_solid_mesh(geo.section_at(Z_STATION), element_size=H, field=field)
    velocity = mesh.node_velocities(field.derivative("chord[1]"))
    assert velocity.shape == mesh.nodes.shape and np.all(np.isfinite(velocity))
    p0 = parameter_value(geo, "chord[1]")
    h = 1e-5
    plus = section_solid_mesh(with_parameter(geo, "chord[1]", p0 + h).section_at(Z_STATION), element_size=H)
    minus = section_solid_mesh(with_parameter(geo, "chord[1]", p0 - h).section_at(Z_STATION), element_size=H)
    assert plus.n_nodes == minus.n_nodes == mesh.n_nodes
    loop = np.array([host == "loop" and bool(run) for host, run in zip(mesh.node_host, mesh.node_run)])
    moved = (plus.nodes - minus.nodes)[loop] / (2 * h)
    miss = np.linalg.norm(velocity[loop] - moved, axis=1)
    assert np.percentile(miss, 90) < 2e-3 * np.abs(moved).max()
    total = sum(_area_rates(mesh, velocity).values())
    assert total == pytest.approx(sum(_region_rates(geo, "chord[1]", Z_STATION, 1e-4).values()), rel=1e-3)  # R13.6: region rates by difference


def test_span_rates_from_the_field():
    """First and second span rates read the field at fixed records (BG-105); the first
    gives the section's area rate."""
    from implicit_geometry_kernel.blade import BladeField

    geo = _geo("2D-F-LC-0R")
    field = BladeField(geo)
    z = 2.5
    mesh = section_solid_mesh(geo.section_at(z), element_size=H)
    first, second = mesh.span_rates(field)
    assert np.all(np.isfinite(first)) and np.all(np.isfinite(second))
    h = 1e-3
    want = (sum(r.area for r in solid_regions(geo.section_at(z + h)))
            - sum(r.area for r in solid_regions(geo.section_at(z - h)))) / (2 * h)
    assert sum(_area_rates(mesh, first).values()) == pytest.approx(want, rel=5e-3)  # R13.6: region rates by difference


# ---------------------------------------------------------------- the jet's own plane (decision 0050 rule 1)
def _field(bend: float):
    from implicit_geometry_kernel.blade import BladeField

    af = Airfoil.naca4("2418")
    stations = [Station(float(z), 1.0 - 0.05 * z, af, twist=5.0 - z, pitch_axis=0.3, offset=(0.0, bend * z * z))
                for z in range(0, 9)]
    return BladeField(BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008,
                                    shear_web_thickness=0.004, pitch_axis=0.3, trailing_edge="pinch"))


def _distance_to_polyline(p: np.ndarray, line: np.ndarray) -> float:
    a, b = line[:-1], line[1:]
    ab = b - a
    t = np.clip(np.einsum("ij,ij->i", p - a, ab) / np.einsum("ij,ij->i", ab, ab), 0.0, 1.0)
    return float(np.min(np.linalg.norm(a + t[:, None] * ab - p, axis=1)))


def test_on_a_straight_axis_the_normal_plane_mesh_is_the_z_mesh():
    from implicit_geometry_kernel.blade import probe

    fld = _field(0.0)
    # at a station, where the field is the builder's cut (between stations the two
    # differ by the field's gap bound, about 5e-5 m here)
    normal = probe(fld, 4.0, plane="normal")
    on_z = section_solid_mesh(probe(fld, normal.s, plane="z"), element_size=0.03)
    on_normal = section_solid_mesh(normal, element_size=0.03)
    assert on_normal.plane == "normal" and on_z.plane == "z"
    assert on_normal.kinds == on_z.kinds and on_normal.region == on_z.region
    assert np.allclose(on_normal.nodes, normal._plane_xy(on_z.nodes), atol=1e-12)


def test_on_a_bent_axis_the_normal_plane_mesh_reads_the_jets_runs():
    """Its mid-line nodes lie on the jet's runs, and its walls keep their gauge in the plane.

    The z cut projected onto the plane would thin the walls that face the bend by the
    cosine of the axis slope (about 1.5 % here) and put the mid-line off the jet's runs.
    """
    from implicit_geometry_kernel.blade import probe

    fld = _field(0.02)
    jet = probe(fld, 4.3, plane="normal")
    mesh = section_solid_mesh(jet, element_size=0.03)
    assert mesh.plane == "normal"
    assert np.all(mesh.min_jacobians() > 0.0)
    skin_runs = [r.points for r in jet.runs.values() if r.surface == "skin"]
    mid = [i for i, h in enumerate(mesh.node_host) if h == "loop" and mesh.node_n[i] == 0.0]
    assert len(mid) > 20
    worst = max(min(_distance_to_polyline(mesh.nodes[i], line) for line in skin_runs) for i in mid)
    assert worst < 5e-5  # the sagitta of the run's curve over its polyline (1.2e-5 m here)
    # the z cut's mesh projected onto the plane is not on the jet's runs
    on_z = section_solid_mesh(probe(fld, jet.s, plane="z"), element_size=0.03)
    mid_z = [i for i, h in enumerate(on_z.node_host) if h == "loop" and on_z.node_n[i] == 0.0]
    moved = jet._plane_xy(on_z.nodes[mid_z])
    assert max(min(_distance_to_polyline(q, line) for line in skin_runs) for q in moved) > 4 * worst
    # a skin column's two ends are the gauge apart in the plane
    by_a: dict[float, list[int]] = {}
    for i, h in enumerate(mesh.node_host):
        if h == "loop" and mesh.node_run[i].startswith("skin_") and "leading_edge" in mesh.node_run[i]:
            by_a.setdefault(round(float(mesh.node_a[i]), 9), []).append(i)
    spans = [float(np.ptp(mesh.node_n[c])) for c in by_a.values() if len(c) >= 2]
    lengths = [float(np.linalg.norm(mesh.nodes[c[int(np.argmax(mesh.node_n[c]))]] - mesh.nodes[c[int(np.argmin(mesh.node_n[c]))]]))
               for c in by_a.values() if len(c) >= 2]
    # (a column at a run end is mitred, so longer than the gauge; none is shorter)
    assert spans and np.median(lengths) == pytest.approx(0.004, rel=1e-9)
    assert min(lengths) >= 0.004 * (1.0 - 1e-9)
    assert np.allclose(spans, 0.004, rtol=1e-9)


@pytest.mark.parametrize("ulps", [0, 1, -1, 2, -2])
def test_a_sub_layer_of_no_thickness_gives_one_mesh_whatever_the_round_off(ulps):
    """BG-122: two row lines at one depth had two fractions of the stack, and round-off chose.

    The strip beside the trailing edge then took two triangles for a quadrilateral at
    some stations of a blade, which the layered solid refuses as a change of topology.
    """
    skin = 0.003
    for _ in range(abs(ulps)):
        skin = float(np.nextafter(skin, np.inf if ulps > 0 else -np.inf))
    foil = Airfoil.naca4("2418")
    geo = BladeGeometry([Station(0.0, 1.0, foil, pitch_axis=0.3), Station(4.0, 1.0, foil, pitch_axis=0.3)],
                        "2D-F-LC-0R", skin, 0.008, 0.002, pitch_axis=0.3, trailing_edge="pinch")
    cut = geo.section_at(2.0)
    keys = sorted({key for run in cut.shell_graph().loop for key in run.layers if key.startswith("skin_")})
    mesh = section_solid_mesh(cut, element_size=0.08, order=2, regions="walls",
                              split={key: [0.0015, 0.0, 0.0015] for key in keys})
    # the interface between the skin's halves ends at the loop's corner: a column stands there (BG-285)
    assert Counter(mesh.kinds) == {"Q8": 104, "T6": 4} and mesh.n_nodes == 402


@pytest.mark.parametrize("layout, cap, size", [("2D-F-LC-0R", 0.020, None), ("3D-F-LC-0R", 0.008, 0.005)])
def test_a_cap_thicker_than_the_element_size_is_joined_to_its_web_bg155(layout, cap, size):
    """The web is one element long along a cap's end face, as the cap's row is: no slit between the two."""
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, twist=0.0, pitch_axis=0.3)]
    cut = BladeGeometry(stations, layout, 0.003, cap, 0.002, pitch_axis=0.3, trailing_edge="medial").section_at(2.0)
    mesh = section_solid_mesh(cut, element_size=size, regions="walls")
    use = Counter(edge for _, edge, _ in _corner_edges(mesh))
    # every node of the free boundary is on one closed curve; a slit's two ends are on two
    ends = Counter(n for edge, count in use.items() if count == 1 for n in edge)
    assert set(ends.values()) == {2}


def test_a_cap_edge_half_the_loop_from_a_web_foot_does_not_take_the_foot():
    """BG-154: on a symmetric aerofoil the other skin's cap edge is half the loop from a web's
    foot, at the same chordwise position. Its two ends wrapped to opposite signs, so it read as
    a face round the whole loop and the foot moved onto the other skin."""
    af = Airfoil.naca4("0024")
    geo = BladeGeometry([Station(0.0, 0.7, af, pitch_axis=0.3), Station(2.0, 0.7, af, pitch_axis=0.3)],
                        "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3)
    cut = geo.section_at(1.0)
    mesh = section_solid_mesh(cut, element_size=0.05, order=2, regions="walls")
    assert np.all(mesh.min_jacobians() > 0.0)
    walls = {r.name: r.area for r in solid_regions(cut) if r.name in mesh.region_areas()}
    assert sum(mesh.region_areas().values()) == pytest.approx(sum(walls.values()), rel=2e-4)  # R7.4
    # each web runs from the suction side to the pressure side
    for name in ("shear_web_0", "shear_web_1"):
        y = np.concatenate([mesh.nodes[np.asarray(el, int), 1] for el, r in zip(mesh.elements, mesh.region) if r == name])
        assert y.max() > 0.05 and y.min() < -0.05


@pytest.mark.parametrize("layout", ["4C-CN-LC-0R", "5D-CN-LC-0R"])
@pytest.mark.parametrize("n", [2, 3, 4])
def test_a_web_of_several_layers_beside_a_slanted_cap_face_does_not_fold(layout, n):
    """BG-173: the row lines inside such a web ended on the cap's inner face carried on
    past its slanted end, so the web's elements crossed one another."""
    cut = _cut(layout, "medial")
    webs = {key for run in cut.shell_graph().webs for key in run.layers}
    mesh = section_solid_mesh(cut, element_size=0.02, split={key: [1.0] * n for key in webs})
    assert mesh.min_jacobians().min() > 0.0
    plain = section_solid_mesh(cut, element_size=0.02)
    for name, area in plain.region_areas().items():
        assert mesh.region_areas()[name] == pytest.approx(area, rel=1e-6), name


def _pinched(foil: Airfoil, layout: str, skin: float, cap: float, web: float):
    ends = [Station(z, 1.0, foil, pitch_axis=0.3) for z in (0.0, 2.0)]
    return BladeGeometry(ends, layout, skin, cap, web, pitch_axis=0.3, trailing_edge="pinch").section_at(1.0)


@pytest.mark.parametrize("h", [0.02, 0.01, 0.005])
def test_the_last_quadratic_elements_of_a_pinched_edge_are_not_folded(h):
    """BG-156: the mid-side nodes of the edges to the tip stood on the loop's half-way column,
    which nears the edges' first ends as the columns close up, and the elements folded."""
    cut = _pinched(Airfoil.naca4("0009"), "2D-F-LC-0R", 0.003, 0.004, 0.002)
    mesh = section_solid_mesh(cut, element_size=h, order=2, regions="walls")
    assert np.all(mesh.min_jacobians() > 0.0)


def test_a_short_element_beside_a_slanted_cap_face_is_not_folded():
    """BG-156: the same beside a cap's slanted end face, whose inner corner is off its column."""
    foil = Airfoil.naca4("2418")
    ends = [Station(0.0, 1.2, foil, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, foil, pitch_axis=0.3)]
    cut = BladeGeometry(ends, "3D-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="pinch").section_at(2.0)
    mesh = section_solid_mesh(cut, element_size=0.004, order=2, regions="walls")
    assert np.all(mesh.min_jacobians() > 0.0)


@pytest.mark.parametrize("order", [1, 2])
def test_the_tip_of_a_drawn_out_trailing_edge_is_the_outlines_own(order):
    """BG-185: where the skins close slowly (1 degree here) and the outline shuts at its end, the
    mitre of the skins' mid-lines meets far behind the section, and the tip was put there."""
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 81)))
    y = 0.6 * (0.2969 * np.sqrt(x) - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    aft = x > 0.5
    y[aft] = np.minimum(np.maximum(y, 0.006 + 0.02 * (1.0 - x)), 0.4 * (1.0 - x))[aft]
    foil = Airfoil(np.vstack([np.column_stack([x[::-1], y[::-1]]), np.column_stack([x[1:], -y[1:]])]), "drawn out")
    cut = _pinched(foil, "0A-LC-0R", 0.013, 0.0, 0.0)
    skins = sum(r.area for r in solid_regions(cut) if r.name.startswith("skin"))
    for h, tol in ((0.02, 5e-3), (0.005, 5e-4)):
        mesh = section_solid_mesh(cut, element_size=h, order=order, regions="walls")
        assert mesh.nodes[:, 0].max() == pytest.approx(0.7, abs=1e-6)   # the trailing point
        assert np.all(mesh.min_jacobians() > 0.0)
        assert sum(mesh.region_areas().values()) == pytest.approx(skins, rel=tol), h  # R7.4
    # the tail behind the mid-lines' corner has columns of its own, and its outer nodes stay
    # on the outline when the skin thickens
    aft = [i for i, name in enumerate(mesh.node_ident) if name and name[0] == "loop" and name[1][0] in ("tail", "tip")]
    assert len(aft) > 5
    rate = mesh.thickness_velocities(next(r.layers[0] for r in cut.shell_graph().loop))
    outer = [i for i in aft if mesh.node_ident[i][2] == 0]
    assert np.abs(rate[outer]).max() < 1e-9


@pytest.mark.parametrize("base, skin, trailing_edge", [
    (0.006, 0.003, "pinch"), (0.02, 0.003, "pinch"), (0.02, 0.006, "medial"), (0.003, 0.003, "pinch")])
def test_a_square_trailing_edge_corner_is_not_a_thin_wedge_bg190(base, skin, trailing_edge):
    # each stopped with "the thin zone holds no corner of the loop" or "thinner than two wall
    # stacks in more than one place"; at 20 mm the wall's curve also bowed 8 mm off the base (BG-204)
    foil = Airfoil.naca4("0018").with_te_thickness(base)
    ends = [Station(z, 1.0, foil, pitch_axis=0.3) for z in (0.0, 2.0)]
    cut = BladeGeometry(ends, "2D-F-LC-0R", skin, 0.006, 0.004, pitch_axis=0.3,
                        trailing_edge=trailing_edge).section_at(1.0)
    mesh = section_solid_mesh(cut, element_size=0.05)
    assert mesh.min_jacobians().min() > 0.0
    area = sum(float(r.area) for r in solid_regions(cut))
    # R14.7: the elements' curved sides are off the outline's chords by its own sagitta
    assert abs(sum(mesh.region_areas().values()) / area - 1.0) < 1e-4  # R14.7


def test_a_curve_does_not_bow_off_a_long_straight_edge_beside_a_rounded_corner_bg204():
    # a 60 mm straight base between two corners rounded with a point every 2 mm
    turn = np.linspace(0.0, 0.5 * np.pi, 9)[:, None]
    corner = 0.01 * np.hstack([np.sin(turn), 1.0 - np.cos(turn)])
    points = np.vstack([[[-0.02, 0.0], [-0.01, 0.0]], corner, np.column_stack([corner[::-1, 0], 0.08 - corner[::-1, 1]]),
                        [[-0.01, 0.08], [-0.02, 0.08]]])
    t = run_t(points)
    m, ends = _edge_curvatures(t, points, 1e-4)  # R14.1: the bow a 2 mm skin is allowed
    q = np.linspace(0.0, 1.0, 2001)
    at = _spline(t, points, m, q)[0]
    chord = np.column_stack([np.interp(q, t, points[:, i]) for i in (0, 1)])
    assert np.abs(at - chord).max() <= 1e-4  # R14.1
    long = int(np.argmax(np.diff(t)))
    assert ends == [long, long + 1] and not m[long].any()
    one = _edge_curvatures(t, points, np.inf)[0]
    assert np.abs(_spline(t, points, one, q)[0] - chord).max() > 5e-4


def test_two_cells_that_touch_at_a_node_have_a_ring_each_bg197():
    # two unit squares that share the node 2, each walked with its inside on the right; taking any
    # edge out of the shared node made one ring of both, and the two cores were one region
    nodes = np.array([[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [1.0, 2.0], [2.0, 2.0], [2.0, 1.0]])
    edges = [(0, 1), (2, 4), (1, 2), (4, 5), (2, 3), (5, 6), (3, 0), (6, 2)]
    rings = _boundary_rings(edges, nodes)
    assert sorted(sorted(r) for r in rings) == [[0, 1, 2, 3], [2, 4, 5, 6]]
    for ring in rings:
        P = nodes[ring]
        assert np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1]) < 0.0
    # edges that do not close give no ring
    assert _boundary_rings([(0, 1), (1, 2)], nodes) == []


def test_a_stub_at_a_run_end_does_not_turn_the_column_there_bg199():
    # a cut 0.05 mm from a point of the outline: the stub turns 45 degrees from the wall
    points = np.array([[0.0, 0.0], [5e-5, 5e-5], [0.1, 5e-5], [0.2, 5e-5], [0.3, 5e-5]])
    t = run_t(points)
    out = _without_stubs(t, points, 1e-4)  # R14.1: a fraction of the wall's gauge
    assert np.array_equal(out[[0, 2, 3, 4]], points[[0, 2, 3, 4]])
    first, second = out[1] - out[0], out[2] - out[1]
    assert abs(first[0] * second[1] - first[1] * second[0]) < 1e-18 and first @ second > 0.0
    # a first edge longer than the limit, or one that runs on with the wall, stays
    assert np.array_equal(_without_stubs(t, points, 1e-5), points)
    straight = np.column_stack([np.array([0.0, 5e-5, 0.1, 0.2, 0.3]), np.zeros(5)])
    assert np.array_equal(_without_stubs(run_t(straight), straight, 1e-4), straight)


def test_a_mesh_without_one_of_the_sections_regions_is_refused_bg197():
    cut = _cut("2D-F-LC-0R", "medial")
    mesher = _Mesher(cut, H, 1, 1, None, "all")
    areas = mesher.build().region_areas()
    mesher._check_regions(areas)
    core = next(r.name for r in mesher.regions if r.kind == "core")
    cap = next(r.name for r in mesher.regions if r.kind == "cap")
    with pytest.raises(ValueError, match=f"no element of region '{core}'"):
        mesher._check_regions({name: area for name, area in areas.items() if name != core})
    # a cap that another region holds a fifth of; a core may differ by more (BG-205)
    with pytest.raises(ValueError, match=f"of region '{cap}' where the section has"):
        mesher._check_regions({**areas, cap: 0.8 * areas[cap]})
    mesher._check_regions({**areas, core: 0.9 * areas[core]})
    with pytest.raises(ValueError, match=f"of region '{core}' where the section has"):
        mesher._check_regions({**areas, core: 0.7 * areas[core]})
    # a region smaller than one element of the thinnest wall is recorded, not refused
    mesher.regions = [*mesher.regions, type("R", (), {"name": "speck", "kind": "bond", "area": 1e-9})()]
    with capture_events() as events:
        mesher._check_regions(areas)
    assert [e.data["region"] for e in events if e.kind == "clamp"] == ["speck"]
    # hollow cells are not missing cores
    hollow = _Mesher(cut, H, 1, 1, None, "walls")
    hollow._check_regions(hollow.build().region_areas())


@pytest.mark.parametrize("layout, cap, z", [
    ("2D-F-LC-0R", 0.02, 1.0), ("4D-CN-LC-0R", 0.02, 1.0), ("4C-CN-LC-0R", 0.02, 1.0), ("5C-F-LC-0R", 0.04, 3.0)])
def test_a_thick_cap_beside_a_leaning_web_keeps_every_region_bg199(layout, cap, z):
    # a 20 mm cap under a 6 mm skin on the gallery blade: the cap's partition boundary, square to the
    # skin, leaves the web's face inside the cap, and the cap between them is a triangle. The cores
    # beside the web were missing from the mesh and over a hundred elements were folded (BG-197)
    stations = _09_stations()
    axis = ([s.z for s in stations], [s.pitch_axis for s in stations])
    geo = BladeGeometry.from_concept(BladeConcept(layout), stations, 0.006, spar_cap_thickness=cap,
                                     shear_web_thickness=0.004, pitch_axis=axis)
    cut = geo.section_at(z)
    mesh = section_solid_mesh(cut, order=1)
    assert mesh.min_jacobians().min() > 0.0
    want: dict[str, float] = {}
    for r in solid_regions(cut):
        want[r.name] = want.get(r.name, 0.0) + float(r.area)
    got = mesh.region_areas()
    assert set(got) == set(want)
    for name, area in want.items():
        # R14 Section 3.4: a cap that ends on a leaning web's face gives the web the corner between them
        assert abs(got[name] - area) <= 0.02 * area, name  # R14 Section 3.4


def test_a_curved_wall_edge_that_folds_the_needle_on_it_is_made_straight_bg220():
    # two walls meet 40 um apart at a core's corner: the core triangle on the 24 mm wall edge
    # beside it is a needle 40 um high at one end, and the edge bows 20 um into it
    from types import SimpleNamespace

    def cell(apex):
        nodes = [np.array([0.0, 0.0]), np.array([0.024, 0.0]), np.array(apex), np.array([0.012, 2.0e-5])]
        return SimpleNamespace(nodes=nodes, mid={(0, 1): 3}, straight_mid=set())

    needle = cell([0.024, 4.0e-5])
    with capture_events() as events:
        _Mesher._straighten_under(needle, [0, 1, 2])
    assert needle.nodes[3] == pytest.approx([0.012, 0.0], abs=1e-15)
    assert needle.straight_mid == {3}
    assert [e.data["moved_m"] for e in events if e.kind == "clamp"] == pytest.approx([2.0e-5])
    # the same edge under a triangle of its own height keeps its bow
    sound = cell([0.012, 0.02])
    _Mesher._straighten_under(sound, [0, 1, 2])
    assert sound.nodes[3] == pytest.approx([0.012, 2.0e-5], abs=1e-15)
    assert sound.straight_mid == set()


def test_a_mesh_with_an_element_inside_out_is_refused_bg220():
    from dataclasses import replace

    mesh = section_solid_mesh(_cut("2D-F-LC-0R", "medial"), element_size=0.04, order=1)
    _check_elements(mesh)
    core = next(q for q, kind in enumerate(mesh.region_kind) if kind == "core")
    elements = [list(el) for el in mesh.elements]
    elements[core] = elements[core][::-1]
    with pytest.raises(ValueError, match="1 elements of the section solid mesh are inside out"):
        _check_elements(replace(mesh, elements=elements))


@pytest.mark.parametrize("rows, first_ply", [(2, 0.48e-3), (2, 0.49e-3), (3, 0.5e-3), (3, 0.6e-3)])
def test_a_webs_junction_line_beside_one_of_its_row_lines_leaves_no_row_without_width_bg229(rows, first_ply):
    """Under a thick wall the junction's column passes beside the web's mid-line. With two rows a ply its line
    is within the merge distance of a row line of the web, with three (and plies alike) a row line stands
    between it and the mid-line, and with three and a thicker first ply both are so at the two webs. With a first
    ply of 0.49 mm the two lines are just outside the merge distance and their feet on the loop within it."""
    af = Airfoil.naca4("0024")
    web = [first_ply, 0.5e-3, 0.5e-3, 0.5e-3]
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(6.0, 1.0, af, pitch_axis=0.3)]
    cut = BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, sum(web), web_positions=(0.18, 0.48), pitch_axis=0.3,
                        trailing_edge="pinch").section_at(3.0)
    split = {w.label: [t / sum(web) for t in web] if w.kind == "web" else [1 / 6] * 6 if w.kind == "skin" else [1 / 16] * 16
             for w in cut.walls}
    mesh = section_solid_mesh(cut, element_size=0.02, order=2, rows_per_layer=rows, regions="walls", split=split)
    assert np.all(mesh.min_jacobians() > 0.0)
    areas = mesh.region_areas()
    for region in solid_regions(cut):
        if region.kind == "web":
            assert areas[region.name] == pytest.approx(region.area, rel=1e-3)  # R14.6


@pytest.mark.parametrize("base", [0.02, 0.03, 0.04])
def test_a_web_at_the_loops_start_keeps_its_width_beside_a_caps_end_face_bg248(base):
    """The loop starts at the rear web's foot, where the suction cap ends. The web's first row line stood on
    the loop's start at one end, not on the cap's end face 1 mm before it, and the web was a quarter short."""
    x = (1.0 - np.cos(np.linspace(0.0, np.pi, 81))) / 2.0
    y = 0.6 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4) + 0.5 * base * x
    af = Airfoil(np.r_[np.c_[x[::-1], y[::-1]], np.c_[x[1:], -y[1:]]])
    stations = [Station(z, 1.0, af, pitch_axis=0.3) for z in (0.0, 6.0)]
    cut = BladeGeometry(stations, "2D-F-LC-0R", 2e-3, 8e-3, 2e-3, web_positions=(0.18, 0.48), pitch_axis=0.3,
                        trailing_edge="pinch").section_at(3.0)
    areas = section_solid_mesh(cut, element_size=0.02, order=2, regions="walls").region_areas()
    for region in solid_regions(cut):
        if region.kind == "web":
            assert abs(areas[region.name] - region.area) <= 1.0e-6     # 1 mm2 of 200 and more
