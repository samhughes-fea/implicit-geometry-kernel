"""The layered solid of a blade on its shell mesh (decision 0049 form 2, decision 0050 rule 7).

Closure checks: the solid fills the regions' volume between the stations, conforms
face to face, keeps every element valid, and puts a column of nodes through the wall
under the shell mesh's nodes (rule 12).
"""

from collections import Counter

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import solid_regions
from implicit_geometry_kernel.mesh import (LayeredSolidMesh, TopologyChangeError, column_shell_mesh, layered_solid_mesh,
                                           shell_mesh)

H = 0.05
_HEX_FACES = ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
_WEDGE_FACES = ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))


def _blade(layout: str, trailing_edge: str, foil: str = "2418", taper: float = 0.8 / 1.2):
    af = Airfoil.naca4(foil)
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3),
                Station(6.0, 1.2 * taper, af, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, layout, 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge=trailing_edge)


def _region_volume(geo, z0: float, z1: float) -> float:
    """Simpson's rule on the regions' total area: exact to the fourth derivative of the area in ``z``."""
    a = [sum(r.area for r in solid_regions(geo.section_at(z))) for z in (z0, 0.5 * (z0 + z1), z1)]
    return (z1 - z0) / 6.0 * (a[0] + 4.0 * a[1] + a[2])


# a prism's five sides, and each five-node face as the triangle and the quadrilateral that a
# wedge and a hexahedron (or a core's two wedges) put on the same five nodes
_PRISM_FACES = [(0, 1, 6, 5), (1, 2, 7, 6), (2, 3, 8, 7), (3, 4, 9, 8), (4, 0, 5, 9),
                (0, 1, 4), (1, 2, 3, 4), (5, 6, 9), (6, 7, 8, 9)]


def _faces(mesh: LayeredSolidMesh) -> Counter:
    count: Counter = Counter()
    for el, kind in zip(mesh.elements, mesh.kinds):
        for f in (_PRISM_FACES if kind == "Penta10" else _HEX_FACES if kind.startswith("Hex") else _WEDGE_FACES):
            count[tuple(sorted(int(el[i]) for i in f))] += 1
    return count


# a box spar with a medial trailing edge (quadratic), four webs whose feet land within
# micrometres of a bay boundary (linear), and a pinched trailing edge
CASES = [("2D-F-LC-0R", "medial", 2), ("4A-CN-LC-0R", "medial", 1), ("2D-F-LC-0R", "pinch", 2)]
ZS = [2.0, 2.25, 2.5]


def test_a_webs_extra_row_lines_pair_across_its_ends_by_order():
    """Two ends' boundaries in one interval make one line, however far apart; no distance decides."""
    from implicit_geometry_kernel.mesh.solid.section import _Mesher

    lines = np.array([-1.0e-3, 1.0e-3])
    paired = _Mesher._pair_extra_lines(lines, [[(1.0e-5, 0.4)], [(9.0e-5, 1.4)]])
    assert paired == [(5.0e-5, 0.4, 1.4)]
    far = _Mesher._pair_extra_lines(lines, [[(-8.0e-4, 0.4)], [(8.0e-4, 1.4)]])
    assert far == [(0.0, 0.4, 1.4)]
    # an own row line between them keeps them apart, and an extra with no partner keeps its line
    split = _Mesher._pair_extra_lines(np.array([-1.0e-3, 0.0, 1.0e-3]), [[(-5.0e-4, 0.4), (2.0e-4, 0.5)], [(5.0e-4, 1.4)]])
    assert split == [(-5.0e-4, 0.4, None), (3.5e-4, 0.5, 1.4)]


def test_one_topology_holds_where_a_run_end_nears_a_web_row_line():
    """A box-spar chunk whose web boundary offsets cross the merge distance between z = 2.5 and 2.75 m."""
    geo = _blade("2D-F-LC-0R", "medial")
    zs = [2.5, 2.75]
    mesh = layered_solid_mesh(geo, column_shell_mesh(geo, h=H, zs=zs), h=H, order=1)
    assert np.all(mesh.volumes() > 0.0)


@pytest.fixture(scope="module", params=CASES, ids=["-".join(map(str, c)) for c in CASES])
def built(request):
    layout, te, order = request.param
    geo = _blade(layout, te)
    shell = column_shell_mesh(geo, h=H, zs=ZS)
    return geo, shell, layered_solid_mesh(geo, shell, h=H, order=order), order


def test_every_element_is_valid_and_has_volume(built):
    _, _, mesh, order = built
    assert set(mesh.kinds) <= ({"Hex20", "Wedge15"} if order == 2 else {"Hex8", "Wedge6"})
    assert np.all(mesh.min_jacobian() > 0.0)
    assert np.all(mesh.volumes() > 0.0)  # no strip of no width between two columns of one name


def test_the_solid_fills_the_regions_between_the_stations(built):
    geo, _, mesh, order = built
    vol = mesh.volumes()
    for k in range(len(mesh.z) - 1):
        exact = _region_volume(geo, float(mesh.z[k]), float(mesh.z[k + 1]))
        # the regions are chord polylines; linear elements are chords of the columns too
        tol = 2e-4 if order == 2 else 5e-3
        assert float(vol[mesh.bay == k].sum()) == pytest.approx(exact, rel=tol)  # R7.4
    assert sum(mesh.region_volumes().values()) == pytest.approx(float(vol.sum()), rel=1e-12)


def test_the_mesh_conforms_face_to_face(built):
    _, _, mesh, _ = built
    count = _faces(mesh)
    assert set(count.values()) <= {1, 2}
    # a face used once is on the boundary: the two end sections and the outer mould surface
    ends = sum(1 for f, c in count.items() if c == 1 and len({int(mesh.node_station[i]) for i in f}) == 1)
    per_section = Counter(int(b) for b in mesh.bay)
    assert ends == per_section[0] + per_section[len(mesh.z) - 2]


def test_stations_share_one_topology_and_lie_on_their_planes(built):
    _, _, mesh, _ = built
    on = mesh.node_station >= 0
    assert np.array_equal(mesh.nodes[on, 2], mesh.z[mesh.node_station[on]])
    per_station = Counter(int(s) for s in mesh.node_station[on])
    assert len(set(per_station.values())) == 1
    per_bay = Counter(int(b) for b in mesh.bay)
    assert len(set(per_bay.values())) == 1
    # a swept element keeps its section element's keys
    assert all(mesh.section.kinds[e][0] == ("Q" if k.startswith("Hex") else "T")
               for e, k in zip(mesh.section_element, mesh.kinds))


def test_a_column_of_solid_nodes_lies_under_the_shell_nodes(built):
    """Decision 0050 rule 12: the shell node at ``(s, a)`` lies on the solid's column at ``(s, a)``."""
    geo, shell, mesh, order = built
    closure = mesh.shell_closure(shell)
    has = np.isfinite(closure)
    # every shell node has a column, but the trailing-edge bond's own node (one a station)
    assert len(shell.nodes) - has.sum() <= len(mesh.z)
    plain = closure[has]
    assert np.median(plain) < 1e-6  # on the column to the shell's own arc-coordinate round trip
    # the worst: a pinched trailing edge, where the shell's corner node is on the mid-line
    # inside the wall and the solid's tip column, on the outer mould line, has no length
    # (7 mm apart here); otherwise a slanted cap end face (under a millimetre)
    assert plain.max() < (0.012 if geo.trailing_edge == "pinch" else 1e-3)
    linked = mesh.node_shell[mesh.node_shell >= 0]
    assert set(linked.tolist()) == set(np.flatnonzero(has).tolist())


def test_elements_carry_keys_and_the_typed_wall_frame(built):
    _, _, mesh, _ = built
    # a core has no wall, and the trailing-edge bond is on no run of the field
    wall = np.array([k not in ("core", "trailing_edge_bond") for k in mesh.region_kind])
    assert wall.any() and (~wall).any()
    assert all(mesh.layer[i] for i in np.flatnonzero(wall))
    e1, e3 = mesh.e1[wall], mesh.e3[wall]
    assert np.allclose(np.linalg.norm(e1, axis=1), 1.0, atol=1e-12)
    assert np.allclose(np.linalg.norm(e3, axis=1), 1.0, atol=1e-12)
    assert np.allclose(np.einsum("ij,ij->i", e1, e3), 0.0, atol=1e-9)
    assert np.all(np.isnan(mesh.e1[[k == "core" for k in mesh.region_kind]]))
    assert mesh.basis.shape == (mesh.n_elements, 3, 3)
    assert LayeredSolidMesh.FIELD_FRAMES["e1"][0] == "xyz"


def test_the_mesh_carries_its_provenance(built):
    geo, _, mesh, order = built
    from implicit_geometry_kernel.blade import geometry_digest

    record = mesh.provenance()
    assert record["inputs_digest"] == geometry_digest(geo, [float(z) for z in mesh.z])
    assert record["order"] == order and record["n_elements"] == mesh.n_elements


def test_a_web_that_ends_inside_the_span_keeps_one_topology():
    """Where the web is gone its foot columns stay and its elements are the core's (decision 0018)."""
    af = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, af, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, af, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "3A-CN-LE-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.3, trailing_edge="pinch")
    zs = [2.8, 3.0, 3.2]
    webs = [{w.name for w in geo.section_at(z).shell_graph().webs} for z in zs]
    assert "shear_web_2" in webs[1] and "shear_web_2" not in webs[2]
    shell = column_shell_mesh(geo, h=0.1, zs=zs)
    mesh = layered_solid_mesh(geo, shell, h=0.1, order=2)
    assert np.all(mesh.min_jacobian() > 0.0)
    regions = [{r for r, b in zip(mesh.region, mesh.bay) if b == k} for k in (0, 1)]
    assert "shear_web_2" in regions[0] and "shear_web_2" not in regions[1]
    vol = mesh.volumes()
    for k in (0, 1):
        assert float(vol[mesh.bay == k].sum()) == pytest.approx(_region_volume(geo, zs[k], zs[k + 1]), rel=2e-4)  # R7.4
    assert set(_faces(mesh).values()) <= {1, 2}


def test_a_chunk_that_runs_past_a_webs_end_into_the_trailing_edge_wedge_is_refused_with_its_stations():
    """A topology event that is not joined yet is refused, never patched over: past the end of
    the aft web the trailing-edge wedge takes in the web's place, and pairs the two skins' columns there
    (the web's end itself is joined: ``tests/mesh/test_layered_solid_drops.py``)."""
    geo = _five_webs()
    shell = column_shell_mesh(geo, h=0.1, zs=[1.85, 3.0])
    with pytest.raises(TopologyChangeError, match=r"z = 3 does not have the topology of z = 1\.85"):
        layered_solid_mesh(geo, shell, h=0.1, order=1)


def _five_webs():
    af = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, af, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, af, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "5D-F-LE-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, trailing_edge="pinch")


def test_a_shell_column_the_trailing_edge_wedge_takes_in_along_the_chunk_is_a_column_at_no_station():
    """On a taper the shell's columns move toward the wedge, whose length the wall stacks set:
    here the last column of one skin is outside it at z = 1.0 and 1.5 and inside it at 1.9, where
    its neighbour on the other skin is no column. Neither is a column of the solid at any
    station (R14.12), so the chunk is one topology; it used to be refused."""
    geo = _five_webs()
    zs = [1.0, 1.5, 1.9]
    shell = column_shell_mesh(geo, h=0.06, zs=zs)
    mesh = layered_solid_mesh(geo, shell, order=1)
    assert np.all(mesh.min_jacobian() > 0.0) and np.all(mesh.volumes() > 0.0)
    assert set(_faces(mesh).values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    per_bay = np.bincount(mesh.bay)
    assert len(per_bay) == 2 and per_bay[0] == per_bay[1]
    # the columns that are left are the shell's: its nodes lie on them
    closure = mesh.shell_closure(shell)
    assert np.nanmedian(closure) < 1e-6
    # and each layer has the volume its sections give, as in a chunk the wedge leaves alone
    vol = mesh.volumes()
    exact = []
    for z in zs:
        area: Counter = Counter()
        for region in solid_regions(geo.section_at(z)):
            for key, share in region.partials:
                area[key] += share.area
            if region.kind == "web":
                area["webs"] += region.polygon.area
        exact.append(area)
    for k in (0, 1):
        dz = zs[k + 1] - zs[k]
        in_bay = mesh.bay == k
        for key in ("spar_cap_suction_surface", "spar_cap_pressure_surface"):
            got = float(vol[in_bay & np.array([lay == key for lay in mesh.layer])].sum())
            assert got == pytest.approx(0.5 * (exact[k][key] + exact[k + 1][key]) * dz, rel=2e-3)  # R14.6: faces on run ends
        webs = float(vol[in_bay & np.array([kind == "web" for kind in mesh.region_kind])].sum())
        assert webs == pytest.approx(0.5 * (exact[k]["webs"] + exact[k + 1]["webs"]) * dz, rel=2e-3)  # R14.6: straight webs


def test_a_webs_shell_column_that_nears_another_of_its_lines_is_a_column_at_no_station():
    """The aft web gets shorter along the taper: its one shell column is clear of the cap's
    row line across the web at z = 1.0 and one line with it at 1.5, where the section mesher
    has no column for it. It is a column of the solid at neither; the chunk used to be refused."""
    geo = _five_webs()
    zs = [1.0, 1.5]
    mesh = layered_solid_mesh(geo, h=0.03, zs=zs, order=1)
    assert np.all(mesh.min_jacobian() > 0.0) and np.all(mesh.volumes() > 0.0)
    assert set(_faces(mesh).values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    areas = [sum(r.polygon.area for r in solid_regions(geo.section_at(z)) if r.kind == "web") for z in zs]
    webs = float(mesh.volumes()[np.array([kind == "web" for kind in mesh.region_kind])].sum())
    assert webs == pytest.approx(0.5 * (areas[0] + areas[1]) * (zs[1] - zs[0]), rel=2e-3)  # R14.6: straight webs


def test_the_wedges_columns_along_the_span_in_quadratic_elements():
    geo = _five_webs()
    mesh = layered_solid_mesh(geo, h=0.06, zs=[1.5, 1.9], order=2)
    assert set(mesh.kinds) <= {"Hex20", "Wedge15"}
    assert np.all(mesh.min_jacobian() > 0.0)
    assert set(_faces(mesh).values()) <= {1, 2}


def test_the_shell_or_its_edge_length_is_needed():
    with pytest.raises(ValueError, match="edge length"):
        layered_solid_mesh(_blade("0A-LC-0R", "pinch"))


def test_a_shell_node_at_the_loop_seam_names_the_column_at_zero():
    """The loop's arc coordinate is periodic: a shell node read at ``a = L`` is the column at ``a = 0``."""
    from types import SimpleNamespace

    from implicit_geometry_kernel.mesh.solid.layered import _shell_links

    length = 2.0
    section = SimpleNamespace(n_nodes=2, node_ident=(("loop", ("col", 0), 0), ("loop", ("col", 1), 0)),
                              node_a=np.array([0.0, 1.0]), node_host=("loop", "loop"))
    cols = {0.0: ([(7, length), (8, 1.0)], {})}
    links = _shell_links(section, [section], cols, np.array([0.0]), H, [length])
    assert links[0].tolist() == [7, 8]


def test_span_mid_side_nodes_follow_the_field_between_stations():
    """Decision 0050 rules 1 and 10: carried onto the field, a bay's span edges bulge with the twist.

    The stations keep their nodes; the outer mould line's mid-side nodes land several
    times nearer the true outline at the bay's middle than the chords' middles do.
    """
    shapely = pytest.importorskip("shapely")
    from implicit_geometry_kernel.blade import BladeField

    zs = [2.0, 2.5, 3.0]
    middles = [2.25, 2.75]
    geo = _blade("2D-F-LC-0R", "medial")
    mesh = layered_solid_mesh(geo, column_shell_mesh(geo, h=H, zs=zs), h=H, order=2)
    assert len(mesh.stations) == len(zs) and mesh.station_node.shape == (len(zs), mesh.section.n_nodes)
    placed = mesh.node_positions(BladeField(geo, zs=sorted([0.0, 6.0, *zs, *middles])))
    on_station = mesh.node_station >= 0
    assert np.array_equal(placed[on_station], mesh.nodes[on_station])
    assert np.array_equal(placed[:, 2], mesh.nodes[:, 2])
    names = mesh.section.node_ident
    for k, zm in enumerate(middles):
        outline = shapely.unary_union([shapely.Polygon(np.asarray(r.polygon.exterior.coords))
                                       for r in solid_regions(geo.section_at(zm))], grid_size=1e-12).exterior  # regions meet to round-off
        outer = [i for i in np.flatnonzero(~on_station & (mesh.nodes[:, 2] == zm))
                 if names[mesh.node_section[i]] is not None and names[mesh.node_section[i]][0] == "loop"
                 and names[mesh.node_section[i]][1][0] == "col" and names[mesh.node_section[i]][2] == 0]
        assert len(outer) > 20
        on_field = np.mean([outline.distance(shapely.Point(*placed[i, :2])) for i in outer])
        on_chord = np.mean([outline.distance(shapely.Point(*mesh.nodes[i, :2])) for i in outer])
        assert on_field < 0.25 * on_chord, (k, on_field, on_chord)
        assert on_field < 1e-5


def test_span_rates_carry_the_nodes_from_station_to_station(built):
    """Simpson's rule on ``dX/dz`` along a node line gives the step between its two stations."""
    from implicit_geometry_kernel.blade import BladeField

    geo, _, mesh, order = built
    first, second = mesh.span_rates(BladeField(geo, zs=[0.0, *ZS, 6.0]))
    assert first.shape == second.shape == mesh.nodes.shape
    assert np.all(np.isfinite(first)) and np.all(np.isfinite(second))
    assert np.all(first[:, 2] == 1.0) and np.all(second[:, 2] == 0.0)
    if order != 2:
        return
    where = {(float(z), int(i)): n for n, (z, i) in enumerate(zip(mesh.nodes[:, 2], mesh.node_section))}
    for k in range(len(ZS) - 1):
        z0, z1 = ZS[k], ZS[k + 1]
        lines = [(where[z0, i], where[0.5 * (z0 + z1), i], where[z1, i]) for i in range(mesh.section.n_nodes)
                 if (z0, i) in where and (0.5 * (z0 + z1), i) in where and (z1, i) in where]
        a, m, b = (np.array(x) for x in zip(*lines))
        step = mesh.nodes[b] - mesh.nodes[a]
        simpson = (z1 - z0) / 6.0 * (first[a] + 4.0 * first[m] + first[b])
        miss = np.linalg.norm(simpson - step, axis=1)
        # a node whose run parameter moves between the two stations is not at one record
        assert np.median(miss) < 1e-4 * (z1 - z0)


def test_node_velocities_are_the_rebuilt_meshes_differences():
    """Decision 0050 rule 10: design velocities at fixed records match the mesh rebuilt either side."""
    from implicit_geometry_kernel.blade import BladeField
    from implicit_geometry_kernel.blade.parameters import parameter_value, with_parameter

    zs = [2.0, 2.5]
    geo = _blade("2D-F-LC-0R", "pinch")
    shell = column_shell_mesh(geo, h=0.1, zs=zs)
    mesh = layered_solid_mesh(geo, shell, h=0.1, order=1)
    velocity = mesh.node_velocities(BladeField(geo, zs=[0.0, *zs, 6.0]).derivative("chord[1]"))
    assert velocity.shape == mesh.nodes.shape and np.all(np.isfinite(velocity))
    assert np.all(velocity[:, 2] == 0.0)
    p0, h = parameter_value(geo, "chord[1]"), 1e-5
    side = []
    for p in (p0 + h, p0 - h):
        g = with_parameter(geo, "chord[1]", p)
        side.append(layered_solid_mesh(g, column_shell_mesh(g, h=0.1, zs=zs), h=0.1, order=1))
    assert side[0].n_nodes == side[1].n_nodes == mesh.n_nodes
    moved = (side[0].nodes - side[1].nodes) / (2.0 * h)
    # a rebuilt mesh's columns slide along the wall with its own shell's spacing, so the
    # two are compared across the wall, along each wall node's frame normal
    normal = np.full((mesh.n_nodes, 3), np.nan)
    for el, e3 in zip(mesh.elements, mesh.e3):
        if np.all(np.isfinite(e3)):
            fresh = el[np.isnan(normal[el, 0])]
            normal[fresh] = e3
    wall = np.isfinite(normal[:, 0])
    assert wall.sum() > 0.9 * mesh.n_nodes
    miss = np.abs(np.einsum("ij,ij->i", (velocity - moved)[wall], normal[wall]))
    assert np.percentile(miss, 90) < 2e-3 * np.abs(moved).max()  # R13.6: rates by difference
    assert miss.max() < 1e-2 * np.abs(moved).max()  # R13.6: rates by difference


def test_the_solid_meshes_write_to_vtu_with_their_regions_and_provenance(built, tmp_path):
    from implicit_geometry_kernel.mesh import read_vtu_arrays, write_solid_vtu

    _, _, mesh, _ = built
    names = write_solid_vtu(mesh, tmp_path / "solid.vtu", cell_data={"volume": mesh.volumes()})
    back = read_vtu_arrays(tmp_path / "solid.vtu")
    assert names == tuple(dict.fromkeys(mesh.region)) and back["_meta"]["region"] == list(names)
    assert back["_meta"]["provenance"]["inputs_digest"] == mesh.provenance()["inputs_digest"]
    assert np.array_equal(back["Points"], mesh.nodes)
    assert np.array_equal(back["connectivity"], np.concatenate(mesh.elements))
    assert set(back["types"].tolist()) <= {12, 13, 25, 26}
    assert [names[i] for i in back["region"]] == list(mesh.region)
    assert [back["_meta"]["layer"][i] for i in back["layer"]] == list(mesh.layer)
    assert np.array_equal(back["bay"], mesh.bay) and np.array_equal(back["shell_node"], mesh.node_shell)
    assert np.array_equal(back["station"], mesh.node_station)
    assert np.array_equal(back["e1"], mesh.e1, equal_nan=True) and np.allclose(back["volume"], mesh.volumes(), rtol=0, atol=0)
    with pytest.raises(ValueError, match="reserved"):
        write_solid_vtu(mesh, tmp_path / "bad.vtu", cell_data={"region": mesh.volumes()})
    section = mesh.stations[0]
    write_solid_vtu(section, tmp_path / "section.vtu")
    back = read_vtu_arrays(tmp_path / "section.vtu")
    assert np.array_equal(back["Points"][:, :2], section.nodes) and np.all(back["Points"][:, 2] == section.z)
    assert set(back["types"].tolist()) <= {5, 9, 22, 23} and back["_meta"]["plane"] == "z"
    assert np.array_equal(back["a"], section.node_a, equal_nan=True)


def test_vtk_reads_the_layered_solid_the_right_way_round(built, tmp_path):
    """An independent reader: VTK finds no cell inside out, and a linear mesh's volume is the mesh's.

    VTK 9.7 changed its wedge to the usual finite element winding (the normal of nodes
    0, 1, 2 points to nodes 3, 4, 5), which is the mesh's; VTK 9.6 and older read the
    same wedges as inside out, with the volume's sign changed.
    """
    vtk = pytest.importorskip("vtk")
    from implicit_geometry_kernel.mesh import write_solid_vtu

    _, _, mesh, order = built
    write_solid_vtu(mesh, tmp_path / "solid.vtu")
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(tmp_path / "solid.vtu"))
    reader.Update()
    grid = reader.GetOutput()
    assert grid.GetNumberOfPoints() == mesh.n_nodes and grid.GetNumberOfCells() == mesh.n_elements
    version = vtk.vtkVersion()
    new_wedge = (version.GetVTKMajorVersion(), version.GetVTKMinorVersion()) >= (9, 7)
    wedge = np.array([kind.startswith("Wedge") for kind in mesh.kinds])
    check = vtk.vtkCellValidator()
    check.SetInputData(grid)
    check.Update()
    state = check.GetOutput().GetCellData().GetArray("ValidityState")
    wrong_count, inside_out = 1, 32
    flagged = np.array([bool(int(state.GetTuple1(i)) & (wrong_count | inside_out)) for i in range(mesh.n_elements)])
    assert not flagged[~wedge].any()
    if new_wedge:
        assert not flagged[wedge].any()
    elif order == 1:
        assert flagged[wedge].all()
    if order == 1:
        size = vtk.vtkCellSizeFilter()
        size.SetInputData(grid)
        size.Update()
        volume = size.GetOutput().GetCellData().GetArray("Volume")
        read = np.array([volume.GetTuple1(i) for i in range(mesh.n_elements)])
        sign = np.where(wedge & (not new_wedge), -1.0, 1.0)
        assert float((sign * read).sum()) == pytest.approx(float(mesh.volumes().sum()), rel=1e-12)


def test_columns_merged_at_any_station_are_one_column_at_every_station():
    """The merge plan is the classes of "within the merge distance at some station", over all stations."""
    from implicit_geometry_kernel.mesh.solid.layered import _merge_plan

    one = ([(0.10, "a"), (0.10005, "b"), (0.30, "c"), (0.50, "d")], 1.0, 1e-4, 0.05, 0.0)
    two = ([(0.10, "a"), (0.1004, "b"), (0.30, "c"), (0.30002, "d")], 1.0, 1e-4, 0.05, 1.0)
    assert _merge_plan([one]) == [("a", "b")]
    with pytest.raises(TopologyChangeError, match=r"z = 0 does not have the topology of the other stations"):
        _merge_plan([one, two])  # c and d are one column at z = 1 and 0.2 m apart at z = 0
    near = ([(0.10, "a"), (0.1004, "b"), (0.30, "c"), (0.3004, "d")], 1.0, 1e-4, 0.05, 0.0)
    third = ([(0.10, "a"), (0.10005, "b"), (0.30, "c"), (0.3003, "d")], 1.0, 1e-4, 0.05, 2.0)
    assert sorted(_merge_plan([near, two, third])) == [("a", "b"), ("c", "d")]
    # across the loop's seam, and through a chain
    seam = ([(0.00002, "a"), (0.99996, "b"), (0.9999, "c")], 1.0, 1e-4, 0.05, 0.0)
    assert [sorted(g) for g in _merge_plan([seam])] == [["a", "b", "c"]]


@pytest.mark.parametrize("layout, zs", [("1B-F-LC-0R", [0.5, 1.5]), ("3B-F-LC-0R", [0.5, 5.5]),
                                        ("4C-CN-LC-0R", [0.5, 4.5])])
def test_a_tapered_blade_keeps_one_topology_where_columns_come_near(layout, zs):
    """Layouts that were refused as a topology change with no event between the stations.

    A cap's end face within the merge distance of a shell column at one station only
    (1B-F), a web against a cap edge whose face line meets the run end at one station
    only (3B-F), and a web through the caps whose two cap corners are at one fraction of
    the web at one station only (4C-CN).
    """
    af = Airfoil.naca4("2418")
    stations = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.6, af, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, layout, 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="pinch")
    mesh = layered_solid_mesh(geo, column_shell_mesh(geo, h=0.1, zs=zs), h=0.1, order=1)
    assert np.all(mesh.min_jacobian() > 0.0)
    assert set(_faces(mesh).values()) <= {1, 2}
    assert float(mesh.volumes().sum()) == pytest.approx(_region_volume(geo, *zs), rel=5e-3)  # R7.4


def _tapered_box():
    af = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, af, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, af, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                         pitch_axis=0.3, trailing_edge="pinch")


def test_a_shell_that_changes_its_counts_in_three_to_one_bays_is_refused_by_name():
    """The all-quad pattern ends two columns on nodes inside a bay. Followed through the wall they
    leave wedges at every count change, which disturb the stress there, so the solid asks for
    the five-node elements or a shell of one count."""
    geo = _tapered_box()
    shell = shell_mesh(geo, h=0.025, zs=[0.5, 2.0, 3.5])
    assert "transition" in set(shell.node_origin)
    with pytest.raises(TopologyChangeError, match="pentagon"):
        layered_solid_mesh(geo, shell, order=1)


def test_a_shell_of_one_count_gives_the_mesh_it_gave():
    """Where no count changes the shell with counts that follow the width is the shell of one
    count, and the solid on either is the same mesh."""
    geo = _blade("2D-F-LC-0R", "pinch")
    zs = [3.0, 5.0]
    shell = shell_mesh(geo, h=0.06, zs=zs)
    assert "transition" not in set(shell.node_origin)
    one = layered_solid_mesh(geo, column_shell_mesh(geo, h=0.06, zs=zs), order=1)
    two = layered_solid_mesh(geo, shell, order=1)
    assert one.n_elements == two.n_elements
    assert all(np.array_equal(a, b) for a, b in zip(one.elements, two.elements))
    assert np.allclose(one.nodes, two.nodes, rtol=0.0, atol=1e-12)


@pytest.fixture(scope="module")
def pentagons():
    """The tapered box spar on the shell whose counts change by one, in five-node elements."""
    geo = _tapered_box()
    zs = [0.5, 2.0, 3.5]
    return geo, zs, shell_mesh(geo, h=0.025, zs=zs, transitions="pentagon")


def test_the_wall_under_a_five_node_shell_element_is_prisms(pentagons):
    """Under each five-node element of the shell the wall holds one ten-node prism a row (R15.4):
    no wedge stands at a count change, so the wall is hexahedra and prisms but for the
    trailing edge's own wedges. The mesh is valid and conforming and holds its sections' volumes."""
    geo, zs, shell = pentagons
    five = [i for i, el in enumerate(shell.elements) if len(el) == 5]
    assert five and "transition" not in set(shell.node_origin)
    mesh = layered_solid_mesh(geo, shell, order=1)
    kinds = np.asarray(mesh.kinds)
    wall = np.array([k != "core" for k in mesh.region_kind])
    assert set(kinds) == {"Hex8", "Wedge6", "Penta10"}
    assert int(np.sum(kinds == "Penta10")) >= len(five)          # a row each, through the wall's layers
    one_count = layered_solid_mesh(geo, column_shell_mesh(geo, h=0.025, zs=zs), order=1)
    wedges_before = int(np.sum((np.asarray(one_count.kinds) == "Wedge6")
                               & np.array([k != "core" for k in one_count.region_kind])))
    assert int(np.sum((kinds == "Wedge6") & wall)) == wedges_before    # the trailing edge's, no more
    assert np.all(mesh.min_jacobian() > 0.0) and np.all(mesh.volumes() > 0.0)
    assert set(_faces(mesh).values()) <= {1, 2}
    assert len(np.unique(np.round(mesh.nodes, 9), axis=0)) == mesh.n_nodes
    for kind in ("cap", "web"):
        sel = np.array([k == kind for k in mesh.region_kind])
        areas = [sum(r.polygon.area for r in solid_regions(geo.section_at(z)) if r.kind == kind) for z in zs]
        for bay in (0, 1):
            want = 0.5 * (areas[bay] + areas[bay + 1]) * (zs[bay + 1] - zs[bay])
            assert float(mesh.volumes()[sel & (mesh.bay == bay)].sum()) == pytest.approx(want, rel=2e-3)  # R14.6: straight edges on a taper
    # the narrow bay has fewer columns, and the cores beside a column that ends have shut edges
    assert int(np.sum(mesh.collapsed)) > 0
    # the shell's nodes: every node of the loop has a column, on it to round-off but for the
    # trailing edge's own node at each station (the wedge's first column, R14 section 3.3)
    closure = mesh.shell_closure(shell)
    on_loop = np.flatnonzero(np.asarray(shell.node_host) == "loop")
    assert np.all(np.isfinite(closure[on_loop]))
    assert int(np.sum(closure[on_loop] > 1e-6)) == len(zs)
    # every prism is the shell's element through a row: three of its face's nodes on one station
    for el in np.flatnonzero(kinds == "Penta10"):
        z = np.round(mesh.nodes[np.asarray(mesh.elements[el])][:, 2], 9)
        assert z[0] == z[1] == z[2] and z[3] == z[4] != z[0] and np.array_equal(z[:5], z[5:])


def test_a_prism_is_written_as_vtks_pentagonal_prism(pentagons, tmp_path):
    from implicit_geometry_kernel.mesh import read_vtu_arrays, write_solid_vtu

    geo, zs, shell = pentagons
    mesh = layered_solid_mesh(geo, shell, order=1)
    write_solid_vtu(mesh, tmp_path / "prisms.vtu")
    arrays = read_vtu_arrays(tmp_path / "prisms.vtu")
    types = np.asarray(arrays["types"])
    assert int(np.sum(types == 15)) == int(np.sum(np.asarray(mesh.kinds) == "Penta10")) > 0


def test_the_quadratic_wall_under_a_five_node_shell_element_is_quadratic_prisms(pentagons):
    """The same prisms with mid-side nodes (R15.6): one where the linear mesh has one, on the
    linear prism's ten corners, each edge carrying the mid-side node its neighbours have on it."""
    geo, zs, shell = pentagons
    linear = layered_solid_mesh(geo, shell, order=1)
    mesh = layered_solid_mesh(geo, shell, order=2)
    kinds = np.asarray(mesh.kinds)
    assert set(kinds) == {"Hex20", "Wedge15", "Penta25"}
    assert int(np.sum(kinds == "Penta25")) == int(np.sum(np.asarray(linear.kinds) == "Penta10"))
    wall = np.array([k != "core" for k in mesh.region_kind])
    assert int(np.sum((kinds == "Wedge15") & wall)) == int(np.sum((np.asarray(linear.kinds) == "Wedge6")
                                                                 & np.array([k != "core" for k in linear.region_kind])))
    assert np.all(mesh.min_jacobian() > 0.0) and np.all(mesh.volumes() > 0.0)
    used = np.zeros(mesh.n_nodes, bool)
    for el in mesh.elements:
        used[np.asarray(el)] = True
    assert used.all()                                    # the node inside each prism's face is gone
    edges: Counter = Counter()
    for el, kind in zip(mesh.elements, mesh.kinds):
        if kind == "Penta25":
            el = [int(x) for x in el]
            z = np.round(mesh.nodes[el][:, 2], 9)
            assert z[0] == z[1] == z[2] == z[10] == z[11] and z[3] == z[4] == z[13] != z[0]
            for f in (0, 5):
                for q in range(5):
                    a, b = el[f + q], el[f + (q + 1) % 5]
                    edges[min(a, b), max(a, b), el[10 + f + q]] += 1
            for q in range(5):
                edges[min(el[q], el[5 + q]), max(el[q], el[5 + q]), el[20 + q]] += 1
    theirs: dict[tuple[int, int], set[int]] = {}
    hex_edges = [(0, 1, 8), (1, 2, 9), (2, 3, 10), (3, 0, 11), (4, 5, 12), (5, 6, 13), (6, 7, 14), (7, 4, 15),
                 (0, 4, 16), (1, 5, 17), (2, 6, 18), (3, 7, 19)]
    for el, kind in zip(mesh.elements, mesh.kinds):
        if kind == "Hex20":
            for a, b, m in hex_edges:
                theirs.setdefault((min(int(el[a]), int(el[b])), max(int(el[a]), int(el[b]))), set()).add(int(el[m]))
    shared = [(a, b, m) for a, b, m in edges if (a, b) in theirs]
    assert len(shared) > len(edges) // 2 and all(theirs[a, b] == {m} for a, b, m in shared)
    for kind in ("cap", "web"):
        sel = np.array([k == kind for k in mesh.region_kind])
        lin = np.array([k == kind for k in linear.region_kind])
        assert float(mesh.volumes()[sel].sum()) == pytest.approx(float(linear.volumes()[lin].sum()), rel=2e-3)  # R14.6: straight edges on a taper


def test_a_quadratic_prism_is_written_by_its_ten_corners(pentagons, tmp_path):
    from implicit_geometry_kernel.mesh import read_vtu_arrays, write_solid_vtu
    geo, zs, shell = pentagons
    mesh = layered_solid_mesh(geo, shell, order=2)
    write_solid_vtu(mesh, tmp_path / "prisms2.vtu")
    arrays = read_vtu_arrays(tmp_path / "prisms2.vtu")
    types = np.asarray(arrays["types"])
    assert int(np.sum(types == 15)) == int(np.sum(np.asarray(mesh.kinds) == "Penta25")) > 0


def test_a_cap_thicker_than_the_element_size_is_joined_to_its_web_bg155():
    """Free faces between two stations are on the outer mould line only: none between a cap's end and a web."""
    af = Airfoil.naca4("2418")
    ends = [Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, af, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(ends, "2D-F-LC-0R", 0.003, 0.020, 0.002, pitch_axis=0.3, trailing_edge="medial")
    h, zs = 0.012, [2.0, 2.012]
    mesh = layered_solid_mesh(geo, column_shell_mesh(geo, h=h, zs=zs), h=h, order=1)
    sides = {"Hex8": [(0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)],
             "Wedge6": [(0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)]}
    use = Counter(frozenset(int(e[i]) for i in side) for e, kind in zip(mesh.elements, mesh.kinds) for side in sides[kind])
    free = {int(mesh.node_section[n]) for face, count in use.items() if count == 1 for n in face}
    assert free
    host, offset = mesh.section.node_host, mesh.section.node_n
    assert all(host[n] == "loop" and offset[n] > 0.0 for n in free)
    assert min(offset[n] for n in free) == pytest.approx(0.0015, rel=1e-6)
