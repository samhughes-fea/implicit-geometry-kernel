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
from implicit_geometry_kernel.mesh import LayeredSolidMesh, TopologyChangeError, layered_solid_mesh, shell_mesh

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


def _faces(mesh: LayeredSolidMesh) -> Counter:
    count: Counter = Counter()
    for el, kind in zip(mesh.elements, mesh.kinds):
        for f in (_HEX_FACES if kind.startswith("Hex") else _WEDGE_FACES):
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
    mesh = layered_solid_mesh(geo, shell_mesh(geo, h=H, zs=zs), h=H, order=1)
    assert np.all(mesh.volumes() > 0.0)


@pytest.fixture(scope="module", params=CASES, ids=["-".join(map(str, c)) for c in CASES])
def built(request):
    layout, te, order = request.param
    geo = _blade(layout, te)
    shell = shell_mesh(geo, h=H, zs=ZS)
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
    shell = shell_mesh(geo, h=0.1, zs=zs)
    mesh = layered_solid_mesh(geo, shell, h=0.1, order=2)
    assert np.all(mesh.min_jacobian() > 0.0)
    regions = [{r for r, b in zip(mesh.region, mesh.bay) if b == k} for k in (0, 1)]
    assert "shear_web_2" in regions[0] and "shear_web_2" not in regions[1]
    vol = mesh.volumes()
    for k in (0, 1):
        assert float(vol[mesh.bay == k].sum()) == pytest.approx(_region_volume(geo, zs[k], zs[k + 1]), rel=2e-4)  # R7.4
    assert set(_faces(mesh).values()) <= {1, 2}


def test_a_cap_that_changes_along_the_span_is_refused_with_its_stations():
    """A topology event that is not a web's start or end is not joined yet: refused, never patched over."""
    af = Airfoil.naca4("0018")
    stations = [Station(0.0, 1.0, af, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, af, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "5D-F-LE-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.3, trailing_edge="pinch")
    shell = shell_mesh(geo, h=0.1, zs=[1.85, 2.05])
    with pytest.raises(TopologyChangeError, match=r"z = 2\.05 does not have the topology of z = 1\.85"):
        layered_solid_mesh(geo, shell, h=0.1, order=1)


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
