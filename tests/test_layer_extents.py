"""Layer extents (decision 0028): named layers that stack on bands, with mesh lines at their edges."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import apply_layer_extents, assign_layer_extents, shell_mesh
from implicit_geometry_kernel.structure import LayerExtent, check_layer_extents, drop_stations
from implicit_geometry_kernel.structure.laws import TableLaw

HOST = "spar_cap_suction_surface"


@pytest.fixture(scope="module")
def geo():
    stations = [
        Station(0.0, 1.0, Airfoil.naca4("2424"), twist=0.0, pitch_axis=0.3),
        Station(5.0, 0.6, Airfoil.naca4("2418"), twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02,
                         shear_web_thickness=0.004, pitch_axis=0.3)


def _staggered(n=4):
    # Plies laid outermost-longest, each dropped 0.7 m before the one outside it.
    return [LayerExtent(f"uc{k}", HOST, (0.05 * k, 1.0 - 0.05 * k), 0.002, (0.0, 4.0 - 0.7 * k),
                        position=k) for k in range(n)]


def test_extents_may_overlap_but_a_key_may_not_overlap_itself():
    ex = _staggered()
    assert check_layer_extents(ex) == []
    twin = LayerExtent("uc0_again", HOST, (0.5, 0.9), 0.002, (1.0, 2.0), layer="uc0")
    assert [m for m in check_layer_extents([*ex, twin]) if "overlaps itself" in m]
    assert [m for m in check_layer_extents([ex[0], ex[0]]) if "duplicate" in m]


def test_drop_stations_are_the_interior_span_ends():
    assert drop_stations(_staggered(), 0.0, 5.0) == pytest.approx((1.9, 2.6, 3.3, 4.0))


def test_the_mesher_puts_a_station_at_every_drop_and_no_element_straddles(geo):
    ex = _staggered()
    mesh = shell_mesh(geo, h=0.3, method="partition", sub_partitions=ex)
    for z in drop_stations(ex, 0.0, 5.0):
        assert min(abs(np.asarray(mesh.stations) - z)) < 1e-9
    a = assign_layer_extents(mesh, geo, ex)
    assert a.covered.any()
    assert not a.straddles.any()
    # Without the lines, some elements straddle an edge.
    plain = shell_mesh(geo, h=0.3, method="partition")
    assert assign_layer_extents(plain, geo, ex).straddles.any()


def test_layers_stack_innermost_first_and_drop_in_order(geo):
    ex = _staggered()
    mesh = shell_mesh(geo, h=0.3, method="partition", sub_partitions=ex)
    a = assign_layer_extents(mesh, geo, ex)
    nodes = np.asarray(mesh.nodes)
    for i in np.flatnonzero(a.covered):
        assert mesh.partition[i] == HOST
        keys = a.layers[i]
        assert keys == tuple(f"uc{k}" for k in range(len(keys)))  # a prefix: inner plies stop first
        zc = nodes[list(mesh.elements[i]), 2].mean()
        assert len(keys) <= sum(zc < 4.0 - 0.7 * k for k in range(4))  # inner plies are also narrower
    assert {len(a.layers[i]) for i in np.flatnonzero(a.covered)} == {1, 2, 3, 4}


def test_apply_sets_layers_thicknesses_and_thickness_only_where_covered(geo):
    ex = _staggered()
    mesh = shell_mesh(geo, h=0.3, method="partition", sub_partitions=ex)
    out = apply_layer_extents(mesh, geo, ex)
    a = assign_layer_extents(mesh, geo, ex)
    for i in range(len(mesh.elements)):
        if a.covered[i]:
            assert out.layers[i] == a.layers[i]
            assert sum(out.layer_thicknesses[i]) == pytest.approx(sum(a.layer_thicknesses[i]))
            if mesh.surface[i] == "skin":
                assert out.thickness[i] == mesh.thickness[i]  # the node gauge stays
            else:
                assert out.thickness[i] == pytest.approx(sum(a.layer_thicknesses[i]))
        else:
            assert out.layers[i] == mesh.layers[i]
            assert out.thickness[i] == mesh.thickness[i]
    assert np.array_equal(out.nodes, mesh.nodes)


def test_apply_keeps_each_covered_skin_elements_outer_face_and_webs_centred(geo):
    ex = _staggered()
    mesh = shell_mesh(geo, h=0.3, method="partition", sub_partitions=ex)
    out = apply_layer_extents(mesh, geo, ex)
    a = assign_layer_extents(mesh, geo, ex)
    capped = 0
    for i in range(len(mesh.elements)):
        if a.covered[i] and mesh.surface[i] == "skin":
            # nodes on the skin mid-surface, half the skin gauge inside the mould line:
            # the stack's outer face is there, so its mid-plane is (t - gauge)/2 inside
            total = sum(out.layer_thicknesses[i])
            assert out.eccentricity[i] == pytest.approx(0.5 * (total - mesh.thickness[i]), abs=1e-15)
            assert 0.5 * total - out.eccentricity[i] == pytest.approx(0.5 * mesh.thickness[i], abs=1e-15)
            capped += mesh.eccentricity[i] > 0.0
        else:
            assert out.eccentricity[i] == mesh.eccentricity[i]
    assert capped  # the host is a cap: the mesh's own cap offset is replaced, not added to
    again = apply_layer_extents(out, geo, ex)
    assert np.array_equal(again.eccentricity, out.eccentricity)
    assert np.array_equal(again.thickness, out.thickness)


def test_a_staggered_edge_follows_its_span_law(geo):
    edge = TableLaw([0.0, 5.0], [0.1, 0.3])
    ex = [LayerExtent("taper", HOST, (edge, 0.9), 0.003, position=0)]
    mesh = shell_mesh(geo, h=0.3, method="partition", sub_partitions=ex)
    a = assign_layer_extents(mesh, geo, ex)
    assert a.covered.any() and not a.straddles.any()
