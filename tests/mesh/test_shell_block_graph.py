"""The block graph: the shell mesh's topology, built and checked before any node (plan row SS4b)."""
from __future__ import annotations

from dataclasses import replace

import pytest

from implicit_geometry_kernel.archive import load, save
from implicit_geometry_kernel.blade import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell import BLOCK_KINDS, BlockGraph, BlockGraphError, BlockMember, PartitionMeshError

END = (("end", 0), ("junction", "web", 0), ("end", 1))


def _ring(counts, position=None, closure=None) -> BlockMember:
    n = len(counts)
    return BlockMember("loop", tuple(range(n)), END,
                       tuple(position or [(0.0, 0.4, 1.0)] * n), ((False,) * 3,) * n,
                       tuple(closure or [(False, False)] * n), tuple(counts))


def _graph(counts, transitions="quad", **kw) -> BlockGraph:
    return BlockGraph((0.0, 1.0, 2.0)[:len(counts)], (_ring(counts, **kw),), transitions)


def test_a_sound_graph_passes_and_names_what_fills_each_block():
    graph = _graph([(4, 6), (2, 6), (2, 6)])
    graph.check()
    blocks = list(graph.blocks())
    assert [b.kind for b in blocks] == ["transition", "strip", "strip", "strip"]
    assert all(b.kind in BLOCK_KINDS for b in blocks)
    assert blocks[0].lines == (("end", 0), ("junction", "web", 0)) and blocks[0].counts == (4, 2)
    assert [b.bay for b in graph.blocks(bay=1)] == [1, 1]
    assert graph.member("loop").lines == END
    with pytest.raises(KeyError):
        graph.member("no such web")


def test_a_count_change_the_pattern_cannot_take_is_refused_by_block_and_bay():
    with pytest.raises(BlockGraphError, match=r"block 'loop' segment 0 .*bay 0.*counts 5 and 2"):
        _graph([(5, 6), (2, 6)]).check()  # an odd change has no all-quad pattern
    with pytest.raises(BlockGraphError, match="bay 0"):
        _graph([(8, 6), (2, 6)]).check()  # more than three wide edges per narrow edge
    _graph([(3, 6), (2, 6)], "pentagon").check()
    with pytest.raises(BlockGraphError, match="pentagon"):
        _graph([(5, 6), (2, 6)], "pentagon").check()  # more than two wide edges per narrow edge
    assert issubclass(BlockGraphError, PartitionMeshError)


def test_lines_out_of_order_and_columns_on_no_width_are_refused_by_row():
    with pytest.raises(BlockGraphError, match=r"row 1 \(z = 1\).*out of order"):
        _graph([(2, 6), (2, 6)], position=[(0.0, 0.4, 1.0), (0.0, 1.2, 1.0)]).check()
    with pytest.raises(BlockGraphError, match=r"row 0 .*segment 0 .*2 columns and no width"):
        _graph([(2, 6), (2, 6)], position=[(0.0, 0.0, 1.0), (0.0, 0.4, 1.0)]).check()
    with pytest.raises(BlockGraphError, match="fewer than three edges"):
        _graph([(1, 1), (1, 1)]).check()


def test_the_closure_and_a_segment_shut_at_one_row_are_zipped_not_patterned():
    shut = _graph([(0, 6), (3, 6)], position=[(0.0, 0.0, 1.0), (0.0, 0.4, 1.0)])
    shut.check()
    assert next(shut.blocks()).kind == "zip"
    closure = _graph([(5, 6), (2, 6)], closure=[(True, False), (False, False)])
    closure.check()  # triangles take any change of count
    assert next(closure.blocks()).kind == "zip"
    assert next(replace(closure, follow=False, zipped=(0,)).blocks()).kind == "zip"


def test_a_member_must_be_at_one_run_of_rows():
    ring = _ring([(4, 6), (4, 6), (4, 6)])
    web = BlockMember("web", (0, 2), (("end", 0), ("end", 1)), ((0.0, 1.0),) * 2, ((False, False),) * 2,
                      ((False,),) * 2, ((2,), (2,)))
    with pytest.raises(BlockGraphError, match="member 'web'.*not one run"):
        BlockGraph((0.0, 1.0, 2.0), (ring, web)).check()
    with pytest.raises(BlockGraphError, match="first member"):
        BlockGraph((0.0, 1.0, 2.0), (web,)).check()


@pytest.fixture(scope="module")
def tapered():
    foil = Airfoil.naca4("2421")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(6.0, 0.35, foil, twist=0.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=0.3)
    return shell_mesh(geo, h=0.1)


def test_a_mesh_carries_the_graph_it_was_built_on(tapered):
    mesh = tapered
    graph = mesh.blocks
    graph.check()
    assert graph.stations == mesh.stations and graph.transitions == "quad"
    assert [m.name for m in graph.members][0] == "loop"
    kinds = {b.kind for b in graph.blocks()}
    assert "transition" in kinds and kinds <= set(BLOCK_KINDS)
    # Its lines are the skeleton's: a block's corners are its lines' nodes at its rows.
    keys = {line.key for line in mesh.skeleton}
    ring = graph.member("loop")
    assert {k for k in ring.lines if k[0] != "end"} <= keys
    # The ring's counts are its rows: as many skin nodes at a station as columns round it.
    skin = {i for e, s in zip(mesh.elements, mesh.surface) if s == "skin" for i in e}
    for j, z in enumerate(mesh.stations):
        on_row = [i for i in skin if mesh.node_origin[i] == "station" and abs(mesh.nodes[i, 2] - z) < 1e-9]
        assert len(on_row) == sum(ring.counts[j])
    # A web's blocks are its quads: a row per plain block, three more per three-to-one pattern.
    assert len(graph.members) > 1
    for web in graph.members[1:]:
        assert all(min(c) >= 1 for c in web.counts)
        for j in web.stations[:-1]:
            n = sum(1 for nm, bay in zip(mesh.name, mesh.bay) if nm == web.name and bay == j)
            assert n == sum(min(b.counts) + 3 * abs(b.counts[1] - b.counts[0]) // 2
                            for b in graph.blocks(member=web.name, bay=j))


def test_the_graph_is_saved_and_loaded_with_the_mesh(tapered, tmp_path):
    save(tmp_path / "mesh.igk", mesh=tapered)
    back = load(tmp_path / "mesh.igk").mesh
    assert back.blocks == tapered.blocks
    assert list(back.blocks.blocks()) == list(tapered.blocks.blocks())
