"""Mesh lines keep one order round the ring where a cap edge reaches or leaves a web foot (BG-191, BG-192)."""

import os
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import apply_layer_extents, shell_mesh
from implicit_geometry_kernel.mesh.shell.fields import element_tz
from implicit_geometry_kernel.mesh.shell.partition_mesh import shell_graph_at
from implicit_geometry_kernel.structure import LayerExtent

ROOT = Path(__file__).resolve().parents[2]
mesher = import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")
FORE, AFT = ("skin", "cap"), ("cap", "skin")
WEBS = (0.35, 0.60)


def _along(*places):
    z, at = zip(*places)
    return lambda s: float(np.interp(s, z, at))


def _blade(fore, aft):
    """An elliptic blade of constant chord with two webs, the cap's edges at ``fore(z)`` and ``aft(z)`` of the chord."""
    foil = Airfoil.ellipse(0.4)
    return BladeGeometry(
        [Station(z, 2.0, foil, pitch_axis=0.5) for z in (0.0, 4.0)], "2D-F-LC-0R", 0.01,
        spar_cap_thickness=0.02, shear_web_thickness=0.01, web_positions=WEBS, pitch_axis=0.5,
        cap_windows=lambda z: [(fore(z), aft(z))] * 2,
    )


def _worst_quad(mesh):
    quads = [len(e) == 4 for e in mesh.elements]
    return float(np.asarray(mesh.element_quality["scaled_jacobian"], float)[quads].min())


PATHS = pytest.mark.parametrize("fore, aft, zs", [
    # onto the aft web's foot from behind it, and off again on the same side
    (_along((0, 0.45)), _along((0, 0.75), (1, 0.60), (1.05, 0.69)), [0.0, 1.0, 1.05]),
    # the fore edge onto the fore web's foot and off, forward of it
    (_along((0, 0.22), (1, 0.35), (1.05, 0.26)), _along((0, 0.50)), [0.0, 1.0, 1.05]),
    # onto the aft web's foot from between the webs, and off again
    (_along((0, 0.40)), _along((0, 0.48), (1, 0.60), (1.05, 0.51)), [0.0, 1.0, 1.05]),
    # onto the foot, over it, onto it and off on the first side
    (_along((0, 0.45)), _along((0, 0.75), (1, 0.60), (1.5, 0.55), (2, 0.60), (2.05, 0.69)), [0.0, 1.0, 1.5, 2.0, 2.05]),
], ids=["from-behind", "from-ahead", "from-inside", "over-and-back"])


def _check_layers(mesh, blade):
    """Every skin and web element has a place on its partition, and the layer that covers the partition.

    Each layer spans only the part of the span that has the partition, as the layers read from a windIO file do.
    """
    panels = [i for i, s in enumerate(mesh.surface) if s in ("skin", "web")]
    t, _z = element_tz(mesh, blade)
    assert np.isfinite(t[panels]).all()
    spans = {}
    for z in np.union1d(mesh.stations, np.linspace(mesh.stations[0], mesh.stations[-1], 41)):
        graph = shell_graph_at(blade, z)
        for run in graph.loop + graph.webs:
            spans.setdefault(run.name, []).append(float(z))
    hosts = sorted({mesh.partition[i] for i in panels})
    layered = apply_layer_extents(mesh, blade, [
        LayerExtent(f"ply@{h}", h, (0.0, 1.0), 0.001, layer="ply", z_range=(min(spans[h]), max(spans[h])))
        for h in hosts])
    assert all(layered.layers[i] == ("ply",) for i in panels)


@PATHS
def test_a_cap_edge_that_reaches_a_web_foot_part_way_along_the_span_is_meshed(fore, aft, zs):
    """BG-191: the edge that leaves the foot fast is a new line, and was put on the wrong side of the one held there."""
    blade = _blade(fore, aft)
    mesh = shell_mesh(blade, h=0.4, zs=zs)
    assert _worst_quad(mesh) > 0.3
    _check_layers(mesh, blade)


def test_an_element_past_the_end_of_its_partition_has_a_place_on_it():
    """BG-201: the triangle that closes a step between two rows' partitions lies in the plane of the row that has
    not got its partition, so neither its centroid nor its nodes gave it a ``t``, and it got no layer. Its place
    is on the row that has the partition, where the partition's layers end."""
    blade, part = _blade(_along((0, 0.45)), _along((0, 0.55), (1, 0.55), (1.2, 0.65))), "skin_pressure_surface:bay_2"
    runs = {z: {r.name: r.points for r in blade.section_at(z).shell_graph().loop} for z in (1.0, 1.2)}
    assert part in runs[1.0] and part not in runs[1.2]
    run = np.asarray(runs[1.0][part], float)[:, :2]
    mid = len(run) // 2
    along = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(run, axis=0), axis=1))])
    (x, y), d = run[mid], 0.003  # a triangle with its centroid over a point of the run
    step = SimpleNamespace(nodes=np.array([[x - d, y - d, 1.2], [x + 2 * d, y - d, 1.2], [x - d, y + 2 * d, 1.2]]),
                           elements=((0, 1, 2),), surface=("skin",), partition=(part,), stations=(0.0, 1.0, 1.2))
    (t,), (z,) = element_tz(step, blade)
    assert t == pytest.approx(along[mid] / along[-1], abs=1e-9) and z == 1.0
    assert LayerExtent("ply", part, (0.0, 1.0), 0.001, z_range=(0.0, 1.0)).contains(t, z)


def _rings(paths, z, webs=(0.2, 0.5), length=4.0, tol=0.01):
    """The lines round the ring per station, for one cap with edges ``paths[j] = (fore, aft)`` and two webs."""
    names = [("junction", f"web_{i}", 0) for i in range(len(webs))]
    foot_lines = [dict(zip(names, webs)) for _ in z]
    feet = {(j, name, end): u for j, at in enumerate(foot_lines) for (_, name, end), u in at.items()}
    loops = [SimpleNamespace(boundaries=[(FORE, a), (AFT, b)], length=length) for a, b in paths]
    bounds = mesher._track_boundaries(loops, feet, foot_lines, z)
    on_feet = mesher._ends_on_feet(loops, feet, foot_lines, bounds, z)
    real = mesher._snap_close_lines([{**f, **b} for f, b in zip(foot_lines, bounds)], [tol] * len(z),
                                    [length] * len(z), z, foot_lines)
    known = [{**f, **on, **at} for f, on, at in zip(foot_lines, on_feet, real)]
    lines = mesher._hold_among_feet(known, foot_lines)
    held = [frozenset(at) - frozenset(f) - frozenset(r) for at, f, r in zip(lines, foot_lines, real)]
    return [[key for key, _u in ring] for ring in mesher._stable_ring_breaks(lines, held, known)]


def test_the_lines_keep_one_order_for_any_path_of_the_cap_edges():
    """BG-191: 1,000 random paths over two feet, on them and beside them, in short and long bays."""
    rng = np.random.default_rng(191)
    steps = np.array([0.0] * 4 + [d * s for d in (0.004, 0.01, 0.03, 0.06, 0.1) for s in (-1.0, 1.0)])
    for _ in range(1000):
        n = int(rng.integers(3, 8))
        z = np.concatenate([[0.0], np.cumsum(rng.choice([0.05, 0.2, 0.5, 1.0], n - 1))])
        paths = np.round(np.column_stack([0.2 + rng.choice(steps, n), 0.5 + rng.choice(steps, n)]), 4)
        rings = _rings(paths, z)
        assert all(ring == rings[0] for ring in rings), (paths.tolist(), z.tolist())


def test_lines_on_one_foot_are_ordered_by_the_foot_they_follow():
    """BG-191: a line keyed before a foot and one keyed after it, both on it, part to their own sides."""
    foot, second = ("junction", "web_0", 0), ("junction", "web_1", 0)
    before, after = ("partition_boundary", (FORE, None), 0), ("partition_boundary", (FORE, foot), 0)
    known = [{foot: 0.2, second: 0.5, after: 0.3}, {foot: 0.2, second: 0.5, after: 0.2, before: 0.2},
             {foot: 0.2, second: 0.5, before: 0.1}]
    lines = mesher._hold_absent(known)
    rings = mesher._stable_ring_breaks(lines, [frozenset()] * 3, known)
    for ring in rings:
        assert [key for key, _u in ring[1:-1]] == [before, foot, after, second]


def test_a_line_held_on_its_upper_neighbour_is_there_exactly():
    """BG-191: ``lo + 1.0 * (hi - lo)`` misses ``hi`` by a rounding error, and the line was no longer on the foot."""
    lo, foot, line = ("junction", "a", 0), ("junction", "b", 0), ("partition_boundary", (AFT, ("junction", "a", 0)), 0)
    rank = {lo: 0, line: 1, foot: 2}
    for at_lo, at_foot in np.random.default_rng(3).uniform((0.0, 0.1), (0.1, 0.9), (200, 2)):
        assert mesher._held_u({lo: 0.05, foot: 0.3, line: 0.3}, {lo: at_lo, foot: at_foot}, line, rank) == at_foot


def test_close_lines_are_not_joined_over_a_web_foot():
    """BG-192: a cap narrower than ``e h`` with a web's foot between its edges was closed onto its far edge."""
    foot = ("junction", "web_0", 0)
    fore, aft = ("partition_boundary", (FORE, None), 0), ("partition_boundary", (AFT, foot), 0)
    real = [{fore: 0.196, aft: 0.204}, {fore: 0.195, aft: 0.205}]
    args = ([0.02] * 2, [2.0] * 2, [0.0, 1.0])
    assert mesher._snap_close_lines(real, *args, [{foot: 0.200}] * 2) is real  # the web has ended: its foot is held
    joined = mesher._snap_close_lines(real, *args, [{foot: 0.300}] * 2)
    assert all(at[fore] == at[aft] for at in joined)


def test_a_count_change_beside_a_narrow_row_keeps_its_corners():
    """BG-192: in a bay fifty times as long as the narrow row's edges the inside nodes stood too far from that row."""
    foil = Airfoil.naca4("0018")
    blade = BladeGeometry([Station(0.0, 1.0, foil, pitch_axis=0.5), Station(2.0, 0.04, foil, pitch_axis=0.5)],
                          "2D-F-LC-0R", 0.0002, spar_cap_thickness=0.0004, shear_web_thickness=0.0002,
                          web_positions=WEBS, cap_windows=((0.40, 0.55),), pitch_axis=0.5)
    mesh = shell_mesh(blade, h=0.03, zs=[1.0, 2.0])
    assert "transition" in set(mesh.node_origin)
    assert _worst_quad(mesh) > 0.55  # was 0.04


def _published():
    """The wind blades of the private data checkout with a structure to mesh, none without the checkout."""
    env = os.environ.get("PRIVATE_DATA_DIR")
    for root in ([Path(env)] if env else []) + [ROOT / "private_data"]:
        found = sorted(p for d in (root / "wind", root) if d.is_dir() for p in d.glob("iea*/IEA-*-RWT.yaml"))
        if found:
            return found
    return []


@pytest.mark.skipif(not _published(), reason="private blade data not cloned")
@pytest.mark.parametrize("h", [1.0, 2.0])
@pytest.mark.parametrize("path", _published(), ids=lambda p: p.stem)
def test_the_published_blades_are_meshed_at_coarse_sizes(path, h):
    """BG-191, BG-192: three of them stopped the mesher, at sizes no gallery blade is meshed at."""
    mesh = shell_mesh(BladeGeometry.from_windio(path, cap_id="between_webs"), h=h)
    assert len(mesh.elements) > 1000
