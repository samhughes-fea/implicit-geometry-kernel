"""An element beside a strip too narrow for elements of its own carries the strip at its share (R9.42, BG-209, BG-211)."""

from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import apply_layer_extents, shell_mesh
from implicit_geometry_kernel.mesh.shell.partition_mesh import shell_graph_at
from implicit_geometry_kernel.mesh.shell.partition_shares import partition_shares, shared_wall
from implicit_geometry_kernel.structure import LayerExtent

SPAN, CAP = 6.0, 0.06
SIDES = ("spar_cap_suction_surface", "spar_cap_pressure_surface")


@pytest.fixture(scope="module")
def blade():
    """A blade of constant section whose caps run 36 mm past the aft web's foot."""
    foil = Airfoil.ellipse(0.4)
    return BladeGeometry([Station(z, 3.0, foil, pitch_axis=0.5) for z in (0.0, SPAN)], "2D-F-LC-0R", 0.03,
                         spar_cap_thickness=CAP, shear_web_thickness=0.03, web_positions=(0.35, 0.60),
                         pitch_axis=0.5, cap_windows=((0.40, 0.612),) * 2)


@pytest.fixture(scope="module")
def widths(blade):
    """The width of each cap in the section, the same at every station."""
    runs = {r.name: np.asarray(r.points, float)[:, :2] for r in shell_graph_at(blade, 0.5 * SPAN).loop}
    return {name: float(np.linalg.norm(np.diff(runs[name], axis=0), axis=1).sum()) for name in SIDES}


@pytest.fixture(scope="module")
def coarse(blade):
    return shell_mesh(blade, h=0.5)


def _areas(mesh):
    nodes = np.asarray(mesh.nodes, float)
    out = np.zeros(len(mesh.elements))
    for i, conn in enumerate(mesh.elements):
        p = nodes[list(conn)]
        c = p.mean(axis=0)
        out[i] = sum(0.5 * np.linalg.norm(np.cross(p[k] - c, p[(k + 1) % len(p)] - c)) for k in range(len(p)))
    return out


def _volume(mesh, layer):
    """The volume of one layer over the mesh."""
    return sum(a * t for a, keys, ts in zip(_areas(mesh), mesh.layers, mesh.layer_thicknesses)
               for key, t in zip(keys, ts) if key == layer)


def test_the_strip_is_too_narrow_for_elements_and_its_neighbours_cover_it(coarse, widths):
    """The cap's edge stands on the web's foot, so the cap's own elements are narrower than the cap."""
    areas = _areas(coarse)
    for name in SIDES:
        own = sum(a for a, part in zip(areas, coarse.partition) if part == name)
        assert own < 0.96 * widths[name] * SPAN
    mixed = [s for s in coarse.partition_shares if len(s) > 1]
    assert mixed and all(s[1][0] in SIDES for s in mixed)
    for shares in coarse.partition_shares:
        assert sum(s for _name, s in shares) == pytest.approx(1.0, abs=1e-12)


def test_the_cap_keeps_its_volume_in_the_default_wall(coarse, widths):
    """BG-209: 5.6 % of each cap was skin. What is left is the chord error of the elements on the curved skin."""
    for name in SIDES:
        assert _volume(coarse, name) == pytest.approx(widths[name] * SPAN * CAP, rel=1e-3)  # R9.23


def test_the_cap_keeps_its_volume_in_layers_given_on_its_partition(blade, coarse, widths):
    """BG-209: a layer on the cap's partition reaches the elements that cover the strip, at the strip's share."""
    extents = [LayerExtent(f"ply@{name}", name, (0.0, 1.0), 0.001, layer=f"ply@{name}", mesh_lines="span")
               for name in sorted(set(coarse.partition)) if coarse.surface[coarse.partition.index(name)] == "skin"]
    layered = apply_layer_extents(coarse, blade, extents)
    for name in SIDES:
        assert _volume(layered, f"ply@{name}") == pytest.approx(widths[name] * SPAN * 0.001, rel=1e-3)  # R9.23
    every = sum(a * sum(ts) for a, ts, srf in zip(_areas(layered), layered.layer_thicknesses, layered.surface)
                if srf == "skin")
    skin = sum(a for a, srf in zip(_areas(layered), layered.surface) if srf == "skin")
    assert every == pytest.approx(skin * 0.001, rel=1e-9)  # one ply everywhere: no element has more or less


def test_a_mesh_fine_enough_for_the_strip_has_no_shares(blade, widths):
    """Where the strip has elements of its own every element is wholly on its partition, and nothing changes."""
    fine = shell_mesh(blade, h=0.15)
    assert fine.partition_shares == ()
    assert partition_shares(fine, blade) == tuple(((part, 1.0),) for part in fine.partition)
    for name in SIDES:
        assert _volume(fine, name) == pytest.approx(widths[name] * SPAN * CAP, rel=1e-3)  # R9.23


def test_a_shared_wall_is_each_wall_at_its_share_laid_from_the_mould_line():
    """R9.42: the cap is the innermost layer; the two skins, both at the mould line, stand together outside it."""
    walls = {"skin": (0.03, 0.0, ("skin",), (0.03,)), "cap": (0.03, 0.03, ("cap", "skin_under_cap"), (0.06, 0.03))}
    thickness, eccentricity, layers, thick = shared_wall((("skin", 0.75), ("cap", 0.25)), walls)
    assert layers == ("cap", "skin", "skin_under_cap")
    assert thick == pytest.approx((0.015, 0.0225, 0.0075), abs=1e-15)
    assert (thickness, eccentricity) == pytest.approx((0.03, 0.0075), abs=1e-15)
    assert shared_wall((("skin", 1.0),), walls) == walls["skin"]


def test_an_edge_on_the_loop_start_is_measured_round_the_loop(blade):
    """BG-211: an edge that crosses the loop's start lies on the last run and the first, and one that ends on
    the start, whose node there has arc 0, lies on the last run only."""
    arcs = shell_graph_at(blade, 0.0).arc_intervals()
    loop = [r.name for r in shell_graph_at(blade, 0.0).loop]
    first, last = min(loop, key=lambda name: arcs[name][0]), max(loop, key=lambda name: arcs[name][1])
    ring = arcs[last][1]
    assert arcs[first][0] == 0.0 and min(arcs[first][1], ring - arcs[last][0]) > 0.1
    node_arc = np.array([ring - 0.05, 0.05, 0.0, 0.1, ring - 0.1, 0.0, ring - 0.1, 0.0])
    z = [0.0, 0.0, SPAN, SPAN, 0.0, 0.0, SPAN, SPAN]
    mesh = SimpleNamespace(nodes=np.column_stack([np.zeros(8), np.zeros(8), z]), elements=((0, 1, 3, 2), (4, 5, 7, 6)),
                           surface=("skin", "skin"), partition=(first, last), stations=(0.0, SPAN),
                           node_host=("loop",) * 8, node_arc=node_arc)
    across, up_to = partition_shares(mesh, blade)
    assert [name for name, _s in across] == [first, last]
    assert [s for _name, s in across] == pytest.approx([0.75, 0.25], abs=1e-12)
    assert up_to == ((last, 1.0),)


def test_a_layer_is_measured_on_both_rows_of_the_bay_before_its_partition_ends():
    """BG-214: webs that begin at mid-span end the whole skin there; the bay before them carries the layer as every other."""
    foil = Airfoil.ellipse(0.4)
    geo = BladeGeometry([Station(z, 3.0, foil, pitch_axis=0.5) for z in (0.0, SPAN)], "2D-F-LC-0R", 0.03,
                        spar_cap_thickness=CAP, shear_web_thickness=0.03, web_positions=(0.35, 0.60), pitch_axis=0.5)
    graph = geo.region_graph
    geo.region_graph = replace(graph, webs=tuple(replace(web, z0=0.5 * SPAN) for web in graph.webs))
    host = "skin_suction_surface"
    assert host in {r.name for r in shell_graph_at(geo, 1.0).loop}
    assert host not in {r.name for r in shell_graph_at(geo, 0.5 * SPAN).loop}
    extent = LayerExtent("ply", host, (0.31, 0.57), 0.01, z_range=(0.0, 0.5 * SPAN), mesh_lines="span")
    mesh = apply_layer_extents(shell_mesh(geo, h=0.5), geo, [extent])
    z = np.asarray(mesh.nodes, float)[:, 2]
    rows = [row for row in sorted(set(mesh.stations)) if row <= 0.5 * SPAN + 1e-9]
    per_bay = []
    for z0, z1 in zip(rows[:-1], rows[1:]):
        inside = [z0 < z[list(conn)].mean() < z1 for conn in mesh.elements]
        per_bay.append(sum(a * t for a, keys, ts, ok in zip(_areas(mesh), mesh.layers, mesh.layer_thicknesses, inside)
                           if ok for key, t in zip(keys, ts) if key == "ply") / (z1 - z0))
    assert len(per_bay) > 2 and per_bay[-1] == pytest.approx(per_bay[0], rel=1e-5)
