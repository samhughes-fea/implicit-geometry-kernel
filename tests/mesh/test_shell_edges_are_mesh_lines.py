"""A partition's edge is one mesh line along the span, also where a web beside it is absent (BG-247)."""

from dataclasses import replace
from importlib import import_module

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.held_feet import settle_held_feet
from implicit_geometry_kernel.mesh.shell.partition_shares import partition_shares

mesher = import_module("implicit_geometry_kernel.mesh.shell.partition_mesh")
WEBS = (0.35, 0.60)


def _along(*places):
    z, at = zip(*places)
    return lambda s: float(np.interp(s, z, at))


def _blade(aft, window):
    """An elliptic blade of constant chord: the cap's aft edge at ``aft(z)`` of the chord, the aft web in ``window``."""
    foil = Airfoil.ellipse(0.4)
    geo = BladeGeometry(
        [Station(z, 2.0, foil, pitch_axis=0.5) for z in (0.0, 6.0)], "2D-F-LC-0R", 0.01,
        spar_cap_thickness=0.02, shear_web_thickness=0.01, web_positions=WEBS, pitch_axis=0.5,
        cap_windows=lambda z: [(0.40, aft(z))] * 2,
    )
    graph = geo.region_graph
    fore, last = graph.webs
    geo.region_graph = replace(graph, webs=(fore, replace(last, z0=window[0], z1=window[1])))
    return geo


def _on_two_partitions(mesh, geo) -> list[int]:
    """The skin elements no partition holds whole."""
    shares = mesh.partition_shares or partition_shares(mesh, geo)
    return [i for i, s in enumerate(mesh.surface) if s == "skin" and max(v for _, v in shares[i]) < 1.0 - 1e-6]


CASES = pytest.mark.parametrize("aft, window", [
    # the cap's edge passes the place the aft web will stand on, inboard of where the web starts
    (_along((0, 0.52), (3, 0.70)), (3.0, None)),
    # and outboard of where it ends
    (_along((3, 0.70), (6, 0.52)), (None, 3.0)),
], ids=["before-the-web-starts", "after-the-web-ends"])


@CASES
@pytest.mark.parametrize("h", [0.2, 0.1])
def test_no_element_stands_on_two_partitions_where_a_cap_edge_passes_an_absent_web(aft, window, h) -> None:
    """The rule for any blade: each count change stays inside its partition, so every skin element has one partition."""
    geo = _blade(aft, window)
    mesh = shell_mesh(geo, h=h)
    assert _on_two_partitions(mesh, geo) == []


@CASES
def test_a_cap_edge_keeps_its_line_past_an_absent_web(aft, window, monkeypatch) -> None:
    """The edge is followed under one key over the stations where the web is absent."""
    seen: list = []

    def spy(track, feet, foot_lines, lengths, z_list):
        lines, bounds = settle_held_feet(track, feet, foot_lines, lengths, z_list)
        seen.append((bounds, list(z_list)))
        return lines, bounds

    monkeypatch.setattr(mesher, "settle_held_feet", spy)
    shell_mesh(_blade(aft, window), h=0.2)
    bounds, zs = seen[0]
    lo, hi = (0.0, 3.0) if window[0] else (3.0, 6.0)
    pair = ("spar_cap_suction_surface", "skin_suction_surface")
    keys = {k for at, z in zip(bounds, zs) if lo < z < hi for k in at if k[1][0] == pair}
    assert len(keys) == 1


def test_a_held_foot_moves_to_the_side_of_the_edge_it_starts_on() -> None:
    """The tracker alone: an edge that passes a held foot between two stations is put back on one side of it."""
    foot = ("junction", "shear_web_0", 0)
    feet = {(3, "shear_web_0", 0): 0.50}
    held = [{foot: 0.50} for _ in range(4)]
    edge = [0.46, 0.48, 0.52, 0.54]

    def track(lines):
        return [{("partition_boundary", (("cap", "skin"), foot if lines[j][foot] < u else None), 0): u}
                for j, u in enumerate(edge)]

    assert len({k for at in track(held) for k in at}) == 2
    lines, bounds = settle_held_feet(track, feet, held, [10.0] * 4, [0.0, 1.0, 2.0, 3.0])
    assert len({k for at in bounds for k in at}) == 1
    assert [lines[j][foot] < edge[j] for j in range(4)] == [True] * 4
    assert lines[3][foot] == 0.50  # where the web is, its foot stays


def test_a_foot_that_is_there_is_not_moved() -> None:
    """An edge that crosses a web that is really there becomes a new line, as before."""
    foot = ("junction", "shear_web_0", 0)
    feet = {(j, "shear_web_0", 0): 0.50 for j in range(4)}
    here = [{foot: 0.50} for _ in range(4)]
    edge = [0.46, 0.48, 0.52, 0.54]

    def track(lines):
        return [{("partition_boundary", (("cap", "skin"), foot if lines[j][foot] < u else None), 0): u}
                for j, u in enumerate(edge)]

    lines, bounds = settle_held_feet(track, feet, here, [10.0] * 4, [0.0, 1.0, 2.0, 3.0])
    assert lines == here and len({k for at in bounds for k in at}) == 2
