"""Junction refinement on the partition mesher: the edge at each web foot sized by its joint angle."""

import math

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.invariants import check_junctions, check_shell_mesh
from implicit_geometry_kernel.mesh.shell.partition_mesh import junction_edge, partition_mesh

H = 0.08
RATIO = 0.4


def _blade(layout="2D-F-LC-0R"):
    foil = Airfoil.naca4("0018")
    stations = [
        Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3),
        Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, layout, 0.004,
        spar_cap_thickness=0.008, shear_web_thickness=0.004, pivot_fraction=0.3,
    )


@pytest.fixture(scope="module")
def pair():
    geo = _blade()
    return geo, partition_mesh(geo, h=H), partition_mesh(geo, h=H, junction_refine=RATIO)


def _station_edges_at(mesh, nid, surface):
    """Lengths of the in-station edges of ``surface`` elements that meet node ``nid``."""
    out = []
    z = mesh.nodes[nid, 2]
    for e, s in zip(mesh.elements, mesh.surface):
        if s != surface or nid not in e:
            continue
        k = list(e).index(nid)
        for other in (e[k - 1], e[(k + 1) % len(e)]):
            if abs(mesh.nodes[other, 2] - z) < 1e-12:
                out.append(float(np.linalg.norm(mesh.nodes[other] - mesh.nodes[nid])))
    return out


def test_junction_edge_follows_the_joint_angle():
    assert junction_edge(0.1, 0.5, 90.0) == pytest.approx(0.05)
    assert junction_edge(0.1, 0.5, 30.0) == pytest.approx(0.025)
    assert junction_edge(0.1, 0.5, 150.0) == pytest.approx(junction_edge(0.1, 0.5, 30.0))
    assert junction_edge(0.1, 0.5, 5.0) == pytest.approx(0.1 * 0.5 * 0.25)  # floor
    assert junction_edge(0.1, 0.5, None) == pytest.approx(0.05)
    assert junction_edge(0.1, 0.5, float("nan")) == pytest.approx(0.05)


def test_off_by_default_and_recorded(pair):
    geo, plain, refined = pair
    assert plain.digest() == partition_mesh(geo, h=H, junction_refine=None).digest()
    assert plain.provenance()["junction_refine"] is None
    assert refined.provenance()["junction_refine"] == pytest.approx(RATIO)
    assert refined.recipe.junction_refine == pytest.approx(RATIO)


def test_refined_mesh_keeps_every_invariant(pair):
    geo, _plain, refined = pair
    assert check_shell_mesh(refined) == []
    assert check_junctions(refined, geo) == []
    assert refined.stations == _plain.stations


def test_edges_at_feet_are_sized_by_phi(pair):
    geo, plain, refined = pair
    feet = [line for line in refined.skeleton if line.kind == "junction"]
    assert feet
    graphs = {}
    checked = 0
    for line in feet:
        for j, nid in enumerate(line.node):
            if nid < 0 or line.held[j]:
                continue
            z = refined.stations[j]
            graph = graphs.setdefault(j, geo.section_at(z).shell_graph())
            node = graph.skeleton().by_key().get(line.key)
            if node is None or node.phi_deg is None:
                continue
            target = junction_edge(H, RATIO, node.phi_deg)
            skin = _station_edges_at(refined, nid, "skin")
            web = _station_edges_at(refined, nid, "web")
            assert skin and web
            # The node spacing is the edge measure's equal steps, rounded up in
            # count, so an edge at the foot is at most the target plus the
            # grading over one edge.
            assert max(skin) <= target * (1.0 + 0.25) + 1e-9
            assert max(web) <= target * (1.0 + 0.25) + 1e-9
            checked += 1
    assert checked >= len(refined.stations)


def test_refinement_adds_elements_near_feet_only(pair):
    _geo, plain, refined = pair
    n_plain = sum(s == "skin" for s in plain.surface)
    n_refined = sum(s == "skin" for s in refined.surface)
    assert n_refined > n_plain
    # Far from the feet the skin keeps about the plain spacing: the refined
    # ring has fewer than twice the plain ring's nodes.
    assert n_refined < 2 * n_plain


def test_skin_area_is_unchanged_by_refinement(pair):
    _geo, plain, refined = pair

    def area(mesh):
        total = 0.0
        for e, s in zip(mesh.elements, mesh.surface):
            if s != "skin":
                continue
            p = mesh.nodes[list(e)]
            total += 0.5 * float(np.linalg.norm(np.cross(p[2] - p[0], p[3] - p[1])))
        return total

    assert area(refined) == pytest.approx(area(plain), rel=2e-3)


def test_shell_mesh_passes_it_through_and_refuses_the_ruled_mesher():
    geo = _blade()
    mesh = shell_mesh(geo, h=H, junction_refine=0.5, strict=True)
    assert mesh.recipe.junction_refine == pytest.approx(0.5)
    with pytest.raises(ValueError, match="junction_refine"):
        shell_mesh(geo, h=H, junction_refine=0.5, method="ruled")
    with pytest.raises(ValueError, match="junction_refine"):
        shell_mesh(geo, h_over_c=0.05, junction_refine=0.5)


@pytest.mark.parametrize("bad", [0.0, -0.1, 1.5])
def test_bad_ratio_is_refused(bad):
    with pytest.raises(ValueError, match="junction_refine"):
        partition_mesh(_blade(), h=H, junction_refine=bad)


def test_ratio_one_refines_only_leaning_webs():
    """At ratio 1 a right-angle foot keeps h; the cap bites only below 90 degrees."""
    assert junction_edge(H, 1.0, 90.0) == pytest.approx(H)
    assert junction_edge(H, 1.0, 60.0) == pytest.approx(H * math.sin(math.radians(60.0)))
