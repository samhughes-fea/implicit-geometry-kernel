"""Regression tests for BG-063, BG-064 and BG-065 (logged by V3, Section 3).

BG-065: the ruled-strip mesher's station nodes lie on the skin mid ring of the
cut, and its chords stay within the (R9.4) sagitta at every size.
BG-063: ``sheet_intersection`` reports only crossings, on either mesher's names.
BG-064: ``mid_surface_fold`` does not flag the trailing-edge ridge.
"""

from collections import defaultdict

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.topology.sizing import EPS_OVER_C
from implicit_geometry_kernel.mesh.health import detect_mid_surface_fold, detect_sheet_intersection, run_mesh_health
from implicit_geometry_kernel.mesh.shell import shell_mesh

# Some tests here run the ruled-strip mesher, deprecated in 0.9.7; remove or port
# them to the partition mesher when it goes in 0.9.8.
pytestmark = pytest.mark.filterwarnings("ignore:the ruled-strip shell mesher:DeprecationWarning")


def _geo():
    af = Airfoil.naca4("2418")
    stations = [Station(z=0.0, chord=1.5, airfoil=af, twist=8.0), Station(z=3.0, chord=1.0, airfoil=af, twist=0.0)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.006, spar_cap_thickness=0.012,
                         shear_web_thickness=0.006, pitch_axis=0.3)


GEO = _geo()


@pytest.fixture(scope="module", params=["ruled", "partition"])
def mesh(request):
    return shell_mesh(GEO, h=0.1, method=request.param)


def _mid_ring(z):
    xy = np.asarray(GEO.section_at(float(z)).shell_graph().loop_polygon(), float)
    keep = np.r_[True, np.linalg.norm(np.diff(xy, axis=0), axis=1) > 1e-14]
    return xy[keep]


def _station_ring(m, z):
    """Skin nodes of station ``z`` in loop order, from the skin quads' station edges."""
    adj = defaultdict(set)
    for e, s in zip(m.elements, m.surface):
        if s != "skin":
            continue
        for a, b in zip(e, (*e[1:], e[0])):
            if abs(m.nodes[a, 2] - z) < 1e-9 and abs(m.nodes[b, 2] - z) < 1e-9:
                adj[a].add(b)
                adj[b].add(a)
    start = next(iter(adj))
    loop, prev, cur = [start], None, start
    while True:
        nxt = [k for k in adj[cur] if k != prev]
        prev, cur = cur, nxt[0]
        if cur == start:
            return m.nodes[loop][:, :2]
        loop.append(cur)


def _to_polyline(points, poly):
    a, ab = poly[:-1], np.diff(poly, axis=0)
    dd = np.einsum("ij,ij->i", ab, ab)
    out = np.empty(len(points))
    for k, p in enumerate(points):
        t = np.clip(np.einsum("ij,ij->i", p - a, ab) / dd, 0.0, 1.0)
        out[k] = np.min(np.linalg.norm(a + t[:, None] * ab - p, axis=1))
    return out


@pytest.mark.parametrize("sizing", [{"h": 0.1}, {"h": 0.05}, {}], ids=["h=0.1", "h=0.05", "default"])
def test_ruled_station_nodes_are_on_the_mid_ring_bg065(sizing):
    m = shell_mesh(GEO, method="ruled", **sizing) if sizing else shell_mesh(GEO)
    assert "partition" not in tuple(m.constructor)
    for z in (0.0, 3.0):
        ring, mid = _station_ring(m, z), _mid_ring(z)
        assert float(_to_polyline(ring, mid).max()) < 1e-9
        dense = np.concatenate([a + np.linspace(0, 1, 8, endpoint=False)[:, None] * (b - a)
                                for a, b in zip(mid[:-1], mid[1:])])
        height = float(_to_polyline(dense, np.vstack([ring, ring[:1]])).max())
        chord = float(GEO.section_at(z).chord)
        assert height <= 1.02 * EPS_OVER_C * chord


def test_clean_meshes_have_no_sheet_crossing_or_te_fold_bg063_bg064(mesh):
    hits = run_mesh_health(mesh)
    codes = {h.code for h in hits}
    assert "sheet_intersection" not in codes
    assert "mid_surface_fold" not in codes


def test_sheet_intersection_runs_on_partition_names_and_finds_a_real_crossing_bg063(mesh):
    te = [(i, str(p)) for i, p in enumerate(mesh.partition) if "trailing_edge" in str(p)]
    assert {p.split(":")[0] for _i, p in te} == {"skin_suction_surface", "skin_pressure_surface"}
    suction = {k for i, p in te if "suction" in p for k in mesh.elements[i]}
    pressure = [k for i, p in te if "pressure" in p for k in mesh.elements[i]
                if k not in suction and 1.0 < mesh.nodes[k, 2] < 2.0]
    nodes = np.array(mesh.nodes, float)
    # the pressure-side TE node closest to the suction sheet, pushed through it
    pairs = [(float(np.linalg.norm(nodes[s] - nodes[k])), k, s) for k in set(pressure) for s in suction
             if abs(nodes[s, 2] - nodes[k, 2]) < 1e-9]
    _gap, k, s = min(pairs)
    nodes[k] = nodes[k] + 2.0 * (nodes[s] - nodes[k])
    broken = type("M", (), {})()
    for key in ("elements", "name", "partition", "constructor", "bay", "z0", "z1"):
        setattr(broken, key, getattr(mesh, key))
    broken.nodes = nodes
    hits = detect_sheet_intersection(broken)
    assert hits and all(":trailing_edge|" in h.region for h in hits)


def test_a_fold_off_the_trailing_edge_ridge_is_still_flagged_bg064():
    dtype = np.dtype([
        ("a", "i8"), ("b", "i8"), ("use", "i8"), ("e0", "i8"), ("e1", "i8"),
        ("meet", "U16"), ("kind", "U16"), ("dihedral_deg", "f8"), ("length", "f8"),
    ])
    edges = np.zeros(3, dtype=dtype)
    edges[0] = (0, 1, 2, 0, 1, "skin", "span", 156.0, 1.0)  # TE ridge, partition names
    edges[1] = (0, 1, 2, 2, 3, "skin", "span", 156.0, 1.0)  # TE ridge, ruled names
    edges[2] = (0, 1, 2, 0, 4, "skin", "span", 80.0, 1.0)   # suction TE against a cap: a fold
    quad = (0, 1, 2, 3)
    mesh = type("M", (), {})()
    mesh.elements = (quad,) * 5
    mesh.name = ("te_su", "te_pr", "te_su", "te_pr", "cap_su")
    mesh.partition = ("skin_suction_surface:trailing_edge", "skin_pressure_surface:trailing_edge",
                      "", "", "spar_cap_suction_surface")
    mesh.edges = edges
    hits = detect_mid_surface_fold(mesh, fold=45.0)
    assert [h.edge for h in hits] == [2]
