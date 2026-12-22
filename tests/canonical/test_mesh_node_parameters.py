"""Closure checks for mesh nodes as images of parameters (decision 0038, issue #282).

Every skin and web node of the shell mesh is ``X`` at a parameter point: a partition,
a span station ``z`` of the mesh and an arc position on that partition's mid-line
there. Until the mesh carries those parameters, these checks recover them and show
that each node is the geometry at its parameters, to round-off.
"""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh


@pytest.fixture(scope="module")
def case():
    stations = [
        Station(0.0, 1.0, Airfoil.naca4("2424"), twist=8.0, pitch_axis=0.3),
        Station(5.0, 0.6, Airfoil.naca4("2418"), twist=-2.0, pitch_axis=0.3, offset=(0.02, 0.05)),
    ]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02, shear_web_thickness=0.004,
                        pitch_axis=0.3, trailing_edge="pinch")
    return geo, shell_mesh(geo, h=0.3, method="partition")


def _foot(points, xy):
    """Closest point on a polyline: distance and arc fraction."""
    p = np.asarray(points, float)[:, :2]
    a, b = p[:-1], p[1:]
    d = b - a
    lengths = np.linalg.norm(d, axis=1)
    w = np.clip(np.einsum("ij,ij->i", xy - a, d) / np.maximum(lengths**2, 1e-300), 0.0, 1.0)
    q = a + w[:, None] * d
    dist = np.linalg.norm(q - xy, axis=1)
    k = int(np.argmin(dist))
    cum = np.concatenate([[0.0], np.cumsum(lengths)])
    return float(dist[k]), float((cum[k] + w[k] * lengths[k]) / cum[-1])


def test_every_shell_node_is_the_geometry_at_its_parameters(case):
    geo, mesh = case
    nodes = np.asarray(mesh.nodes)
    stations = np.asarray(mesh.stations, float)
    scale = float(np.max(np.abs(nodes[:, :2])))
    graphs: dict = {}
    params: dict = {}
    for i, el in enumerate(mesh.elements):
        if mesh.surface[i] not in ("skin", "web"):
            continue
        for n in el:
            k = int(np.argmin(np.abs(stations - nodes[n, 2])))
            z = float(stations[k])
            if mesh.node_origin[n] == "transition":
                z = float(nodes[n, 2])  # inside a bay: on the section at its own z (R9.29)
            else:
                assert abs(stations[k] - nodes[n, 2]) < 1e-9, "a shell node off every mesh station"
            graph = graphs.setdefault(z, geo.section_at(z).shell_graph())
            runs = {r.name: r for r in (*graph.loop, *graph.webs)}
            run = runs[mesh.partition[i]]
            dist, t = _foot(run.points, nodes[n, :2])
            assert dist <= 1e-12 * scale
            params.setdefault((mesh.partition[i], n), (z, t))
    assert params



def _point_at(points, along):
    p = np.asarray(points, float)[:, :2]
    seg = np.linalg.norm(np.diff(p, axis=0), axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    k = int(np.clip(np.searchsorted(cum, along, side="right") - 1, 0, len(seg) - 1))
    w = (along - cum[k]) / seg[k] if seg[k] > 0 else 0.0
    return p[k] + w * (p[k + 1] - p[k])


def test_the_mesh_carries_its_node_parameters_and_they_rebuild_every_node(case):
    geo, mesh = case
    nodes = np.asarray(mesh.nodes)
    assert len(mesh.node_host) == len(nodes) == len(mesh.node_arc)
    scale = float(np.max(np.abs(nodes[:, :2])))
    graphs: dict = {}
    shell = {int(k) for i, el in enumerate(mesh.elements) if mesh.surface[i] in ("skin", "web") for k in el}
    for k in range(len(nodes)):
        host, a = mesh.node_host[k], float(mesh.node_arc[k])
        if k not in shell:
            assert host == "" and np.isnan(a)
            continue
        z = float(nodes[k, 2])
        graph = graphs.setdefault(round(z, 9), geo.section_at(z).shell_graph())
        iv = graph.arc_intervals()
        if host == "loop":
            run = next(r for r in graph.loop if iv[r.name][0] - 1e-12 <= a <= iv[r.name][1] + 1e-12)
            xy = _point_at(run.points, a - iv[run.name][0])
        else:
            run = next(r for r in (*graph.webs, *graph.branches) if r.name == host)
            xy = _point_at(run.points, a)
        assert xy == pytest.approx(nodes[k, :2], abs=1e-12 * scale)
