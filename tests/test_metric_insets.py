"""Metric band edges, host widths and layers carried in part (decision 0031)."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade import host_width, resolve_insets
from implicit_geometry_kernel.mesh import assign_layer_extents, assign_sub_partitions, shell_mesh
from implicit_geometry_kernel.mesh.shell.fields import element_tz
from implicit_geometry_kernel.structure import Inset, LayerExtent, SubPartition, resolve_t_range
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


def _run(geo, z, name=HOST):
    g = geo.section_at(z).shell_graph()
    return next(r for r in (*g.loop, *g.webs) if r.name == name)


def _length(points):
    p = np.asarray(points, float)[:, :2]
    return float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1)))


def test_inset_ends_in_metres():
    z, L = np.array([0.0, 1.0]), np.array([0.4, 0.2])
    assert Inset("start", 0.02).t_at(z, L) == pytest.approx([0.05, 0.1])
    assert Inset("end", 0.02).t_at(z, L) == pytest.approx([0.95, 0.9])
    assert Inset(0.5, -0.02).t_at(z, L) == pytest.approx([0.45, 0.4])
    assert Inset("start", TableLaw([0.0, 1.0], [0.0, 0.02])).t_at(z, L) == pytest.approx([0.0, 0.1])
    with pytest.raises(ValueError):
        Inset("middle", 0.01)


def test_resolve_t_range_skips_absent_stations_and_keeps_plain_ends():
    t0, t1 = resolve_t_range((Inset("start", 0.02), 0.8), [0.0, 1.0, 2.0], [0.4, np.nan, 0.2])
    assert t1 == 0.8
    assert t0(np.array([0.0, 2.0])) == pytest.approx([0.05, 0.1])
    with pytest.raises(ValueError):
        resolve_t_range((Inset("start", 0.02), 0.8), [0.0], [np.nan])


def test_an_unresolved_inset_cannot_be_evaluated():
    e = LayerExtent("p", HOST, (Inset("start", 0.01), Inset("end", 0.01)), 0.001, (0.0, 3.0))
    assert e.has_insets and e.varies_in_t
    with pytest.raises(ValueError, match="resolve"):
        e.t_window(1.0)
    with pytest.raises(ValueError):
        LayerExtent("q", HOST, (0.1, 0.9), 0.001, mesh_lines="some")


def test_host_width_is_the_run_length(geo):
    w = host_width(geo, HOST, [0.0, 2.5, 5.0])
    for z, wz in zip([0.0, 2.5, 5.0], w):
        assert wz == pytest.approx(_length(_run(geo, z).points))
    assert w[0] > w[-1]  # the cap narrows with the chord
    assert np.isnan(host_width(geo, "no_such_run", 1.0))
    assert np.ndim(host_width(geo, HOST, 1.0)) == 0


def test_resolve_insets_places_the_edge_in_metres(geo):
    d = 0.03
    e = LayerExtent("p", HOST, (Inset("start", d), Inset("end", d)), 0.001, (0.0, 4.0))
    (r,) = resolve_insets([e], geo, [0.0, 1.0, 2.0, 3.0, 4.0, 5.0])
    assert not r.has_insets
    for z in (0.0, 2.0, 4.0):
        L = _length(_run(geo, z).points)
        t0, t1 = r.t_window(z)
        assert float(t0) * L == pytest.approx(d)
        assert (1.0 - float(t1)) * L == pytest.approx(d)
    plain = LayerExtent("q", HOST, (0.1, 0.9), 0.001)
    assert resolve_insets([plain], geo, [0.0])[0] is plain


def _stagger(n, step, mesh_lines):
    # n plies on the cap, ply k inset k*step from both cap edges, all full span.
    return [LayerExtent(f"ply{k}", HOST, (Inset("start", k * step) if k else 0.0, Inset("end", k * step) if k else 1.0),
                        0.001, position=k, mesh_lines=mesh_lines) for k in range(n)]


def test_the_mesher_puts_lines_on_metric_edges(geo):
    ex = _stagger(3, 0.04, "all")
    mesh = shell_mesh(geo, h=0.3, method="partition", sub_partitions=ex)
    a = assign_layer_extents(mesh, geo, ex)
    assert not a.straddles.any()
    assert {len(k) for k, c in zip(a.layers, a.covered) if c} == {1, 2, 3}
    assert all(s == (1.0,) * len(s) for s in a.layer_shares)
    # At each station a node row sits 0.04 m and 0.08 m from the cap's start.
    nodes = np.asarray(mesh.nodes)
    for z in mesh.stations:
        run = _run(geo, z)
        L = _length(run.points)
        on = {j for i, p in enumerate(mesh.partition) if p == HOST for j in mesh.elements[i]}
        row = [j for j in on if abs(nodes[j, 2] - z) < 1e-9]
        from implicit_geometry_kernel.mesh.shell.fields import _project_t
        s = sorted(_project_t(np.asarray(run.points, float), nodes[j, :2]) * L for j in row)
        for d in (0.04, 0.08):
            assert min(abs(np.asarray(s) - d)) < 1e-6


def _ply_volume(mesh, geo, a):
    nodes = np.asarray(mesh.nodes)
    vol = 0.0
    for i, ts in enumerate(a.layer_thicknesses):
        if not ts:
            continue
        p = nodes[list(mesh.elements[i])]
        area = 0.5 * (np.linalg.norm(np.cross(p[2] - p[0], p[1] - p[0])) + np.linalg.norm(np.cross(p[3] - p[0], p[2] - p[0])))
        vol += area * sum(ts)
    return vol


def test_span_only_lines_carry_partial_plies_at_their_share(geo):
    n, step = 8, 0.012
    span = _stagger(n, step, "span")
    full = _stagger(n, step, "all")
    m_span = shell_mesh(geo, h=0.3, method="partition", sub_partitions=span)
    m_full = shell_mesh(geo, h=0.3, method="partition", sub_partitions=full)
    assert len(m_span.elements) < len(m_full.elements)  # no line at every ply edge
    a = assign_layer_extents(m_span, geo, span)
    assert not a.straddles.any()
    partial = [s for row in a.layer_shares for s in row if s < 1.0 - 1e-9]
    assert partial and min(partial) > 0.0
    for ts, ss in zip(a.layer_thicknesses, a.layer_shares):
        assert ts == pytest.approx(tuple(0.001 * s for s in ss))
    # The plies' volume is the same with and without the lines: the share
    # puts each partial ply's material on the elements its edge crosses.
    v_span = _ply_volume(m_span, geo, a)
    v_full = _ply_volume(m_full, geo, assign_layer_extents(m_full, geo, full))
    assert v_span == pytest.approx(v_full, rel=1e-3)  # R9.12: ply share on crossed elements
    # And it matches the plies' own area: sum over k of (W - 2 k step), times t, along the span.
    zs = np.linspace(0.0, 5.0, 101)
    w = host_width(geo, HOST, zs)
    per_z = sum(np.clip(w - 2 * k * step, 0.0, None) for k in range(n)) * 0.001
    exact = float(np.sum(0.5 * (per_z[1:] + per_z[:-1]) * np.diff(zs)))
    assert v_span == pytest.approx(exact, rel=1e-3)  # R9.12: ply share on crossed elements


def test_sub_partitions_take_metric_edges_too(geo):
    band = SubPartition("flange", HOST, (Inset("start", 0.05), Inset("end", 0.05)), 0.01)
    mesh = shell_mesh(geo, h=0.3, method="partition", sub_partitions=[band])
    a = assign_sub_partitions(mesh, geo, [band])
    assert (a.band == "flange").any()
    assert not a.straddles.any()
    t, _ = element_tz(mesh, geo)
    on = np.array([p == HOST for p in mesh.partition])
    assert ((a.band == "flange") == (on & (a.band == "flange"))).all()


def test_a_layer_edge_close_to_a_mesh_line_stands_on_it_and_the_layer_keeps_its_area(geo):
    """BG-152, R9.36: no edge moves more than ``e h``, the move is on the record, and no layer loses area or width."""
    from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

    h = 0.3
    ex = _stagger(5, 0.012, "all")
    ex.append(LayerExtent("strip", HOST, (0.5, Inset(0.5, 0.004)), 0.001, position=9))  # narrower than e h
    web = _run(geo, 2.5, "shear_web_0").name
    ex.append(LayerExtent("web_ply", web, (Inset("start", 0.010), Inset("end", 0.010)), 0.001))
    mesh = shell_mesh(geo, h=h, method="partition", sub_partitions=ex, strict=True)
    lines = {line.key: line for line in mesh.skeleton if "band" in repr(line.key)}
    offsets = {key: max(map(abs, line.offset)) for key, line in lines.items()}
    assert 0.0 < max(offsets.values()) <= DEFAULT_TOLERANCES.mesh_line * h * (1.0 + 1e-9)
    assert offsets[("band", "ply1", 0)] == pytest.approx(0.012) and offsets[("band", "strip", 0)] == 0.0
    assert offsets[("web_line", web, ("band", "web_ply", 0))] == pytest.approx(0.010)
    a = assign_layer_extents(mesh, geo, ex)
    assert not a.straddles.any()
    area = np.asarray(mesh.element_quality["area"], float)
    got = {e.layer: sum(area[i] * s for i in range(len(area)) for k, s in zip(a.layers[i], a.layer_shares[i]) if k == e.layer)
           for e in ex}
    span = mesh.stations[-1] - mesh.stations[0]
    for k in range(1, 5):  # each ply is 2 x 12 mm narrower than the one before
        assert got[f"ply{k - 1}"] - got[f"ply{k}"] == pytest.approx(0.024 * span, rel=0.02)  # R9.12: 1 % of an element per edge
    assert got["strip"] == pytest.approx(0.004 * span, rel=0.02)  # R9.12
