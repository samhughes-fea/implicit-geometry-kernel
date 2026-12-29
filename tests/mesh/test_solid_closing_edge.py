"""A trailing edge whose two walls close layer by layer (R14 Section 3.3, BG-285).

The sections are made up: an ellipse-like nose with straight sides behind it, so that the
area of every layer in the wedge has a closed form or can be counted on a grid.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.skeleton import run_t
from implicit_geometry_kernel.mesh import section_solid_mesh
from implicit_geometry_kernel.provenance import capture_events
from implicit_geometry_kernel.structure import LayerExtent

#: chord fraction the straight sides start at, and the section's pitch axis
_STRAIGHT, _AXIS = 0.3, 0.3
#: where the counts start: in the bay behind the last web
_FROM = 0.62
_SUCTION, _PRESSURE = "skin_suction_surface:trailing_edge", "skin_pressure_surface:trailing_edge"


def _section(half_angle, base=0.0, skin=0.006, droop=0.0):
    slope = np.tan(np.radians(half_angle))
    top = 0.5 * base + (1.0 - _STRAIGHT) * slope
    u = np.linspace(0.0, 1.0, 60)[:, None]
    P = np.array([[0.0, 0.0], [0.0, 0.7 * top], [_STRAIGHT - 0.12, top + 0.12 * slope], [_STRAIGHT, top]])
    nose = (1 - u) ** 3 * P[0] + 3 * u * (1 - u) ** 2 * P[1] + 3 * u**2 * (1 - u) * P[2] + u**3 * P[3]
    x = np.linspace(_STRAIGHT, 1.0, 25)[1:]
    side = np.vstack([nose, np.column_stack([x, top - (x - _STRAIGHT) * slope])])
    ring = np.vstack([side[::-1], (side * [1, -1])[1:]])
    ring[:, 1] -= np.tan(np.radians(droop)) * np.maximum(ring[:, 0] - 0.5, 0.0) ** 2     # the tail turns down by ``droop``
    foil = Airfoil(ring)
    blade = BladeGeometry([Station(z, 1.0, foil, pitch_axis=_AXIS) for z in (0.0, 6.0)], "2D-F-LC-0R", skin, 0.008, 0.002,
                          web_positions=(0.18, 0.4), pitch_axis=_AXIS, trailing_edge="pinch")
    return blade.section_at(3.0)


def _extents(cut, suction, pressure, ends=()):
    """The trailing walls' layers ``L0``, ``L1``... outermost first; ``ends``: ``{(host, layer): chord fraction}``.

    Returns the extents and, for each entry of ``ends``, the distance along the outline from the tip to the layer's end.
    """
    out, at = [], {}
    graph = cut.shell_graph()
    for run in (*graph.loop, *graph.webs):
        if run.name not in (_SUCTION, _PRESSURE):
            given = getattr(run, "layer_thicknesses_m", None) or [run.thickness / len(run.layers)] * len(run.layers)
            out += [LayerExtent(f"{key}@{run.name}", run.name, (0.0, 1.0), t, position=q, layer=key)
                    for q, (key, t) in enumerate(zip(run.layers, given))]
            continue
        P = np.asarray(run.points, float)
        t = run_t(P)
        for q, thick in enumerate(suction if run.name == _SUCTION else pressure):
            e = LayerExtent(f"L{q}@{run.name}", run.name, (0.0, 1.0), thick, position=10 - q, layer=f"L{q}")
            if (run.name, f"L{q}") in dict(ends):
                order = np.argsort(P[:, 0])
                there = float(np.interp(dict(ends)[run.name, f"L{q}"] - _AXIS, P[order, 0], t[order]))
                e = dataclasses.replace(e, t_range=(0.0, there) if t[np.argmin(P[:, 0])] < 0.5 else (there, 1.0))
                at[run.name, f"L{q}"] = np.array([np.interp(there, t, P[:, 0]) + _AXIS, np.interp(there, t, P[:, 1])])
            out.append(e)
    return out, at


def _areas(mesh, start=0.0):
    """Each trailing layer's area behind the chord fraction ``start``, m2."""
    out: dict[tuple[str, str], float] = {}
    for el, run, layer in zip(mesh.elements, mesh.region, mesh.layer):
        if run not in (_SUCTION, _PRESSURE):
            continue
        p = mesh.nodes[list(el)] + [_AXIS, 0.0]
        q = []
        for a, b in zip(p, np.roll(p, -1, axis=0)):
            if a[0] >= start:
                q.append(a)
            if (a[0] - start) * (b[0] - start) < 0.0:
                q.append(a + (start - a[0]) / (b[0] - a[0]) * (b - a))
        if len(q) > 2:
            x, y = np.array(q).T
            out[run, str(layer)] = out.get((run, str(layer)), 0.0) + 0.5 * abs(float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)))
    return out


def _counted(half_angle, base, suction, pressure, at, base_is="halves"):
    """Each layer's area and the empty area between the walls, counted on a grid by the rule itself, without the mesher."""
    nx, ny = 4000, 1200
    beta = np.radians(half_angle)
    x = _FROM + (1.0 - _FROM) * (np.arange(nx) + 0.5) / nx
    half = 0.5 * base + (1.0 - x) * np.tan(beta)
    y = half[:, None] * ((np.arange(ny) + 0.5) / ny * 2.0 - 1.0)
    cell = np.broadcast_to(half[:, None] * 2.0 / ny * (1.0 - _FROM) / nx, y.shape)
    behind = np.broadcast_to((1.0 - x)[:, None], y.shape)

    def wall(sign, thicknesses, host, on_base):
        depth = (half[:, None] - sign * y) * np.cos(beta)
        depth = np.where(on_base & (behind < depth), behind, depth) if base else depth
        along = behind * np.cos(beta) + (sign * y - 0.5 * base) * np.sin(beta)
        layer, top = np.full(y.shape, -1), np.zeros(y.shape)
        for q, t in enumerate(thicknesses):
            p = at.get((host, f"L{q}"))
            here = np.ones(y.shape, bool) if p is None else (
                along > (1.0 - p[0]) * np.cos(beta) + (sign * p[1] - 0.5 * base) * np.sin(beta))
            layer[(layer < 0) & here & (depth >= top) & (depth < top + t)] = q
            top = top + t * here
        return depth, layer

    up = y > 0.0 if base_is == "halves" else np.full(y.shape, True)
    d_s, l_s = wall(1.0, suction, _SUCTION, up)
    d_p, l_p = wall(-1.0, pressure, _PRESSURE, ~up)
    of_s = (l_s >= 0) & ((d_s <= d_p) | (l_p < 0))
    of_p = (l_p >= 0) & ~of_s
    out = {(host, f"L{q}"): float(cell[own & (layer == q)].sum())
           for host, own, layer, n in ((_SUCTION, of_s, l_s, len(suction)), (_PRESSURE, of_p, l_p, len(pressure))) for q in range(n)}
    return out


def _mesh(cut, extents, **options):
    return section_solid_mesh(cut, regions="walls", extents=extents, **{"element_size": 0.02, "order": 1, **options})


def _ends_at(n, other, beta):
    """The integral over depth, from the outline to ``n``, of the distance from the tip at which the depth is met."""
    if n <= other:
        return 0.5 * n**2 / np.tan(beta)
    return 0.5 * other**2 / np.tan(beta) + (
        0.5 * (n**2 - other**2) * np.cos(2.0 * beta) + other * (n - other)) / np.sin(2.0 * beta)


@pytest.mark.parametrize("half_angle, suction, pressure", [
    (6.0, [0.002] * 3, [0.002] * 3), (1.5, [0.001] * 3, [0.001] * 3), (12.0, [0.002] * 4, [0.002] * 2), (12.0, [0.002] * 2, [0.002] * 4)])
def test_each_layer_ends_where_the_walls_meet_bg285(half_angle, suction, pressure):
    """Equations: a layer between depths ``n0`` and ``n1`` loses the integral of ``r(n)`` over them (R14 Section 3.3)."""
    cut = _section(half_angle, skin=max(sum(suction), sum(pressure)))
    with capture_events() as events:
        got = _areas(_mesh(cut, _extents(cut, suction, pressure)[0]))
    told = {(e.data["region"], e.data["layer"]): e.data["lost_m2"] for e in events if "layer ends" in e.message}
    beta = np.radians(half_angle)
    for host, own, other in ((_SUCTION, suction, pressure), (_PRESSURE, pressure, suction)):
        n = np.concatenate([[0.0], np.cumsum(own)])
        lost = np.diff([_ends_at(v, sum(other), beta) for v in n])
        for q in range(1, len(own)):
            assert got[host, "L0"] - got[host, f"L{q}"] == pytest.approx(lost[q] - lost[0], rel=2e-5)
        for q in range(len(own)):
            assert told[host, f"L{q}"] == pytest.approx(lost[q], rel=2e-5, abs=1e-9)     # columns closer than the merge distance are one


@pytest.mark.parametrize("half_angle, base, suction, pressure, ends", [
    (6.0, 0.004, [0.002] * 3, [0.002] * 3, {}),
    (8.0, 0.006, [0.002] * 2, [0.002] * 4, {}),
    (6.0, 0.0, [0.002] * 3, [0.002] * 3, {(_SUCTION, "L1"): 0.96}),
    (6.0, 0.0, [0.002, 0.008], [0.002, 0.003], {(_SUCTION, "L1"): 0.95}),
    (8.0, 0.0, [0.002, 0.012], [0.002, 0.012], {(_SUCTION, "L1"): 0.85, (_PRESSURE, "L1"): 0.83}),
])
def test_layers_against_a_count_of_the_rule_bg285(half_angle, base, suction, pressure, ends):
    """Code to code: a grid count that knows the rule and nothing of the mesh; blunt bases, and layers that end in the wedge."""
    cut = _section(half_angle, base, max(sum(suction), sum(pressure)))
    extents, at = _extents(cut, suction, pressure, ends.items())
    got = _areas(_mesh(cut, extents), _FROM)
    want = [_counted(half_angle, base, suction, pressure, at, of) for of in (("halves", "suction") if base else ("halves",))]
    off = min(max(abs(got[key] - count[key]) for key in count) for count in want)
    assert off < 2.0e-7     # the grid's own step along a layer's edge


def test_a_slit_stays_empty_and_is_reported_bg285():
    """Equations: past the ends of two inner layers the outer ones stand apart until the section is two of them thick."""
    cut = _section(6.0, skin=0.008)
    extents, at = _extents(cut, [0.002, 0.006], [0.002, 0.006], {(_SUCTION, "L1"): 0.93, (_PRESSURE, "L1"): 0.93}.items())
    with capture_events() as events:
        mesh = _mesh(cut, extents)
    slits = [e.data for e in events if "slit" in e.message]
    lost = [e.data for e in events if "layer ends" in e.message]
    beta = np.radians(6.0)
    # the hollow is a trapezium between the inner layers' ends, which lean with the walls, and a point
    (x, y) = at[_SUCTION, "L1"]
    normal = np.array([-np.sin(beta), -np.cos(beta)])
    foot = np.array([x, y]) - ((1.0 - x) * np.sin(beta) - y * np.cos(beta)) * normal
    corner = foot + 0.002 * normal
    middle = foot + foot[1] / np.cos(beta) * normal
    tip = np.array([1.0 - 0.002 / np.sin(beta), 0.0])
    a, b = corner - tip, middle - tip
    assert len(slits) == 1
    assert slits[0]["area_m2"] == pytest.approx(abs(a[0] * b[1] - a[1] * b[0]), rel=1e-6)
    assert {(e["region"], e["layer"]) for e in lost} == {(h, q) for h in (_SUCTION, _PRESSURE) for q in ("L0", "L1")}
    areas = _areas(mesh)
    for e in lost:
        assert e["area_m2"] == pytest.approx(areas[e["region"], e["layer"]])
        assert e["lost_m2"] == pytest.approx(e["given_m2"] - e["area_m2"])


def test_the_sides_can_be_exchanged_bg285():
    """Numerics: the section is symmetric, so exchanging the two walls' layers exchanges their areas."""
    one, two = [0.002] * 4, [0.002] * 2
    cut = _section(12.0, 0.004, 0.008)
    a = _areas(_mesh(cut, _extents(cut, one, two)[0]))
    b = _areas(_mesh(cut, _extents(cut, two, one)[0]))
    other = {_SUCTION: _PRESSURE, _PRESSURE: _SUCTION}
    for (host, layer), area in a.items():
        assert area == pytest.approx(b[other[host], layer], abs=2.0e-7)


@pytest.mark.parametrize("move", [1e-9, 1e-7, 1e-6])
def test_a_small_change_of_a_layer_moves_the_areas_little_bg285(move):
    """Numerics: no refusal, and no area that jumps, where two interfaces nearly meet the same place."""
    cut = _section(6.0)
    still = _areas(_mesh(cut, _extents(cut, [0.002] * 3, [0.002] * 3)[0]))
    moved = _areas(_mesh(cut, _extents(cut, [0.002] * 3, [0.002, 0.002 + move, 0.002 - move])[0]))
    for key, area in still.items():
        assert moved[key] == pytest.approx(area, abs=move + 1e-12)


def test_a_layer_the_edge_leaves_no_room_for_is_an_error_bg285():
    """Equations: a layer from 6 mm down, given only where the two walls meet before 6 mm, is in no element."""
    cut = _section(6.0, skin=0.008)
    extents, _ = _extents(cut, [0.002, 0.004, 0.002], [0.002, 0.004, 0.002])
    # the runs end where the two mid-lines meet, 38 mm from the tip; half the section is 6 mm at 57 mm, and the layer starts at 50 mm
    runs = {run.name: np.asarray(run.points, float) for run in cut.shell_graph().loop}
    tail = [dataclasses.replace(e, t_range=(0.0, 0.02) if runs[e.host][0, 0] > runs[e.host][-1, 0] else (0.98, 1.0))
            if e.layer == "L2" else e for e in extents]
    with pytest.raises(ValueError, match="nowhere in the mesh"):
        _mesh(cut, tail)


def test_stacks_deeper_than_half_the_base_close_beside_it_bg285():
    """Code to code: a base two skins high under stacks half as deep again as the section's own skin."""
    cut = _section(6.0, 0.016, 0.008)
    extents, at = _extents(cut, [0.004] * 3, [0.004] * 3)
    got = _areas(_mesh(cut, extents), _FROM)
    want = [_counted(6.0, 0.016, [0.004] * 3, [0.004] * 3, at, of) for of in ("halves", "suction")]
    assert min(max(abs(got[key] - count[key]) for key in count) for count in want) < 4.0e-7


def test_the_area_check_holds_at_a_base_that_leans_back_bg285():
    """Equations: both sides run down to a base square to the chord, so it meets one side at less than a right angle.

    The skins' mid-lines meet 16 mm before the base. The check adds the outline's length past there on each side; it
    took that length off the side the base leans over, and refused the mesh.
    """
    cut = _section(2.0, base=0.003, skin=0.004, droop=14.0)
    stack = (0.0004, 0.0036)
    mesh = section_solid_mesh(cut, extents=_extents(cut, stack, stack)[0], element_size=0.03)
    assert mesh.min_jacobians().min() > 0.0
