"""BG-240: an element is measured on the layout it stands on, level by level across its bay (R9.42)."""

from dataclasses import dataclass

import numpy as np
import pytest
from scipy.integrate import trapezoid

from implicit_geometry_kernel.blade.hosts import region_of
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.fields import assign_layer_extents
from implicit_geometry_kernel.mesh.shell.partition_mesh import shell_graph_at
from implicit_geometry_kernel.mesh.shell.partition_shares import _Bays, _overlap
from implicit_geometry_kernel.structure import LayerExtent
from tests.test_shell_topology import _09_geo


def test_two_trapezoids_share_the_area_between_their_straight_edges():
    square = (0.0, 1.0, 0.0, 1.0)
    assert _overlap(square, (0.25, 2.0, 0.25, 2.0)) == pytest.approx(0.75, abs=1e-12)
    assert _overlap(square, (2.0, 3.0, 2.0, 3.0)) == 0.0
    # a strip whose edge crosses the element from one corner to the other holds half of it
    assert _overlap(square, (0.0, 5.0, 1.0, 5.0)) == pytest.approx(0.5, abs=1e-12)
    # an element that narrows to a point (a triangle) on a strip that holds its left half
    assert _overlap((0.0, 1.0, 0.5, 0.5), (-1.0, 0.5, -1.0, 0.5)) == pytest.approx(0.25, abs=1e-12)


@pytest.fixture(scope="module")
def blade():
    """A gallery blade whose third web drops out along the span, so its caps are laid anew inside a bay."""
    return _09_geo("3C-F-LE-0R")


@pytest.fixture(scope="module")
def mesh(blade):
    return shell_mesh(blade, h=0.12)


@pytest.fixture(scope="module")
def jump():
    """A gallery blade whose caps jump in width between the last two rows, and its mesh."""
    blade = _09_geo("4D-CN-LE-0R")
    return blade, shell_mesh(blade, h=0.4)


def _cap_width(blade, z):
    return sum(float(np.linalg.norm(np.diff(np.asarray(r.points, float)[:, :2], axis=0), axis=1).sum())
               for r in shell_graph_at(blade, float(z)).loop if r.name.startswith("spar_cap"))


def _bay_cap(blade, mesh, rows, b):
    """Cap area of bay ``b``: what the elements carry, and what 64 sections through the bay have."""
    z0, z1 = rows[b], rows[b + 1]
    levels = z0 + (np.arange(64) + 0.5) / 64.0 * (z1 - z0)
    area = _areas(mesh)
    carried = sum(area[i] * s for i, shares in enumerate(mesh.partition_shares) if mesh.surface[i] == "skin"
                  and mesh.bay[i] == b for name, s in shares if name.startswith("spar_cap"))
    return carried, float(np.mean([_cap_width(blade, z) for z in levels])) * (z1 - z0)


def _areas(mesh):
    nodes = np.asarray(mesh.nodes, float)
    out = np.zeros(len(mesh.elements))
    for i, conn in enumerate(mesh.elements):
        p = nodes[list(conn)]
        c = p.mean(axis=0)
        out[i] = sum(0.5 * np.linalg.norm(np.cross(p[k] - c, p[(k + 1) % len(p)] - c)) for k in range(len(p)))
    return out


def test_the_caps_keep_their_area_in_a_bay_where_the_layout_changes(blade, mesh):
    rows = np.asarray(sorted(set(mesh.stations)), float)
    names = [frozenset(r.name for r in shell_graph_at(blade, float(z)).loop) for z in rows]
    # the bays whose two rows do not have the same partitions: the third web's caps end about 7 m, the
    # second's about 9.6 m
    changing = [b for b in range(len(rows) - 1)
                if (6.5 < rows[b] < 7.5 or 9.5 < rows[b] < 9.7) and names[b] != names[b + 1]]
    assert changing
    area = _areas(mesh)
    narrowing = 0.0
    for b in changing:
        z0, z1 = rows[b], rows[b + 1]
        narrowing = max(narrowing, _cap_width(blade, z0 + 1e-6) - _cap_width(blade, z1 - 1e-6))
        # many more levels than the mesh uses: a cap that ends inside the bay is a jump in the width,
        # which eight levels place only to within an eighth of the bay
        levels = z0 + (np.arange(64) + 0.5) / 64.0 * (z1 - z0)
        true = float(np.mean([_cap_width(blade, z) for z in levels])) * (z1 - z0)
        carried = sum(area[i] * s for i, shares in enumerate(mesh.partition_shares) if mesh.surface[i] == "skin"
                      and mesh.bay[i] == b for name, s in shares if name.startswith("spar_cap"))
        # the elements were wholly their root row's partition, twice the cap in the bay at 9.6 m;
        # flat elements on the curved skin and eight levels to the bay leave under 2 % (R9 Section 3.23)
        assert carried == pytest.approx(true, rel=0.02), (z0, z1)  # R9.23
    assert narrowing > 0.05  # the caps do narrow across one of them


def test_every_layer_keeps_its_area_in_a_bay_where_the_layout_changes(blade):
    """Layers on every host of the skin loop, caps and panels, against 65 sections through the bay (a numerics check).

    A panel beside a cap can keep its name where a web ends, but not its edges, and t on it jumps: read with
    the edges on the bay's rows, a layer over a whole side was 20 % of the bay's skin area off. The bound
    is for flat elements on the curved skin.
    """
    mesh = shell_mesh(blade, h=0.4)
    rows = np.asarray(sorted(set(mesh.stations)), float)

    def runs(z):
        return {r.name: float(np.linalg.norm(np.diff(np.asarray(r.points, float)[:, :2], axis=0), axis=1).sum())
                for r in shell_graph_at(blade, float(z)).loop}

    (bay,) = [b for b in range(len(rows) - 1) if 6.5 < rows[b] < 7.0 and set(runs(rows[b])) != set(runs(rows[b + 1]))]
    cuts = np.linspace(rows[bay] + 1e-6, rows[bay + 1] - 1e-6, 65)
    widths = [runs(z) for z in cuts]
    hosts = sorted({n for w in widths for name in w for n in (name, region_of(name))})
    extents = [LayerExtent(f"{host} {window}", host, window, 0.002, mesh_lines="span")
               for host in hosts for window in ((0.0, 1.0), (0.0, 0.25), (0.25, 0.75))]
    got = assign_layer_extents(mesh, blade, extents)
    area = _areas(mesh)
    inside = [i for i in range(len(area)) if mesh.surface[i] == "skin" and mesh.bay[i] == bay]
    for e in extents:
        on_host = [sum(w for name, w in row.items() if e.host in (name, region_of(name))) for row in widths]
        true = (e.t_range[1] - e.t_range[0]) * float(trapezoid(on_host, cuts))
        carried = sum(area[i] * got.layer_shares[i][got.layers[i].index(e.layer)] for i in inside if e.layer in got.layers[i])
        assert carried == pytest.approx(true, abs=float(area[inside].sum()) * 0.005), e.name


def test_the_caps_keep_their_area_where_the_layout_changes_just_beside_a_row():
    """Both rows of a bay can have the same partitions and the sections between them others (BG-281, a numerics check).

    On this layout the two panels at the nose are gone from 2 mm before a row and back on it, so the caps
    meet at the nose there. Measured on the bay's rows alone the elements carried 44 % too little cap.
    """
    blade = _09_geo("2D-F-PA-0R")
    mesh = shell_mesh(blade, h=0.2)
    rows = np.asarray(sorted(set(mesh.stations)), float)

    def names(z):
        return {r.name for r in shell_graph_at(blade, float(z)).loop}

    beside = [b for b in range(len(rows) - 1) if names(rows[b]) == names(rows[b + 1])
              and not names(rows[b]) == names(rows[b] + 1e-6) == names(rows[b + 1] - 1e-6)]
    assert beside
    for b in beside:
        carried, true = _bay_cap(blade, mesh, rows, b)
        assert carried == pytest.approx(true, rel=0.02), rows[b]  # R9.23, flat elements on the curved skin


def test_the_caps_keep_their_area_where_their_width_jumps_on_a_row():
    """Partitions of the same names can have other widths on a row than just before it (BG-281, a numerics check).

    A web of this layout ends on a row near the tip, and with it a cap 0.38 m wide becomes one of 0.045 m.
    Measured on the bay's rows alone the elements before the row carried 34 % too little cap.
    """
    blade = _09_geo("2D-CN-LE-0R")
    mesh = shell_mesh(blade, h=0.2)
    rows = np.asarray(sorted(set(mesh.stations)), float)
    jumps = [b for b in range(len(rows) - 1)
             if abs(_cap_width(blade, rows[b + 1]) - _cap_width(blade, rows[b + 1] - 1e-6)) > 0.1]
    assert jumps
    for b in jumps:
        carried, true = _bay_cap(blade, mesh, rows, b)
        assert carried == pytest.approx(true, rel=0.02), rows[b]  # R9.23, flat elements on the curved skin


def test_the_caps_keep_their_area_where_their_width_jumps_between_two_rows(jump):
    """A jump further from a row than just inside it is seen half-way along the bay (BG-281, a numerics check).

    The caps of this layout are 0.22 m wide up to a little before the tip and 0.04 m on it. Read at its rows
    the last bay carried 42 % too little cap.
    """
    blade, mesh = jump
    rows = np.asarray(sorted(set(mesh.stations)), float)
    b = len(rows) - 2
    ends = [_cap_width(blade, z) for z in (rows[b], 0.5 * (rows[b] + rows[b + 1]), rows[b + 1])]
    assert abs(ends[1] - 0.5 * (ends[0] + ends[2])) > 0.1
    carried, true = _bay_cap(blade, mesh, rows, b)
    assert carried == pytest.approx(true, rel=0.02)  # R9.23, flat elements on the curved skin


def test_an_element_of_a_changing_bay_stays_on_its_own_side_of_the_section(jump):
    """Where the section is thin the nearest wall can be the other side's (BG-304).

    A point of a straight edge lies inside a curved skin. Here it lies past half-way to the other skin, at the
    thin end of a panel, and its place is still on the skin whose way round the loop it is given (equations).
    In the mesh no element of a trailing-edge panel has a share of the panel across the section (numerics).
    """
    blade, mesh = jump
    bays = _Bays(mesh, blade)
    z = float(mesh.stations[-2])
    runs, spans = bays.cut(z)[2], bays.cut(z)[0]
    here, across = (np.asarray(runs[f"skin_{side}_surface:trailing_edge"].points, float)[:, :2]
                    for side in ("suction", "pressure"))
    k = int(np.argmin([np.linalg.norm(across - p, axis=1).min() for p in here[1:-1]])) + 1
    along, facing = here[k + 1] - here[k - 1], across[np.argmin(np.linalg.norm(across - here[k], axis=1))]
    point = here[k] + 0.6 * (facing - here[k])

    def on(name, arc):
        return spans[name][0] <= arc <= spans[name][1]

    assert on("skin_pressure_surface:trailing_edge", bays.arc(z, point))
    assert on("skin_suction_surface:trailing_edge", bays.arc(z, point, along))

    nodes, arcs = np.asarray(mesh.nodes, float), np.asarray(mesh.node_arc, float)
    seen = 0
    for i, conn in enumerate(mesh.elements):
        b = int(mesh.bay[i])
        if mesh.surface[i] != "skin" or not mesh.partition[i].endswith(":trailing_edge") or not bays.changes(b):
            continue
        shares = bays.shares(b, nodes[list(conn)], arcs[list(conn)])
        other = "pressure" if "suction" in mesh.partition[i] else "suction"
        assert shares.get(f"skin_{other}_surface:trailing_edge", 0.0) < 1e-9, i
        seen += 1
    assert seen > 10


def test_the_elements_of_a_count_change_have_their_share_of_a_cap():
    """An element with a node between two rows is measured where the bay has one layout too (BG-281, numerics).

    In one bay near this tip such elements hold half of the caps. They counted wholly as the panels
    beside them.
    """
    blade = _09_geo("3D-CN-LE-0R")
    mesh = shell_mesh(blade, h=0.4)
    rows = np.asarray(sorted(set(mesh.stations)), float)
    nodes = np.asarray(mesh.nodes, float)
    shared = [i for i, conn in enumerate(mesh.elements) if mesh.surface[i] == "skin"
              and len({round(float(nodes[n][2]), 9) for n in conn}) > 2
              and mesh.partition[i].startswith("skin")
              and any(name.startswith("spar_cap") and share > 0.05 for name, share in mesh.partition_shares[i])]
    assert shared
    for b in {int(mesh.bay[i]) for i in shared}:
        carried, true = _bay_cap(blade, mesh, rows, b)
        assert carried == pytest.approx(true, rel=0.02), rows[b]  # R9.23, flat elements on the curved skin


def test_a_share_of_the_closure_does_not_drop_the_other_shares(monkeypatch):
    """Only a wall that cannot be stacked is left out, and its share goes to the element's own partition (BG-282)."""
    from importlib import import_module
    from types import SimpleNamespace

    module = import_module("implicit_geometry_kernel.mesh.shell.partition_shares")

    def run(name, layers, thicknesses):
        return SimpleNamespace(name=name, thickness=sum(thicknesses), eccentricity_m=0.0, layers=layers,
                               layer_thicknesses_m=thicknesses)

    loop = [run("panel", ("skin",), (0.002,)), run("cap", ("skin", "cap"), (0.002, 0.01)),
            run("closure", ("skin_a", "skin_b"), (0.004,))]
    monkeypatch.setattr(module, "shell_graph_at", lambda _geo, _z: SimpleNamespace(loop=loop))
    monkeypatch.setattr(module, "_Bays", lambda _mesh, _geo: None)
    shares = ((("panel", 0.68), ("cap", 0.28), ("closure", 0.04)), (("closure", 0.9), ("panel", 0.1)))
    monkeypatch.setattr(module, "partition_shares", lambda _mesh, _geo, _bays: shares)

    @dataclass(frozen=True)
    class Mesh:
        partition: tuple = ("panel", "closure")
        thickness: tuple = (0.002, 0.004)
        eccentricity: tuple = (0.0, 0.0)
        layers: tuple = (("skin",), ("skin_a", "skin_b"))
        layer_thicknesses: tuple = ((0.002,), (0.004,))
        z0: tuple = (0.0, 0.0)
        partition_shares: tuple = ()

    got = module.with_shared_walls(Mesh(), None)
    assert dict(got.partition_shares[0]) == pytest.approx({"panel": 0.72, "cap": 0.28}, abs=1e-12)
    assert got.thickness[0] == pytest.approx(0.72 * 0.002 + 0.28 * 0.012, abs=1e-15)
    assert got.partition_shares[1] == (("closure", 1.0),) and got.thickness[1] == 0.004
