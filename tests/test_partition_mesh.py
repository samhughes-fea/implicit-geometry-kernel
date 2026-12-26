"""The (t, z) partition mesher (decision 0015), the only shell mesher since 0.9.9."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.shell.fields import assign_sub_partitions
from implicit_geometry_kernel.mesh.shell.partition_mesh import PartitionMeshError, partition_mesh
from implicit_geometry_kernel.structure import SubPartition

H = 0.08


def _blade(layout="2D-F-LC-0R", **kw):
    foil = Airfoil.naca4("0018")
    stations = [
        Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3),
        Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(
        stations, layout, 0.004,
        spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3, **kw,
    )


BAND_HOST = "skin_suction_surface:trailing_edge"


@pytest.fixture(scope="module")
def meshes():
    geo = _blade()
    band = SubPartition("flange", BAND_HOST, (0.13, 0.41), 0.006, kind="bond_flange")
    return geo, partition_mesh(geo, h=H, sub_partitions=[band]), partition_mesh(geo, h=H / 2), band


def _area(mesh, surface):
    total = 0.0
    for e, s in zip(mesh.elements, mesh.surface):
        if s != surface:
            continue
        p = mesh.nodes[list(e)]
        if len(e) == 4:
            total += 0.5 * float(np.linalg.norm(np.cross(p[2] - p[0], p[3] - p[1])))
        else:
            total += 0.5 * float(np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0])))
    return total


def test_quads_on_skin_and_webs_triangles_on_the_tip(meshes):
    _geo, mesh, _fine, _band = meshes
    # the medial trailing edge's bond is a quad strip (decision 0030, R9.18)
    assert set(mesh.surface) == {"skin", "web", "tip_closure", "trailing_edge_bond"}
    for e, s, c in zip(mesh.elements, mesh.surface, mesh.constructor):
        if s in ("skin", "web", "trailing_edge_bond"):
            assert len(e) == 4 and c == "partition"
        else:
            assert len(e) == 3 and c in ("inherited", "interior")
    tip = [i for i, s in enumerate(mesh.surface) if s == "tip_closure"]
    assert {mesh.partition[i] for i in tip} == {"skin"}
    assert all(mesh.z0[i] == max(mesh.stations) for i in tip)


def test_nodes_are_shared_by_identity_not_coordinate(meshes):
    _geo, mesh, _fine, _band = meshes
    rounded = {tuple(np.round(p, 9)) for p in mesh.nodes}
    assert len(rounded) == len(mesh.nodes)
    used = {i for e in mesh.elements for i in e}
    assert used == set(range(len(mesh.nodes)))


def test_edges_are_conforming_with_junctions_at_web_feet(meshes):
    _geo, mesh, _fine, _band = meshes
    use = mesh.edge_use()
    assert set(use.values()) <= {1, 2, 3}
    z0 = min(mesh.stations)
    bond = {k for e, s in zip(mesh.elements, mesh.surface) if s == "trailing_edge_bond" for k in e}
    for (a, b), n in use.items():
        za, zb = mesh.nodes[a, 2], mesh.nodes[b, 2]
        if n == 1 and not {a, b} <= bond:  # the tip is closed: open edges only at the root and on the bond
            assert za == zb == z0
    spanwise_three = [(a, b) for (a, b), n in use.items() if n == 3 and mesh.nodes[a, 2] != mesh.nodes[b, 2]]
    # one line per web foot and one at the trailing-edge bond's root, every bay
    assert len(spanwise_three) == 5 * (len(mesh.stations) - 1)


def test_skin_sheet_is_consistently_oriented(meshes):
    _geo, mesh, _fine, _band = meshes
    directed: dict = {}
    for e, s in zip(mesh.elements, mesh.surface):
        if s != "skin":
            continue
        for a, b in zip(e, e[1:] + e[:1]):
            directed[(a, b)] = directed.get((a, b), 0) + 1
    assert max(directed.values()) == 1


def test_area_is_converged_at_h(meshes):
    """Halving h moves no surface's area by more than 1 % (it was checked against the ruled mesher before 0.9.9)."""
    _geo, mesh, fine, _band = meshes
    for surface in ("skin", "web", "tip_closure"):
        assert _area(mesh, surface) == pytest.approx(_area(fine, surface), rel=1e-2)  # R9.19: mesh at h vs h/2


def test_ribs_are_cells_on_the_station_nodes():
    geo = _blade(layout="2D-F-LC-2R")
    mesh = partition_mesh(geo, h=0.1)
    fine = partition_mesh(geo, h=0.05)
    ribs = [i for i, s in enumerate(mesh.surface) if s == "rib"]
    assert {mesh.partition[i] for i in ribs} == {m.name for m in geo.transverse}
    for m in geo.transverse:
        assert any(abs(z - m.z) < 1e-9 for z in mesh.stations)
    # Coarse h inscribes the rib outline in chords; halving h changes its area little.
    assert _area(mesh, "rib") == pytest.approx(_area(fine, "rib"), rel=2e-2)  # R9.19: mesh at h vs h/2
    # Each rib's boundary nodes are skin or web nodes of that station.
    for i in ribs:
        for k in mesh.elements[i]:
            if k < mesh.n_source:
                assert abs(mesh.nodes[k, 2] - mesh.z0[i]) < 1e-12
    assert len({tuple(np.round(p, 9)) for p in mesh.nodes}) == len(mesh.nodes)


def test_edges_across_partitions_are_at_most_h(meshes):
    _geo, mesh, _fine, _band = meshes
    for e, s in zip(mesh.elements, mesh.surface):
        if s not in ("skin", "web"):
            continue
        p = mesh.nodes[list(e)]
        assert float(np.linalg.norm(p[1] - p[0])) <= H * 1.001 or float(np.linalg.norm(p[3] - p[0])) <= H * 1.001


def test_band_edges_are_mesh_lines(meshes):
    geo, mesh, _fine, band = meshes
    out = assign_sub_partitions(mesh, geo, [band])
    assert (out.band == "flange").any()
    assert not out.straddles.any()
    assert out.thickness[out.band == "flange"] == pytest.approx(0.006)


def test_unknown_band_host_is_rejected():
    geo = _blade()
    with pytest.raises(ValueError, match="hosts"):
        partition_mesh(geo, h=0.2, zs=[0.0, 4.0], sub_partitions=[SubPartition("x", "nope", (0.1, 0.2), 0.01)])


def test_stringers_are_strips_from_their_foot_to_a_free_edge():
    """Branches mesh as webs with one foot (surface "stringer"); a partial-span one stops on its end stations."""
    from implicit_geometry_kernel import Stringer
    from implicit_geometry_kernel.mesh.shell import check_shell_mesh

    geo = _blade("2D-F-LC-2R", stringers=[Stringer("a", 0.6, 0.004, 0.02, extent=(1.0, 3.0)),
                                          Stringer("b", 0.75, 0.004, 0.015, side="suction")])
    mesh = partition_mesh(geo, h=0.25)
    assert check_shell_mesh(mesh) == []
    for name, (z0, z1) in {"a": (1.0, 3.0), "b": (0.0, 4.0)}.items():
        idx = [i for i, p in enumerate(mesh.partition) if p == name]
        assert idx and {mesh.surface[i] for i in idx} == {"stringer"}
        assert min(mesh.z0[i] for i in idx) == pytest.approx(z0)
        assert max(mesh.z1[i] for i in idx) == pytest.approx(z1)
    # Each stringer row starts on a skin node: its foot is a loop line.
    skin_nodes = {k for e, s in zip(mesh.elements, mesh.surface) if s == "skin" for k in e}
    for e, s in zip(mesh.elements, mesh.surface):
        if s == "stringer":
            assert len(set(e) & skin_nodes) == 2


def test_bad_size_is_rejected():
    with pytest.raises(ValueError):
        partition_mesh(_blade(), h=0.0)


def test_shell_mesh_method_switch():
    geo = _blade()
    mesh = shell_mesh(geo, h=0.2, zs=[0.0, 2.0, 4.0], method="partition")
    assert {c for c, s in zip(mesh.constructor, mesh.surface) if s in ("skin", "web")} == {"partition"}
    with pytest.raises(TypeError, match="h"):
        shell_mesh(geo, method="partition", zs=[0.0, 4.0])
    with pytest.raises(ValueError, match="method"):
        shell_mesh(geo, h=0.2, method="coons")
    auto = shell_mesh(geo, h=0.2, zs=[0.0, 2.0, 4.0], method="auto")
    assert {c for c, s in zip(auto.constructor, auto.surface) if s in ("skin", "web")} == {"partition"}
    with pytest.raises(ValueError, match="removed in 0.9.9"):
        shell_mesh(geo, h=0.2, method="ruled")


def test_the_partition_mesher_is_the_default_and_refusals_raise(monkeypatch):
    """Since 0.9.9 there is no fallback: a blade the partition mesher refuses raises."""
    import sys

    geo = _blade()
    default = shell_mesh(geo, h=0.2, zs=[0.0, 2.0, 4.0])
    assert {c for c, s in zip(default.constructor, default.surface) if s in ("skin", "web")} == {"partition"}
    assert default.digest() == shell_mesh(geo, h=0.2, zs=[0.0, 2.0, 4.0], method="partition").digest()
    pm = sys.modules["implicit_geometry_kernel.mesh.shell.partition_mesh"]

    def refuse(*_a, **_k):
        raise PartitionMeshError("refused for the test")

    monkeypatch.setattr(pm, "partition_mesh", refuse)
    for method in ("auto", "partition"):
        with pytest.raises(PartitionMeshError):
            shell_mesh(geo, h=0.2, zs=[0.0, 2.0, 4.0], method=method)


def test_skin_edges_follow_curvature_at_the_nose():
    """The sagitta rule (as the ruled mesher's region counts), graded along each run."""
    from implicit_geometry_kernel.blade.topology.sizing import window_kappa as _window_kappa
    from implicit_geometry_kernel.mesh.shell.partition_mesh import _edge_measure

    geo = _blade()
    h = 0.2
    mesh = partition_mesh(geo, h=h)
    nodes = np.asarray(mesh.nodes)
    root = [i for i, (e, s) in enumerate(zip(mesh.elements, mesh.surface))
            if s == "skin" and np.max(nodes[list(e), 2]) < mesh.stations[1] + 1e-9]
    lengths = {}
    for i in root:
        p = nodes[list(mesh.elements[i])]
        for a, b in zip(p, np.roll(p, -1, axis=0)):
            if abs(a[2] - b[2]) < 1e-9:  # chordwise edge on the root station
                lengths.setdefault(mesh.partition[i], []).append(float(np.linalg.norm(a - b)))
    le = min(min(v) for k, v in lengths.items() if "leading_edge" in k)
    te = max(max(v) for k, v in lengths.items() if "trailing_edge" in k)
    assert le < 0.5 * h  # the nose is refined
    assert te > 0.6 * h  # the flat aft skin keeps about h
    inside = {k for k, origin in enumerate(mesh.node_origin) if origin == "transition"}
    sheet = [i for i, s in enumerate(mesh.surface) if s in ("skin", "web")]
    changing = {mesh.bay[i] for i in sheet if inside & set(mesh.elements[i])}
    plain = [i for i in sheet if mesh.bay[i] not in changing]
    assert plain  # with the slack of (R9.28) this blade may have no count change at all
    assert float(np.max(mesh.element_quality["skew"][plain])) < 0.2  # nodes slide smoothly along the span
    assert float(np.min(mesh.element_quality["scaled_jacobian"][sheet])) >= 0.3  # and a count change stays well shaped
    # A kinked vertex does not read as curvature; a circle reads 1 / r.
    kink = np.array([[0.0, 0.0], [1.0, 0.0], [1.0 + 1e-4, 1e-2], [2.0, 1e-2]])
    assert float(np.max(_window_kappa(kink, 0.02))) < 1.0 / 0.02
    a = np.linspace(0.0, np.pi, 400)
    circle = 0.05 * np.column_stack([np.cos(a), np.sin(a)])
    assert float(np.median(_window_kappa(circle, 0.02))) == pytest.approx(20.0, rel=1e-2)  # R9.15: windowed curvature
    tt, w = _edge_measure(np.column_stack([np.linspace(0, 1, 11), np.zeros(11)]), 0.25, chord=1.0)
    assert w[-1] == pytest.approx(4.0)  # flat: uniform at h


@pytest.mark.parametrize("layout", ["3D-F-PA-10R", "2D-F-PA-10R"])
def test_reversed_loop_partitions_mesh_and_web_normals_face_the_te(layout):
    """Three-web layouts store a skin partition against the loop direction; the mesher walks it reversed."""
    from implicit_geometry_kernel.mesh.shell import check_shell_mesh
    from implicit_geometry_kernel.mesh.shell.spanwise import _le_te_points

    geo = _blade(layout)
    mesh = partition_mesh(geo, h=0.25)
    assert check_shell_mesh(mesh) == []
    nodes = np.asarray(mesh.nodes)
    _le, te, _c = _le_te_points(geo, mesh.stations)
    for i, (e, s) in enumerate(zip(mesh.elements, mesh.surface)):
        if s != "web":
            continue
        p = nodes[list(e)]
        normal = np.cross(p[1] - p[0], p[2] - p[1])
        j = int(np.argmin(np.abs(np.asarray(mesh.stations) - p[:, 2].mean())))
        assert float(normal[:2] @ (te[j][:2] - p.mean(axis=0)[:2])) > 0.0


# End stations measured with the intercept probe padded by the thickness (SG-038); the
# chord-padded probe missed the last shallow cavities and ended the webs at 1.937 / 3.051.
@pytest.mark.parametrize("layout, web, z_end", [("5D-F-LE-0R", "shear_web_4", 1.9457), ("3D-F-LE-10R", "shear_web_2", 3.0583)])
def test_a_web_that_ends_mid_span_keeps_the_loop_lines_and_reaches_its_end_station(layout, web, z_end):
    """Leading-edge layouts lose their aft web inside the span (and the cap edge moves to the next web).

    The loop keeps one mesh line per web foot at every station, so every
    station has the same number of loop nodes; the ended web's strip runs to
    its end station, and the skin there is labelled from the bay's lower station.
    """
    from implicit_geometry_kernel.mesh.shell import check_shell_mesh

    geo = _blade(layout)
    mesh = partition_mesh(geo, h=0.25)
    assert check_shell_mesh(mesh) == []
    zs = np.asarray(mesh.stations)
    j_end = int(np.argmin(np.abs(zs - z_end)))
    assert abs(zs[j_end] - z_end) < 1e-3
    assert web not in {w.name for w in geo.section_at(float(zs[j_end])).shell_graph().webs}
    ended = [i for i, p in enumerate(mesh.partition) if p == web]
    assert ended and max(mesh.z1[i] for i in ended) == pytest.approx(zs[j_end])
    # The loop's column count follows its width (decision 0052), by two at a time: quads only.
    _assert_counts_change_in_quads(mesh)


def _assert_counts_change_in_quads(mesh):
    """Counts change in quads (R9 section 3.5).

    A skin triangle is only where two mesh lines meet (the strict check
    places it); without one the loop's node count keeps one parity along the
    span, and each meeting changes it by the strip that ends there.
    """
    from implicit_geometry_kernel.mesh.shell import check_shell_mesh

    meetings = [e for e, s in zip(mesh.elements, mesh.surface) if s == "skin" and len(e) != 4]
    assert all(len(e) == 3 for e in meetings)
    assert not [p for p in check_shell_mesh(mesh) if "triangle" in p]
    stations = {round(float(z), 9) for z in mesh.stations}
    per_station: dict = {}
    for e, s in zip(mesh.elements, mesh.surface):
        if s == "skin":
            for k in e:
                z = round(float(mesh.nodes[k][2]), 9)
                assert (z in stations) == (mesh.node_origin[k] == "station")
                if z in stations:
                    per_station.setdefault(z, set()).add(k)
    assert meetings or len({len(v) % 2 for v in per_station.values()}) == 1


def _tapered(layout):
    foil = Airfoil.naca4("2421")
    stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(6.0, 0.35, foil, twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, layout, 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004, pitch_axis=0.3)


@pytest.mark.parametrize("layout", ["3B-F-PA-4R", "4B-F-PA-4R", "4C-F-LE-4R", "2C-F-PA-4R"])
def test_skin_partitions_that_come_and_go_ride_held_lines(layout):
    """Decision 0018: caps and skin bays that appear, vanish or renumber along the span keep their lines; counts change in quads."""
    from implicit_geometry_kernel.mesh.shell import check_shell_mesh

    geo = _tapered(layout)
    chains = {tuple(r.name for r in geo.section_at(z).shell_graph().loop) for z in (0.0, 2.0, 4.0, 6.0)}
    assert len(chains) > 1  # the loop's partitions really change along this blade
    mesh = partition_mesh(geo, h=0.25)
    assert check_shell_mesh(mesh) == []
    _assert_counts_change_in_quads(mesh)


def test_band_edges_a_hair_apart_that_cross_along_the_span_are_one_line():
    """Two bands whose edges trade places by a hair along the span mesh as one line.

    A file that places each layer by its own arc measure lands edges drawn on one
    feature a fraction of a millimetre either side of it; as two lines they would
    cross, which the mesher cannot do.
    """
    from implicit_geometry_kernel.mesh import assign_layer_extents
    from implicit_geometry_kernel.structure import LayerExtent
    from implicit_geometry_kernel.structure.laws import TableLaw

    geo = _blade()
    z = [0.0, 4.0]
    a = LayerExtent("a", BAND_HOST, (0.2, TableLaw(z, [0.4000, 0.4004])), 0.002, (0.0, 4.0), position=0.0, layer="a")
    b = LayerExtent("b", BAND_HOST, (TableLaw(z, [0.4004, 0.4000]), 0.7), 0.002, (0.0, 4.0), position=1.0, layer="b")
    mesh = partition_mesh(geo, h=H, sub_partitions=[a, b])
    covered = assign_layer_extents(mesh, geo, [a, b]).covered
    assert covered.any()


def test_close_lines_merge_only_when_close_wherever_both_are_there():
    from implicit_geometry_kernel.mesh.shell.partition_mesh import _merge_close_lines

    foot, foot2 = ("junction", "web", 0), ("junction", "web2", 0)
    near, far = ("band", "near", 0), ("band", "far", 1)
    real = [
        {foot: 0.30, near: 0.3001, far: 0.31, foot2: 0.3002},
        {foot: 0.30, near: 0.2999, far: 0.40},
    ]
    merged, alias = _merge_close_lines(real, [0.001, 0.001])
    assert alias == {near: foot}  # far strays; two feet never merge
    assert merged[0] == {foot: 0.30, far: 0.31, foot2: 0.3002}
    assert merged[1] == {foot: 0.30, far: 0.40}


def test_a_hint_places_a_held_line():
    from implicit_geometry_kernel.mesh.shell.partition_mesh import _hold_absent

    a, b, edge = ("junction", "a", 0), ("junction", "b", 0), ("band", "e", 0)
    real = [{a: 0.1, b: 0.5}, {a: 0.1, b: 0.5, edge: 0.4}]
    assert _hold_absent(real)[0][edge] == pytest.approx(0.4)
    assert _hold_absent(real, [{edge: 0.11}, {}])[0][edge] == pytest.approx(0.11)


def test_a_held_web_foot_stays_on_its_side_of_the_boundaries_keyed_to_it():
    """BG-133: a boundary before a web's held foot stays before it where the web starts."""
    from implicit_geometry_kernel.mesh.shell.partition_mesh import _hold_absent, _hold_among_feet
    foot = ("junction", "web", 1)
    pair = (("skin", "cap"), None)
    before, after, far = ("partition_boundary", pair, 0), ("partition_boundary", (pair[0], foot), 0), ("band", "far", 0)
    # Row 0 has no web: its foot is held at 0.30, and the cap edge at 0.27 is keyed as
    # before it. At row 1 the web is there and the cap edge is past its foot.
    foot_lines = [{foot: 0.30}, {foot: 0.30}]
    real = [{before: 0.27, far: 0.50}, {foot: 0.30, after: 0.32, far: 0.60}]
    lines = _hold_among_feet(real, foot_lines)
    for at in lines:
        assert at[before] < at[foot] < at[after] < at[far]
    assert lines[0][foot] == 0.30
    # Held anew among all the lines, the boundary crossed the foot it is keyed before.
    assert _hold_absent(real)[1][before] > 0.30


def test_a_band_edge_that_runs_onto_another_zips_with_triangles():
    """BG-097: two edges that part at the root and meet further out share a node there.

    A foam panel ending where a gelcoat strip begins: apart inboard, one line from
    mid-span. The segment between them shrinks to nothing; the bays it shrinks in
    are triangles, and the elements still close the loop.
    """
    from implicit_geometry_kernel.structure import LayerExtent
    from implicit_geometry_kernel.structure.laws import TableLaw

    geo = _blade()
    z = [0.0, 2.0, 4.0]
    a = LayerExtent("a", BAND_HOST, (0.2, TableLaw(z, [0.40, 0.45, 0.45])), 0.002, (0.0, 4.0), position=0.0, layer="a")
    b = LayerExtent("b", BAND_HOST, (TableLaw(z, [0.50, 0.45, 0.45]), 0.7), 0.002, (0.0, 4.0), position=1.0, layer="b")
    mesh = partition_mesh(geo, h=H, sub_partitions=[a, b])
    sizes = {len(e) for e, s in zip(mesh.elements, mesh.surface) if s == "skin"}
    assert sizes == {3, 4}
    assert _area(mesh, "skin") == pytest.approx(_area(partition_mesh(geo, h=H), "skin"), rel=1e-4)  # R9.12: sub-partition lines
