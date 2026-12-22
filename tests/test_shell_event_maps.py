"""Boundary counts, physical ownership and inverse surface maps in the BG-127 experiment."""

import importlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def trial(monkeypatch):
    examples = Path(__file__).resolve().parents[1] / "examples"
    monkeypatch.syspath_prepend(str(examples))
    monkeypatch.syspath_prepend(str(examples / "blade" / "09_blade_concepts"))
    return importlib.import_module("trial_event_maps")


def test_even_boundary_and_shared_opposite_counts(trial):
    from _shared.shell_event_chart import Graph, TrialBlocked
    from _shared.shell_event_layout import allocation

    boundary = [(0.0, 0.0), (0.0, 0.5), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)]
    graph = Graph([list(range(1, 6))], list(zip(boundary, boundary[1:] + boundary[:1])), {}, [("closure", "")])
    section = lambda z: SimpleNamespace(point=lambda q: np.array([q, 0.0, z]))
    with pytest.raises(TrialBlocked, match="integer counts"):
        allocation(graph, section)
    counts, regular, _ = allocation(graph, section, transition=0)
    assert not regular
    np.testing.assert_array_equal(counts, np.ones(5))


def test_concave_transition_preserves_each_oriented_exterior_edge(trial):
    from _shared.shell_event_layout import fill_polygon
    from _shared.shell_event_quality import outline

    points = list(np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.5, 0.5], [0.0, 1.0]]))
    poly = list(range(len(points)))

    def xy(ids):
        return np.array([points[i] for i in ids])

    def insert(p):
        points.append(p)
        return len(points) - 1

    cells = fill_polygon(poly, xy, insert)
    assert all(len(c) == 4 for c in cells)
    assert outline(cells) == outline([poly])


def test_unequal_opposite_counts_can_end_inside_even_transition(trial):
    from _shared.shell_event_chart import Graph
    from _shared.shell_event_layout import allocation

    points = [(0.0, 0.0), (0.0, 0.25), (0.0, 0.75), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)]
    graph = Graph([list(range(1, 7))], list(zip(points, points[1:] + points[:1])), {}, [("skin", "")])
    section = lambda z: SimpleNamespace(point=lambda q: np.array([q, 0.0, z]))
    counts, regular, report = allocation(graph, section)
    assert not regular and report["reblocked_faces"] == [0]
    np.testing.assert_array_equal(counts, np.ones(6))


def test_harmonic_rectangle_keeps_interior_and_finds_physical_modulus(trial):
    from _shared.shell_event_layout import harmonic_positions
    from _shared.surface_harmonic import grid_modulus

    points = {j * 3 + k: np.array([j / 2, k / 2]) for j in range(3) for k in range(3)}
    lift = lambda p: np.array([p[1], 0.0, 2 * p[0]])
    grid = np.array([[lift(points[3 * j + k]) for k in range(3)] for j in range(3)])
    np.testing.assert_allclose(grid_modulus(grid), [2, 2], rtol=1e-10)
    cells = [(i, i + 3, i + 4, i + 1) for i in (0, 1, 3, 4)]
    moved = harmonic_positions(points, cells, [0, 3, 6, 7, 8, 5, 2, 1], lambda p: p, lift)
    assert set(moved) == {4}
    np.testing.assert_allclose(moved[4], points[4], atol=1e-12)


def test_coplanar_overlap_and_shared_edge_are_distinguished(trial):
    from _shared.shell_event_quality import crossings

    p = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.2, 0.2, 0.0],
            [0.6, 0.2, 0.0],
            [0.2, 0.6, 0.0],
        ]
    )
    assert crossings(p, [(0, 1, 2), (1, 3, 2)], 1) == []
    assert crossings(p, [(0, 1, 2), (4, 5, 6)], 1) == [(0, 1)]


def test_interruption_is_bound_to_each_mesh_even_with_two_closed_end_rows(trial):
    grid = {
        "observations": [
            {
                "kind": "physical_te",
                "feature": "interrupted",
                "change": change,
                "z": z,
                "bracket": [z - 0.001, z],
            }
            for z, change in ((0.24, "gained"), (0.26, "lost"))
        ]
    }
    for rows, expected in (([0.0, 0.5, 1.0], (0, 1)), ([0.0, 0.25, 0.5, 1.0], (0, 2))):
        (window,) = trial.distinct_windows(SimpleNamespace(stations=rows), grid)
        assert (window["first"], window["last"]) == expected


def test_real_closure_has_finite_width_on_both_sides_of_interruption(trial):
    from _shared.shell_event_chart import Section

    geo = trial.build_fixture("5D-F-PA-10R", "gallery")
    widths = []
    for z in (1.887273081, 1.890000000, 1.893819076):
        cut = Section(geo.section_at(z), "shear_web_4")
        widths.append(sum((b - a) * cut.width for a, b, _, name in cut.bands if name == trial.CLOSURE_NAME))
    assert widths[0] == pytest.approx(0.0134, abs=0.0001)
    assert widths[1] == 0
    assert widths[2] == pytest.approx(0.0133, abs=0.0001)


@pytest.mark.parametrize("side", [0, 1])
def test_web_foot_contact_uses_physical_owner_and_actual_host_edge(trial, side):
    from _shared.shell_web_contact import contacts

    other = ("skin", "")

    def cut(z, owner):
        owners = [other, other]
        owners[side] = owner
        return SimpleNamespace(z=z, bands=[(0, 0.5, owners[0], ""), (0.5, 1, owners[1], "")])

    left = cut(0.49999, ("cap", ""))
    right = cut(0.50001, ("closure", ""))
    slabs = [([0, 0.5], [left, left]), ([0.5, 1], [right, right])]
    uv = {0: (0, 0), 1: (1, 0), 2: (1, 1), 3: (0, 1)}
    exterior = [(0, 1), (1, 2), (2, 3), (3, 0)]
    section = lambda z: SimpleNamespace(point=lambda q: np.array([1, q, z]))
    (contact,) = contacts(slabs, exterior, uv, section, 4)
    assert contact.edge == ((2, 3) if side else (0, 1))
    assert contact.bracket == (left.z, right.z)
    np.testing.assert_allclose(contact.xyz, [1, side, 0.5])
    uv[4] = contact.uv
    from _shared.shell_patch_audit import edges

    assert not contacts(slabs, list(edges(contact.split([0, 1, 2, 3]))), uv, section, 5)
    unchanged = cut(right.z, ("cap", ""))
    assert not contacts([slabs[0], ([0.5, 1], [unchanged, unchanged])], exterior, uv, section, 5)


def test_three_sheet_split_uses_one_node_and_preserves_each_oriented_boundary(trial):
    from _shared.shell_event_quality import outline
    from _shared.shell_web_contact import Contact, incident_faces, split_attached_face

    mesh = SimpleNamespace(
        nodes=np.array(
            [[0, 0, 0], [0, 0, 1], [1, 0, 1], [1, 0, 0], [-1, 0, 0], [-1, 0, 1], [0, 1, 0], [0, 1, 1]], float
        ),
        elements=[(0, 1, 2, 3), (1, 0, 4, 5), (1, 0, 6, 7)],
        surface=["skin", "skin", "web"],
        partition=["cap", "skin", "web"],
        thickness=[0.01] * 3,
    )
    contact = Contact((0, 1), 8, (0.3, 0), np.array([0, 0, 0.3]), (), (0.29, 0.31))
    star, attached = incident_faces(mesh, [0], contact, "web")
    assert star == [0, 1, 2] and attached == [1, 2]
    for i in star:
        cells = split_attached_face(mesh, i, contact)
        assert sorted(map(len, cells)) == [3, 4]
        assert outline(cells) == outline([contact.split(mesh.elements[i])])


def test_5d_between_station_contact_is_a_finite_cap_handoff(trial):
    from _shared.shell_event_chart import Section
    from _shared.shell_web_contact import contacts

    geo = trial.build_fixture("5D-F-PA-10R", "gallery")
    section = lambda z: Section(geo.section_at(z), "shear_web_4")
    lo, hi = 1.9775182366201376, 1.9775193850403276
    z = (lo + hi) / 2
    left, right = section(lo), section(hi)
    slabs = [([1.96, z], [left, left]), ([z, 2], [right, right])]
    (c,) = contacts(slabs, [(7, 9)], {7: (1.962410769, 0), 9: (2.000042202, 0)}, section, 10)
    assert c.edge == (7, 9)
    assert c.uv == pytest.approx((1.977519, 0), abs=1e-6)
    assert c.owners[0][0] == "spar_cap_pressure_surface" and c.owners[1][0] == trial.CLOSURE_NAME
    assert left.bands[0][1] * left.width > 0.001


def test_interior_nodes_cannot_reuse_a_new_shared_contact_id(trial):
    from _shared.shell_event_chart import Graph
    from _shared.shell_event_layout import assemble_layout
    from _shared.shell_patch_audit import edges

    ring = [(0, 0), (0, 0.5), (0, 1), (0.5, 1), (1, 1), (1, 0.5), (1, 0), (0.5, 0)]
    graph = Graph([list(range(1, 9))], list(edges(ring)), {p: i for i, p in enumerate(ring)}, [("cap", "")])
    # Seven original nodes and a contact allocated on the exterior before embedding.
    mesh = SimpleNamespace(nodes=np.zeros((7, 3)))
    section = lambda z: SimpleNamespace(width=1, point=lambda q: np.array([q, 0, z]))
    control, harmonic, groups, _ = assemble_layout(graph, section, [1] * 8, {0: [[1, 2], [3, 4], [5, 6], [7, 8]]}, mesh)
    assert len(groups[0]) == 4
    assert len(control) == 9
    for placement in (control, harmonic):
        np.testing.assert_allclose(placement[7], ring[7])
        np.testing.assert_allclose(placement[8], [0.5, 0.5])
