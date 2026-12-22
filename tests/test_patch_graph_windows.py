"""The Example 09 patch audit must follow topology events on any planform."""

import importlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def audit(monkeypatch):
    examples = Path(__file__).resolve().parents[1] / "examples" / "blade" / "09_blade_concepts"
    monkeypatch.syspath_prepend(str(examples))
    return importlib.import_module("investigate_patch_graph")


@pytest.mark.parametrize(("scale", "offset"), [(1., 0.), (7., 13.)])
def test_window_selection_follows_the_realised_rows(audit, scale, offset):
    rows = offset + scale * np.arange(13)
    grid = {"constraints": [{"z": rows[5], "bracket": None}],
            "observations": [{"z": rows[8] + 0.5 * scale, "bracket": (rows[8] + 0.4 * scale, rows[8] + 0.5 * scale)}],
            "unresolved_brackets_m": [(rows[2] + 0.1 * scale, rows[3] + 0.2 * scale)]}
    windows = audit.event_windows(rows, grid, 1)
    starts = {list(rows).index(z) for z, width in windows if width == 1}
    # Both bays incident to the exact event, both crossed by the unresolved
    # bracket, the off-row observation, the ends and an event-free control.
    event_bays = {0, 2, 3, 4, 5, 8, 11}
    assert event_bays <= starts
    assert len(starts - event_bays) == 1
    assert audit.event_windows(rows[:2], {"constraints": [], "observations": [], "unresolved_brackets_m": []}, 3) == [
        (rows[0], 1)
    ]


def test_observation_within_probe_tolerance_of_a_row(audit):
    mesh = SimpleNamespace(stations=(0., 1., 2.))
    obs = dict(z=1.0000006, bracket=(1.0000002, 1.0000006), kind="adjacency", feature="cap|skin")
    grid = {"constraints": [], "observations": [obs], "observation_tolerance_m": 1e-6}
    result, = audit.bind_events(mesh, grid, {}, {}, {}, [], 0, 2)
    assert result["status"] == "near_station"
    assert result["nodes"] == []


def test_closure_pitch_trial_preserves_exterior_and_counts_neighbour_volume(audit):
    from collections import defaultdict

    from implicit_geometry_kernel.mesh.quality import element_quality

    trial = importlib.import_module("trial_closure_pitch")
    nodes = np.array([[x, 0, z] for z in range(4) for x in range(6)], dtype=float)
    cells = [(a, a + 6, a + 7, a + 1) for a in range(18) if a % 6 < 5]
    thickness = np.tile([0.004, 0.004, 0.002, 0.004, 0.004], 3)
    mesh = SimpleNamespace(nodes=nodes, elements=cells, surface=["skin"] * 15,
                           thickness=thickness, partition=["skin"] * 15,
                           element_quality=element_quality(nodes, cells, thickness))
    uses = defaultdict(set)
    for i, cell in enumerate(cells):
        for a, b in audit.edges(cell):
            uses[audit.key(a, b)].add(i)

    def runs(z, host):
        return np.array([[0., 0., z], [5., 0., z]])

    pts, children, sections = trial.subdivide(mesh, runs, uses, 7)
    assert set(children) == {6, 7, 8}
    assert sum(map(len, children.values())) == 11
    np.testing.assert_allclose([s["z_m"] for s in sections], [1, 4 / 3, 5 / 3, 2])
    result = trial.measure(mesh, uses, pts, children)
    for group in ("cavity", "neighbours"):
        pair = result[group]
        assert pair["shell_volume_change_pct"] == pytest.approx(0, abs=1e-10)
        assert pair["after"]["scaled_jacobian_min"] > 0
        assert pair["after"]["neighbour_volume_ratio_max"] > pair["before"]["neighbour_volume_ratio_max"]
    # The ratios on the unmodified neighbours include edges outside the cavity.
    assert len(result["adjacent_cells"]) == 8


def test_pitch_grading_is_reversible_at_a_terminating_opening(audit):
    trial = importlib.import_module("trial_closure_pitch")
    fractions = trial.graded_fractions(0.00001, 0.01)
    assert 0 < fractions[0] < fractions[1] < 1
    np.testing.assert_allclose(trial.graded_fractions(0.01, 0.00001), 1 - fractions[::-1])


def test_closure_probes_include_both_bays_incident_to_an_event(audit):
    from _shared import shell_patch_audit as qualify

    mesh = SimpleNamespace(stations=(3., 4., 6., 7., 8.), bay=(0, 1, 2, 3),
                           partition=(qualify.CLOSURE_NAME, qualify.CLOSURE_NAME, "skin", qualify.CLOSURE_NAME))
    event = SimpleNamespace(z=4., bracket=(3.999, 4.))
    probes = qualify.closure_event_probes(mesh, [event])
    assert 3.875 in probes and 4.25 in probes and min(probes) == 3 and max(probes) == 6


def test_interior_closure_loss_and_recovery_have_separate_brackets(audit, monkeypatch):
    from _shared import shell_patch_audit as qualify

    closure = SimpleNamespace(kind="skin", name=qualify.CLOSURE_NAME, skin_side="")
    mesh = SimpleNamespace(stations=(0., 1.), bay=(0,), partition=(closure.name,))
    geo = SimpleNamespace(_mesh_event_z_crossings=())
    event = qualify.ShellEvent(0., "blade_boundary", "root")
    monkeypatch.setattr(qualify, "_shell_events", lambda geo: (event,))
    monkeypatch.setattr(qualify, "_anchor_stations", lambda geo, defining: mesh.stations)
    monkeypatch.setattr(qualify, "_event_probes", lambda geo, anchors: np.linspace(0, 1, 5))
    monkeypatch.setattr(qualify, "_crossing_events", lambda geo, probes: ())

    def cut(geo, z):
        graph = SimpleNamespace(loop=() if 0.07 <= z < 0.18 else (closure,), webs=(), branches=(),
                                _aft_face_vertex=(0., 0.), partition_edges=lambda: ())
        return SimpleNamespace(_te_measures=None, shell_graph=lambda **kwargs: graph)

    monkeypatch.setattr(qualify, "_event_cut", cut)
    grid = qualify.topology_grid(geo, mesh=mesh)
    observations = [e for e in grid["observations"] if e["kind"] == "physical_te" and e["feature"] == closure.name]
    assert [e["change"] for e in observations] == ["lost", "gained"]
    for e, expected in zip(observations, (0.07, 0.18)):
        lo, hi = e["bracket"]
        assert lo < expected <= hi and hi - lo <= grid["observation_tolerance_m"]
