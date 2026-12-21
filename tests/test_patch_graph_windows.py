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
