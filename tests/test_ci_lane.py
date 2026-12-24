"""The CI lanes: what each event runs, and that the parts together run each test once."""

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


lane = _load("ci_lane", ROOT / "scripts" / "ci_lane.py")
hooks = _load("igk_conftest", ROOT / "tests" / "conftest.py")


@pytest.mark.parametrize("event, labels, changed, versions, parts, marker, coverage", [
    ("pull_request", [], ["src/implicit_geometry_kernel/section/__init__.py"], 1, 4, "not slow", "false"),
    ("pull_request", [], ["README.md", "src/implicit_geometry_kernel/mesh/__init__.py"], 1, 8, "", "false"),
    ("pull_request", [], ["tests/test_partition_mesh.py"], 1, 8, "", "false"),
    ("pull_request", ["bug", "full-ci"], ["README.md"], 1, 8, "", "true"),
    ("push", [], [], 1, 8, "", "true"),
    ("schedule", [], [], 3, 8, "", "true"),
])
def test_the_lane_of_each_event(event, labels, changed, versions, parts, marker, coverage):
    plan = lane.plan(event, labels, changed)
    assert json.loads(plan["python"])[0] == "3.11" and len(json.loads(plan["python"])) == versions
    assert json.loads(plan["parts"]) == list(range(1, parts + 1))
    assert (plan["marker"], plan["coverage"]) == (marker, coverage)


def test_each_test_is_in_one_part_and_no_part_is_empty():
    ids = [f"tests/test_{f}.py::test_{i}" for f in range(9) for i in range(5)] + list(hooks.DURATIONS)
    part_of = hooks.split_items(ids, 8)
    assert len(part_of) == len(ids) and set(part_of) == set(range(1, 9))
    assert part_of == hooks.split_items(ids, 8)


def test_the_slow_list_names_tests_that_exist():
    for nodeid in hooks.SLOW:
        file, *_, name = nodeid.split("::")
        assert f"def {name}(" in (ROOT / file).read_text(encoding="utf-8"), nodeid


def test_timings_of_the_parts_are_merged(tmp_path):
    (tmp_path / "a.json").write_text('{"x": 0.2, "y": 3.04}')
    (tmp_path / "b.json").write_text('{"y": 2.0, "z": 1.26}')
    assert lane.merge_durations([tmp_path / "a.json", tmp_path / "b.json"]) == {"y": 3.0, "z": 1.3}
