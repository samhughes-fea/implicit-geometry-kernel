"""Shared pytest hooks: the slow marker, and splitting the suite into parts for CI."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

HERE = Path(__file__).parent
# Tests a pull request leaves out unless it changes mesh code (scripts/ci_lane.py).
SLOW = frozenset(
    line for line in (HERE / "slow_tests.txt").read_text(encoding="utf-8").splitlines()
    if line and not line.startswith("#")
)
# Seconds per test on a CI runner, for tests of 1 s or more; it only balances the parts.
DURATIONS: dict[str, float] = json.loads((HERE / "durations.json").read_text(encoding="utf-8"))
SHORT = 0.05  # seconds assumed for a test that is not in durations.json
CHUNK = 240.0  # a file longer than this is cut, so that one file cannot fill a part


def split_items(ids: list[str], parts: int) -> list[int]:
    """Part (1-based) of each test id: longest chunk first into the emptiest part.

    A chunk is a run of tests of one file, kept together so that they share the
    file's fixtures. The result depends only on the ids and ``DURATIONS``.
    """
    chunks: list[tuple[float, list[int]]] = []
    previous = ""
    for i, nodeid in enumerate(ids):
        seconds = DURATIONS.get(nodeid, SHORT)
        file = nodeid.split("::")[0]
        if not chunks or file != previous or chunks[-1][0] + seconds > CHUNK:
            chunks.append((0.0, []))
        total, members = chunks[-1]
        chunks[-1] = (total + seconds, [*members, i])
        previous = file
    loads = [0.0] * parts
    part_of = [0] * len(ids)
    for total, members in sorted(chunks, key=lambda c: (-c[0], c[1][0])):
        part = min(range(parts), key=lambda p: (loads[p], p))
        loads[part] += total
        for i in members:
            part_of[i] = part + 1
    return part_of


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption("--part", default="", metavar="K/N",
                     help="run part K of N of the selected tests; the N parts together run each test once")


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    # Tests that need the private blade data carry a skipif whose
    # reason names it. Mark them ``private_data`` so ``pytest -m private_data`` selects them.
    for item in items:
        if item.nodeid.split("[")[0] in SLOW:
            item.add_marker(pytest.mark.slow)
        for mark in item.iter_markers("skipif"):
            if "private blade data" in str(mark.kwargs.get("reason", "")):
                item.add_marker(pytest.mark.private_data)
                break


class _Part:
    """Keeps one part of the tests, after ``-m`` and ``-k`` have made their choice."""

    def __init__(self, part: int, parts: int) -> None:
        self.part, self.parts = part, parts

    @pytest.hookimpl(trylast=True)
    def pytest_collection_modifyitems(self, config: pytest.Config, items: list[pytest.Item]) -> None:
        part_of = split_items([item.nodeid for item in items], self.parts)
        dropped = [item for item, p in zip(items, part_of) if p != self.part]
        items[:] = [item for item, p in zip(items, part_of) if p == self.part]
        config.hook.pytest_deselected(items=dropped)


class _Record:
    """Writes the seconds of each test (setup, call and teardown) to a JSON file."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self.seconds: dict[str, float] = {}

    def pytest_runtest_logreport(self, report: pytest.TestReport) -> None:
        self.seconds[report.nodeid] = self.seconds.get(report.nodeid, 0.0) + report.duration

    def pytest_sessionfinish(self) -> None:
        self.path.write_text(json.dumps(self.seconds), encoding="utf-8")


def pytest_configure(config: pytest.Config) -> None:
    text = config.getoption("--part")
    if text:
        try:
            part, parts = (int(n) for n in text.split("/"))
        except ValueError:
            raise pytest.UsageError(f"--part takes K/N, not {text!r}") from None
        if not 1 <= part <= parts:
            raise pytest.UsageError(f"--part {text}: K runs from 1 to N")
        config.pluginmanager.register(_Part(part, parts), "igk-part")
    if os.environ.get("IGK_TEST_DURATIONS"):
        config.pluginmanager.register(_Record(Path(os.environ["IGK_TEST_DURATIONS"])), "igk-durations")
