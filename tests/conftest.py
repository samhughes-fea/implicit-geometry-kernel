"""Shared pytest hooks."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

SLOW = frozenset(
    line.strip() for line in Path(__file__).with_name("slow_tests.txt").read_text(encoding="utf-8").splitlines()
    if line.strip() and not line.startswith("#")
)
"""Node ids, without parameters, of the tests marked ``slow`` (tests/slow_tests.txt)."""


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--shard", default=None, metavar="K/N",
        help="run only the K-th of N shards of the collected tests (1 <= K <= N); "
             "CI splits the 3.12 run and the coverage run over parallel jobs with it",
    )


def _shard(value: str) -> tuple[int, int]:
    try:
        k, n = (int(part) for part in value.split("/"))
    except ValueError:
        raise pytest.UsageError(f"--shard takes K/N, e.g. 1/2, not {value!r}") from None
    if not 1 <= k <= n:
        raise pytest.UsageError(f"--shard {value}: K must lie between 1 and N")
    return k, n


SHARD_WEIGHTS = Path(__file__).with_name("shard_weights.json")
"""Seconds per test file (``scripts/shard_weights.py``); they only balance the shards."""


def _shard_files(paths: set[str], n: int) -> list[set[str]]:
    # Whole files, so a module's fixtures are built in one shard only; longest first,
    # each to the shard with the least time so far. Every worker and job agrees,
    # since the result depends on the file names and the committed weights alone.
    weights = json.loads(SHARD_WEIGHTS.read_text(encoding="utf-8"))
    loads, shards = [0.0] * n, [set() for _ in range(n)]
    for path in sorted(paths, key=lambda p: (-float(weights.get(p, 1.0)), p)):
        i = loads.index(min(loads))
        loads[i] += float(weights.get(path, 1.0))
        shards[i].add(path)
    return shards


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    value = config.getoption("--shard")
    if value:
        k, n = _shard(value)
        mine = _shard_files({item.nodeid.split("::")[0] for item in items}, n)[k - 1]
        keep = [item for item in items if item.nodeid.split("::")[0] in mine]
        dropped = [item for item in items if item.nodeid.split("::")[0] not in mine]
        if dropped:
            config.hook.pytest_deselected(items=dropped)
        items[:] = keep
    # Tests that need the private blade data carry a skipif whose
    # reason names it. Mark them ``private_data`` so ``pytest -m private_data`` selects them.
    for item in items:
        if item.nodeid.split("[")[0] in SLOW:
            item.add_marker(pytest.mark.slow)
        for mark in item.iter_markers("skipif"):
            if "private blade data" in str(mark.kwargs.get("reason", "")):
                item.add_marker(pytest.mark.private_data)
                break
