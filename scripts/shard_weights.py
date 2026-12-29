"""Write the per-file test times that balance ``pytest --shard K/N`` (tests/shard_weights.json).

    python scripts/shard_weights.py durations-shard1.txt durations-shard2.txt durations-shard3.txt durations-shard4.txt

Take the files from a full-tier run of ``tests.yml``: each coverage shard job keeps its
``--durations=0`` table as the artifact ``durations-shard-K``. Times measured there,
under coverage on CI's runners, are the ones the shards spend; a local run gives
different proportions (on 27 Dec, two halves equal by local times, with or without
coverage, took 27 and 52 minutes in CI). Every shard's table must be given: a file missing
from all of them counts as one second.

The shards of the CI coverage run are whole test files, assigned longest first to the
shard with the least time so far (tests/conftest.py). The times only balance the
shards: a stale or missing entry makes one shard longer, never skips a test. A file
not listed counts as one second. Refresh the file when the shards' times drift
apart by more than a few minutes.
"""

from __future__ import annotations

import argparse
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "tests" / "shard_weights.json"
LINE = re.compile(r"^\s*([\d.]+)s (?:call|setup|teardown)\s+(\S+)")


def weights(text: str) -> dict[str, float]:
    """Seconds per test file from pytest's ``--durations`` table."""
    per_file: Counter[str] = Counter()
    for line in text.splitlines():
        m = LINE.match(line)
        if m:
            per_file[m.group(2).split("::")[0]] += float(m.group(1))
    return {path: round(seconds, 1) for path, seconds in sorted(per_file.items()) if seconds >= 1.0}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("durations", type=Path, nargs="+", help="outputs of pytest --durations=0, one per shard")
    args = parser.parse_args()
    data = weights("\n".join(path.read_text(encoding="utf-8") for path in args.durations))
    OUT.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
    print(f"{len(data)} files, {sum(data.values()) / 60:.1f} min, written to {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
