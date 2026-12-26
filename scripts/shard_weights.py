"""Write the per-file test times that balance ``pytest --shard K/N`` (tests/shard_weights.json).

    pytest -q -n auto --durations=0 > durations.txt
    python scripts/shard_weights.py durations.txt

The shards of the CI coverage run are whole test files, assigned longest first to the
shard with the least time so far (tests/conftest.py). The times only balance the
shards: a stale or missing entry makes one shard longer, never skips a test. A file
not listed counts as one second. Refresh the file when the two shards' times drift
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
    parser.add_argument("durations", type=Path, help="output of pytest --durations=0")
    args = parser.parse_args()
    data = weights(args.durations.read_text(encoding="utf-8"))
    OUT.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
    print(f"{len(data)} files, {sum(data.values()) / 60:.1f} min, written to {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
