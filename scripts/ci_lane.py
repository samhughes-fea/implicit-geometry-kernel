"""Choose what the tests workflow runs, and refresh the test timings it is split by.

    git diff --name-only BASE...HEAD | python scripts/ci_lane.py plan --event pull_request --labels "maintenance"
    python scripts/ci_lane.py durations part-*.json     # rewrite tests/durations.json

``plan`` prints ``key=value`` lines for ``$GITHUB_OUTPUT``:

- a pull request runs the tests not marked slow on Python 3.11, in 4 parts;
- one that changes mesh code (or a test file that holds slow tests) runs every test on 3.11, in 8 parts;
- so do the ``full-ci`` label and a push to ``main``, which also measure coverage;
- the nightly run and a manual run take every test on every supported version.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MESH = "src/implicit_geometry_kernel/mesh/"
VERSIONS = ["3.11", "3.12", "3.13"]
FAST_PARTS, FULL_PARTS = 4, 8


def slow_files() -> set[str]:
    lines = (ROOT / "tests" / "slow_tests.txt").read_text(encoding="utf-8").splitlines()
    return {line.split("::")[0] for line in lines if line and not line.startswith("#")}


def plan(event: str, labels: list[str], changed: list[str]) -> dict[str, str]:
    pull = event == "pull_request"
    mesh = any(f.startswith((MESH, "tests/mesh/")) or f in slow_files() for f in changed)
    labelled = pull and "full-ci" in labels
    full = not pull or labelled or mesh
    reason = ("not a pull request" if not pull else "label full-ci" if labelled
              else "mesh code changed" if mesh else "no mesh code changed")
    return {
        "python": json.dumps(VERSIONS if event in {"schedule", "workflow_dispatch"} else VERSIONS[:1]),
        "parts": json.dumps(list(range(1, (FULL_PARTS if full else FAST_PARTS) + 1))),
        "marker": "" if full else "not slow",
        "coverage": "true" if not pull or labelled else "false",
        "reason": reason,
    }


def merge_durations(paths: list[Path]) -> dict[str, float]:
    seconds: dict[str, float] = {}
    for path in paths:
        for nodeid, value in json.loads(path.read_text(encoding="utf-8")).items():
            seconds[nodeid] = max(seconds.get(nodeid, 0.0), value)
    return {nodeid: round(value, 1) for nodeid, value in sorted(seconds.items()) if value >= 1.0}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("plan", help="print the lane; changed files come on standard input")
    p.add_argument("--event", required=True)
    p.add_argument("--labels", default="", help="comma-separated labels of the pull request")
    d = sub.add_parser("durations", help="rewrite tests/durations.json from the parts' timing files")
    d.add_argument("files", nargs="+", type=Path)
    args = parser.parse_args(argv)
    if args.command == "plan":
        changed = [line.strip() for line in sys.stdin if line.strip()]
        for key, value in plan(args.event, args.labels.split(","), changed).items():
            print(f"{key}={value}")
    else:
        text = json.dumps(merge_durations(args.files), indent=1) + "\n"
        (ROOT / "tests" / "durations.json").write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
