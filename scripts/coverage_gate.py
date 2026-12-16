"""Coverage floors, total and per package, from a coverage JSON report (G6, plan RR4).

    pytest --cov=implicit_geometry_kernel --cov-branch --cov-report=json:coverage.json
    python scripts/coverage_gate.py coverage.json            # fail below a floor
    python scripts/coverage_gate.py coverage.json --summary  # also print a Markdown table

Coverage counts lines and branches together (``--cov-branch``). Each floor is the
measured value rounded down when it was set; a floor only rises. The steps toward
the targets are in the plan doc (row RR4): 85 % in total, then 90 % on ``blade``,
``section`` and ``mesh``.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

PACKAGE = "implicit_geometry_kernel"

# Line-plus-branch coverage floors in percent. Raise them as tests land; never lower.
# Set 15 Dec 2026 from a full run without the cad and mesh extras, as CI runs it
# (total 78-80 %, blade 86 %, mesh 80 %, section 74 %).
FLOORS = {
    "total": 78.0,
    "blade": 85.0,
    "mesh": 79.0,
    "section": 72.0,
}
TARGETS = {"total": 85.0, "blade": 90.0, "section": 90.0, "mesh": 90.0}


def package_of(path: str) -> str:
    parts = Path(path).as_posix().split("/")
    if PACKAGE not in parts:
        return ""
    rest = parts[parts.index(PACKAGE) + 1:]
    return rest[0] if len(rest) > 1 else "(top level)"


def percent(covered: int, total: int) -> float:
    return 100.0 * covered / total if total else 100.0


def measure(report: dict) -> dict[str, float]:
    sums: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    for path, data in report["files"].items():
        s = data["summary"]
        covered = s["covered_lines"] + s.get("covered_branches", 0)
        total = s["num_statements"] + s.get("num_branches", 0)
        for key in (package_of(path), "total"):
            if key:
                sums[key][0] += covered
                sums[key][1] += total
    return {key: percent(c, t) for key, (c, t) in sums.items()}


def check(measured: dict[str, float]) -> list[str]:
    return [f"{key}: {measured.get(key, 0.0):.2f} % is below its floor {floor:g} %"
            for key, floor in FLOORS.items() if measured.get(key, 0.0) < floor]


def table(measured: dict[str, float]) -> str:
    rows = ["| Package | Lines and branches | Floor | Target |", "|---|---|---|---|"]
    for key in sorted(measured, key=lambda k: (k != "total", k)):
        rows.append(f"| {key} | {measured[key]:.1f} % | {FLOORS.get(key, '')} | {TARGETS.get(key, '')} |")
    return "\n".join(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("report", type=Path, help="coverage JSON (--cov-report=json:...)")
    parser.add_argument("--summary", action="store_true", help="print the Markdown table")
    args = parser.parse_args(argv)
    measured = measure(json.loads(args.report.read_text(encoding="utf-8")))
    if args.summary:
        print(table(measured))
    problems = check(measured)
    for problem in problems:
        print(problem, file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
