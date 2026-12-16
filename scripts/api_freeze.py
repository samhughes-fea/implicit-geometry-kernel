"""Stable names stay frozen: a pull request that breaks one must say so with the ``breaking`` label.

    python scripts/api_freeze.py --base origin/main             # exit 1 on a stable break
    python scripts/api_freeze.py --base origin/main --breaking  # the PR carries `breaking`

Compares the API snapshot (``tests/golden/api.json``) of the pull request with the
one on its base branch. A name that was **stable** on the base and is removed,
changed incompatibly (``snapshots.api_breaks``: a removed member, a changed or new
required parameter, another kind) or moved to a lower tier is a break. Breaks of
provisional and internal names, and every addition, pass. With ``--breaking`` the
breaks are listed and the check passes; docs/u/U5_stability.md says what such a
pull request must also do (deprecate first, one released 0.9.x of warning).
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = "tests/golden/api.json"


def _snapshots():
    spec = importlib.util.spec_from_file_location("snapshots", ROOT / "scripts" / "snapshots.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def stable_breaks(base: dict, head: dict, api_breaks) -> list[str]:
    """Breaks of the names that are stable in ``base``."""
    stable = {name: entry for name, entry in base.items() if entry.get("tier") == "stable"}
    return api_breaks(stable, head)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--base", required=True, help="git ref of the base branch, e.g. origin/main")
    parser.add_argument("--breaking", action="store_true", help="the pull request carries the `breaking` label")
    args = parser.parse_args(argv)
    shown = subprocess.run(["git", "show", f"{args.base}:{SNAPSHOT}"], cwd=ROOT, capture_output=True, text=True)
    if shown.returncode != 0:
        print(f"no {SNAPSHOT} on {args.base}; nothing to compare")
        return 0
    base = json.loads(shown.stdout)
    head = json.loads((ROOT / SNAPSHOT).read_text())
    breaks = stable_breaks(base, head, _snapshots().api_breaks)
    if not breaks:
        print("no stable name changed")
        return 0
    print(f"{len(breaks)} change(s) to stable names:")
    for line in breaks:
        print("  " + line)
    if args.breaking:
        print("labelled `breaking`: allowed (deprecate first; docs/u/U5_stability.md)")
        return 0
    print("a stable name changed: deprecate first, then label the pull request `breaking` (docs/u/U5_stability.md)")
    return 1


if __name__ == "__main__":
    sys.exit(main())
