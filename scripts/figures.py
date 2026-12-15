"""Regenerate every committed figure, and check it against the committed copy.

    python scripts/figures.py                 # regenerate: rewrite figures that really changed
    python scripts/figures.py --check         # regenerate, report, and restore the committed copies
    python scripts/figures.py --check --fraction 0.03 --report figures.md

Every figure in the manual and the example READMEs is a PNG written by an example or
demo script (``examples/``). This runs all of them (``run_examples.py --full``, so
the whole blade concept gallery too) with every PNG written, then compares each
written PNG with the committed one by the rule of ``plotting.figure_io.png_changed``:
a figure moved when more than ``--fraction`` of its pixels differ by more than 16/255.
The report gives each moved figure's fraction, so font jitter (about 1 %) and a real
change (most of the figure) are told apart. The
default fraction is the one the scripts themselves use (0.5 %); a machine with
other fonts than the one that made a figure needs a larger one.

``--check`` exits 1 when a committed figure moved, a script wrote a figure that is
not committed, or a committed figure is written by no script, and puts the tree
back as it was. Without ``--check`` the moved and new figures stay on disk, ready to
commit when the example's subject changed (rule 11 in AGENTS.md); unmoved figures
are restored byte for byte either way.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

import run_examples  # noqa: E402

# Committed PNGs no script writes, each with the reason.
STATIC: dict[str, str] = {}


def git(*args: str, binary: bool = False):
    out = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, check=True)
    return out.stdout if binary else out.stdout.decode()


def committed_pngs() -> set[str]:
    return {p for p in git("ls-files", "-z", "--", "*.png").split("\0") if p}


def untracked_pngs() -> set[str]:
    return {p for p in git("ls-files", "-z", "--others", "--exclude-standard", "--", "*.png").split("\0") if p}


def run_all(timeout: float, jobs: int) -> list[str]:
    os.environ["IGK_WRITE_FIGURES"] = "always"
    paths = run_examples.scripts()

    def job(path: Path):
        return run_examples.run(path, timeout, [], full=True)

    with ThreadPoolExecutor(jobs) as pool:
        results = list(pool.map(job, paths))
    return [f"{p.relative_to(ROOT).as_posix()} (exit {code}): {msg.splitlines()[-1] if msg else ''}"
            for p, code, msg in results if code]


def changed_fraction(new: bytes, old: bytes) -> float:
    """Fraction of pixels off by more than 16/255 in any channel; 1.0 for a new size."""
    import io

    import matplotlib.image as mpimg
    import numpy as np

    try:
        a = np.asarray(mpimg.imread(io.BytesIO(old), format="png"), float)
        b = np.asarray(mpimg.imread(io.BytesIO(new), format="png"), float)
    except Exception:
        return 1.0
    if a.shape != b.shape:
        return 1.0
    diff = np.abs(a - b)
    if diff.ndim == 3:
        diff = diff.max(axis=-1)
    return float((diff > 16.0 / 255.0).mean())


def compare(start: float, fraction: float) -> dict[str, list[str]]:
    tracked = committed_pngs()
    out: dict[str, list[str]] = {"moved": [], "new": [], "orphan": [], "same": []}
    for rel in sorted(tracked):
        path = ROOT / rel
        if not path.exists() or path.stat().st_mtime < start:
            if rel not in STATIC:
                out["orphan"].append(rel)
            continue
        new = path.read_bytes()
        old = git("show", f"HEAD:{rel}", binary=True)
        if new == old:
            out["same"].append(rel)
            continue
        changed = changed_fraction(new, old)
        if changed > fraction:
            out["moved"].append(f"{rel} ({100 * changed:.2f} % of pixels)")
        else:
            path.write_bytes(old)
            out["same"].append(rel)
    out["new"] = sorted(p for p in untracked_pngs() if (ROOT / p).stat().st_mtime >= start)
    return out


def restore(result: dict[str, list[str]]) -> None:
    for entry in result["moved"]:
        rel = entry.split(" (", 1)[0]
        (ROOT / rel).write_bytes(git("show", f"HEAD:{rel}", binary=True))
    for rel in result["new"]:
        (ROOT / rel).unlink(missing_ok=True)


def report(result: dict[str, list[str]], failed: list[str], fraction: float) -> str:
    lines = [f"## Figures (fraction {fraction:g})", "",
             f"{len(result['same'])} unchanged, {len(result['moved'])} moved, {len(result['new'])} new, "
             f"{len(result['orphan'])} written by no script, {len(failed)} scripts failed.", ""]
    for key, title in (("moved", "Moved"), ("new", "New, not committed"), ("orphan", "Written by no script")):
        if result[key]:
            lines += [f"### {title}", ""] + [f"- `{p}`" for p in result[key]] + [""]
    if failed:
        lines += ["### Scripts that failed", ""] + [f"- {f}" for f in failed] + [""]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="report and restore; exit 1 on any difference")
    parser.add_argument("--fraction", type=float, default=None,
                        help="changed-pixel fraction that counts as moved (default: figure_io.CHANGED_PIXELS)")
    parser.add_argument("--report", type=Path, help="also write the report (Markdown) here")
    parser.add_argument("--timeout", type=float, default=1800.0, help="seconds per script")
    parser.add_argument("--jobs", type=int, default=os.cpu_count() or 2)
    args = parser.parse_args(argv)
    from implicit_geometry_kernel.plotting.figure_io import CHANGED_PIXELS

    fraction = CHANGED_PIXELS if args.fraction is None else args.fraction
    if git("status", "--porcelain", "--", "*.png").strip():
        print("uncommitted PNG changes: commit or discard them first")
        return 2
    start = time.time() - 1.0
    failed = run_all(args.timeout, args.jobs)
    result = compare(start, fraction)
    text = report(result, failed, fraction)
    print(text)
    if args.report:
        args.report.write_text(text, encoding="utf-8")
    if args.check:
        restore(result)
    bad = failed or result["moved"] or result["new"] or result["orphan"]
    return 1 if args.check and bad else (1 if failed else 0)


if __name__ == "__main__":
    raise SystemExit(main())
