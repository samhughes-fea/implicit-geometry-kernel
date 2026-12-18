"""The examples catalogue lists every numbered example, and each shows its figures (issue #422).

* Every numbered example folder (``examples/<package>/NN_*``) has a README and a
  script, and is linked from ``examples/README.md`` and from its package README, so
  the catalogue cannot fall behind the folders.
* Every PNG committed in a numbered example folder is named in that example's README
  (rule 11 of AGENTS.md: figures are committed and embedded). ``GALLERIES`` are
  exempt: they commit a figure set per catalogue key and index it themselves.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
# One figure set per catalogue key (about 1,400 PNGs), indexed by the example's README.
GALLERIES = {"blade/09_blade_concepts"}


def _numbered() -> list[Path]:
    return sorted(p for p in EXAMPLES.glob("*/[0-9][0-9]_*") if p.is_dir() and "demos" not in p.parts)


def _rel(path: Path) -> str:
    return path.relative_to(EXAMPLES).as_posix()


@pytest.mark.parametrize("folder", _numbered(), ids=_rel)
def test_numbered_example_is_catalogued(folder: Path):
    rel = _rel(folder)
    assert (folder / "README.md").is_file(), f"{rel} has no README.md"
    assert list(folder.glob("*.py")), f"{rel} has no script"
    index = (EXAMPLES / "README.md").read_text(encoding="utf-8")
    assert f"({rel}/)" in index, f"examples/README.md does not link {rel}/"
    package = (folder.parent / "README.md").read_text(encoding="utf-8")
    assert f"({folder.name}/)" in package, f"{folder.parent.name}/README.md does not link {folder.name}/"


def _committed_pngs(folder: Path) -> list[str]:
    out = subprocess.run(["git", "ls-files", "-z", "--", f"{folder.relative_to(ROOT).as_posix()}/*.png"],
                         cwd=ROOT, capture_output=True, text=True, check=False)
    if out.returncode:
        pytest.skip("not a git checkout")
    return [p for p in out.stdout.split("\0") if p]


@pytest.mark.parametrize("folder", [f for f in _numbered() if _rel(f) not in GALLERIES], ids=_rel)
def test_committed_figures_are_embedded(folder: Path):
    readme = (folder / "README.md").read_text(encoding="utf-8")
    prefix = folder.relative_to(ROOT).as_posix() + "/"
    missing = [p for p in _committed_pngs(folder) if p.removeprefix(prefix) not in readme]
    assert not missing, f"{_rel(folder)}/README.md does not embed: " + ", ".join(missing)
