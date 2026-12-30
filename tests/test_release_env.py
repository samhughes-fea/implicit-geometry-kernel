"""Every release carries the dependency set and GEOS build its CI tested (G3).

``requirements/releases/<__version__>.txt`` is written by ``scripts/release_env.py``
in the release pull request, so a release without its record fails here.
"""

import importlib.util
import re
from pathlib import Path

from implicit_geometry_kernel.geos.lib import geos_version, library_path

ROOT = Path(__file__).resolve().parents[1]


def _script():
    spec = importlib.util.spec_from_file_location("release_env", ROOT / "scripts" / "release_env.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_current_release_has_its_constraints_file():
    assert _script().check(_script().version().split("+")[0], runtime=False) == []


def test_release_files_are_never_edited_into_another_version():
    for path in sorted((ROOT / "requirements" / "releases").glob("*.txt")):
        assert f"implicit-geometry-kernel {path.stem}:" in path.read_text(encoding="utf-8"), path.name


def test_geos_reports_its_version():
    assert re.match(r"^\d+\.\d+\.\d+.*-CAPI-\d+\.\d+\.\d+", geos_version())
    assert isinstance(library_path(), str)


def test_a_missing_or_partial_file_is_reported(tmp_path, monkeypatch):
    env = _script()
    monkeypatch.setattr(env, "RELEASES", tmp_path)
    assert "missing" in env.check("9.9.9", runtime=False)[0]
    (tmp_path / "9.9.9.txt").write_text("# implicit-geometry-kernel 9.9.9: x\nnumpy==2.0\n", encoding="utf-8")
    problems = env.check("9.9.9", runtime=False)
    assert any("GEOS" in p for p in problems) and any("numba" in p for p in problems)
