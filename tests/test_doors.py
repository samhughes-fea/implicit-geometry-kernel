"""Every directory of the library is entered through its door (decision 0053).

The breaches that predate the check are listed in docs/door-baseline.txt, which
only shrinks.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("check_doors", ROOT / "scripts" / "check_doors.py")
assert _spec is not None and _spec.loader is not None
check = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(check)


def test_no_new_door_problems():
    baseline = set(check.read_baseline())
    new = [line for line in check.problems() if line not in baseline]
    assert not new, (
        "import from the directory's door, keep underscore names home and keep siblings "
        "in one order (decision 0053, scripts/check_doors.py):\n" + "\n".join(new)
    )


def test_the_baseline_only_lists_problems_that_still_happen():
    stale = sorted(set(check.read_baseline()) - set(check.problems()))
    assert not stale, "delete these fixed lines from docs/door-baseline.txt:\n" + "\n".join(stale)


def _tree(root: Path, files: dict[str, str]) -> Path:
    source = root / check.PACKAGE
    for name, text in files.items():
        path = source / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    return source


def test_the_checker_finds_each_kind_of_problem(tmp_path):
    source = _tree(tmp_path, {
        "__init__.py": "__all__ = ['a']\n",
        "util.py": "_helper = 1\n",
        "a/__init__.py": "from .one import f\n__all__ = ['f']\n",
        "a/one.py": "from ..util import _helper\nfrom ..b.deep.two import g, _h\ndef f(): ...\n",
        "b/__init__.py": "",
        "b/deep/__init__.py": "__all__ = ['g']\n",
        "b/deep/two.py": "def g():\n    from implicit_geometry_kernel.a import f\ndef _h(): ...\n",
    })
    assert check.problems(source) == [
        "no-door b",
        "past-door a/one.py -> b.deep.two",
        "private a/one.py -> b.deep.two:_h",
        "two-way .: a <-> b",
    ]


def test_a_file_over_the_line_limit_is_listed_and_comment_lines_do_not_count(tmp_path):
    body = "x = 1\n" * check.MAX_LINES
    source = _tree(tmp_path, {
        "__init__.py": "__all__ = ['x']\n",
        "at_the_limit.py": body + "# a comment\n    # an indented comment\n",
        "over.py": body + "y = 2\n",
    })
    assert check.problems(source) == ["long-file over.py"]


def test_the_checker_accepts_doors_and_the_modules_above(tmp_path):
    source = _tree(tmp_path, {
        "__init__.py": "from .a import f\n__all__ = ['f']\n",
        "_numeric.py": "_tiny = 1\n",
        "a/__init__.py": "from .one import f\n__all__ = ['f']\n",
        "a/one.py": "from .two import _local\nfrom .._numeric import _tiny\nfrom ..b import g\ndef f(): ...\n",
        "a/two.py": "_local = 1\n",
        "b/__init__.py": "from .three import g\n__all__ = ['g']\n",
        "b/three.py": "from implicit_geometry_kernel import _numeric\ndef g(): ...\n",
    })
    assert check.problems(source) == []


def test_a_module_named_through_its_package_is_past_the_door(tmp_path):
    source = _tree(tmp_path, {
        "__init__.py": "__all__ = ['x']\n",
        "a/__init__.py": "__all__ = ['x']\n",
        "a/one.py": "from ..b import three\nfrom implicit_geometry_kernel.b import deep\n",
        "b/__init__.py": "__all__ = ['x']\n",
        "b/three.py": "",
        "b/deep/__init__.py": "__all__ = ['x']\n",
        "b/deep/four.py": "",
    })
    assert check.problems(source) == ["past-door a/one.py -> b.deep", "past-door a/one.py -> b.three"]


def test_a_module_the_door_lists_by_name_is_entered_through_the_door(tmp_path):
    source = _tree(tmp_path, {
        "__init__.py": "__all__ = ['x']\n",
        "a/__init__.py": "__all__ = ['x']\n",
        "a/one.py": "from ..b import lib\nfrom ..b import other\n",
        "b/__init__.py": "from . import lib\n__all__ = ['lib']\n",
        "b/lib.py": "",
        "b/other.py": "",
    })
    assert check.problems(source) == ["past-door a/one.py -> b.other"]


def test_siblings_declared_independent_may_not_import_each_other(tmp_path):
    files = {
        "__init__.py": "__all__ = ['x']\n",
        "m/__init__.py": "__all__ = ['x']\n",
        "m/area/__init__.py": "__all__ = ['x']\n",
        "m/area/one.py": "",
        "m/boundary/__init__.py": "__all__ = ['x']\n",
        "m/boundary/two.py": "def f():\n    from implicit_geometry_kernel.m.area import x\n",
    }
    source = _tree(tmp_path, files)
    apart = {"m": frozenset({"area", "boundary"})}
    assert check.problems(source, apart) == ["dependent m: boundary -> area"]
    assert check.problems(source, {}) == []


def test_the_two_integration_methods_are_independent():
    assert check.INDEPENDENT["integration"] == frozenset({"area", "boundary"})
    assert not [line for line in check.problems() if line.startswith("dependent ")]

