"""Stable-tier docstrings carry Parameters and Returns (API review G5).

The scope is docs/u/U5_stability/tiers.toml [stable]; the problems that
predate the check are listed in docs/docstring-baseline.txt, which only shrinks.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("check_docstrings", ROOT / "scripts" / "check_docstrings.py")
assert _spec is not None and _spec.loader is not None
check = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(check)


def test_no_new_stable_docstring_problems():
    baseline = set(check.read_baseline())
    new = [line for line in check.problems() if line not in baseline]
    assert not new, (
        "stable names need NumPy-style Parameters and Returns sections "
        "(scripts/check_docstrings.py):\n" + "\n".join(new)
    )


def test_the_baseline_only_lists_problems_that_still_happen():
    stale = sorted(set(check.read_baseline()) - set(check.problems()))
    assert not stale, "delete these fixed lines from docs/docstring-baseline.txt:\n" + "\n".join(stale)


def test_the_checker_reads_numpy_sections():
    def documented(a, b, *args, **kwargs):
        """Do a thing.

        Parameters
        ----------
        a, b : float
            Two numbers.
        *args, **kwargs
            Passed on.

        Returns
        -------
        float
        """
        return a + b

    def undocumented(a, b) -> float:
        """Do a thing."""
        return a + b

    assert check._check("ok", documented, documented.__doc__, True) == []
    assert check._check("bad", undocumented, undocumented.__doc__, True) == [
        "bad: Parameters missing a, b",
        "bad: no Returns section",
    ]


def test_the_scope_is_the_stable_tier_of_the_tiers_file():
    scope = check.stable_scope()
    assert "root" in scope and all(isinstance(names, list) for names in scope.values())
