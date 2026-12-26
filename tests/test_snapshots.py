"""Golden numbers and public API stay put unless a PR updates them on purpose.

Regenerate with ``python scripts/snapshots.py --update`` and say why in CHANGELOG.md.
"""

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("snapshots", ROOT / "scripts" / "snapshots.py")
snapshots = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(snapshots)

SECTIONS = json.loads(snapshots.SECTIONS_FILE.read_text())


@pytest.mark.parametrize("case", sorted(SECTIONS))
def test_section_golden(case):
    key, twist = case.split("@")
    moved = snapshots.diff(SECTIONS[case], snapshots.section_case(key, float(twist)))
    assert not moved, "\n".join(moved[:20])


def test_blade_golden():
    moved = snapshots.diff(json.loads(snapshots.BLADE_FILE.read_text()), snapshots.compute_blade())
    assert not moved, "\n".join(moved[:20])


def test_public_api_unchanged():
    breaks = snapshots.api_breaks(json.loads(snapshots.API_FILE.read_text()), snapshots.compute_api())
    assert not breaks, (
        "public API changed; deprecate first (see CHANGELOG.md), then update the snapshot:\n"
        + "\n".join(breaks[:20])
    )


def test_signature_extends_allows_only_optional_additions():
    ext = snapshots.signature_extends
    assert ext("(a, b=1)", "(a, b=1, c=2)")
    assert ext("(a, *, b=1)", "(a, *, b=1, c=None)")
    assert ext("(x) -> int", "(x, y: 'Sequence[int, str]' = (1, 2)) -> int")
    assert not ext("(a, b=1)", "(a, c, b=1)")
    assert not ext("(a, b=1)", "(a, b=2)")
    assert not ext("(a, b=1)", "(a)")
    assert not ext("(a) -> int", "(a, b=1) -> str")
    # a required parameter may gain a default, and its annotation union may widen
    assert ext("(a: 'X', b: 'Y')", "(a: 'X | Z', b: 'Y | None' = None)")
    assert ext("(a: 'X[int, str]')", "(a: 'X[int, str] | Z' = 0)")
    assert not ext("(a: 'X | Z')", "(a: 'X')")
    assert not ext("(a: 'X' = 1)", "(a: 'X | Z' = 2)")
    assert not ext("(a: 'X')", "(b: 'X | Z' = None)")  # renamed
    assert not ext("(a: 'X', b: 'Y')", "(a: 'X | Z' = None)")  # removed
    assert not ext("(a, b)", "(b=1, a=2)")  # reordered
    assert not ext("(a, b)", "(a, *, b=1)")  # made keyword-only
    assert not ext("(a, b)", "(a, *, b)")
    assert not ext("(a: 'X')", "(a: 'Z' = None)")  # annotation replaced, not widened


def test_every_layout_is_covered():
    from implicit_geometry_kernel import SYSTEM_TYPE_LAYOUT_KEYS

    covered = {case.split("@")[0] for case in SECTIONS}
    assert covered == set(SYSTEM_TYPE_LAYOUT_KEYS)
