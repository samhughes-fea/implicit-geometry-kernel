"""The shell mesh sizing contract on the catalogue's 40 layouts (decision 0052).

Each layout once, with the web placements and the contract's four settings taken in turn. The measure and
its bounds are those of ``test_shell_sizing_contract.py``; this is a file of its own so that the CI shards,
which are whole test files, can part the two.
"""
from __future__ import annotations

import pytest

from implicit_geometry_kernel.catalogue import SYSTEM_TYPE_KEYS
from tests.mesh.test_shell_sizing_contract import SETTINGS, failing, measure

INFEASIBLE = frozenset(f"{layout}-{run}-LE-0R" for layout in ("1A", "1B", "1C") for run in ("CN", "F"))
"""One web placed from the leading edge has no room on this blade's root: the section refuses it, not the mesher."""


def _in_turn():
    """One key of each layout of the catalogue with one setting, placements and settings in turn."""
    layouts = list(dict.fromkeys(key.rsplit("-", 2)[0] for key in SYSTEM_TYPE_KEYS))
    for i, layout in enumerate(layouts):
        placement = ("LC", "LE", "PA")[(i + i // 3) % 3]
        yield f"{layout}-{placement}-0R", *SETTINGS[i % len(SETTINGS)]


@pytest.mark.parametrize("key, h, stations", list(_in_turn()))
def test_the_catalogue_meets_the_sizing_contract(key, h, stations):
    m = measure(key, h, stations)
    assert ("infeasible" in m) == (key in INFEASIBLE), f"{key}: {m}"
    assert not failing(m, h), f"{key} at h = {h}: {sorted(failing(m, h))}: {m}"
