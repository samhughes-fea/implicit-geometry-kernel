"""The install commands in the README and the manual pin the current release.

They drifted once (the site showed 0.9.7 while its install commands pinned v0.9.5).
A release pull request bumps ``__version__`` and these pins together, so a stale pin
fails here instead of reaching readers.
"""

import re
from pathlib import Path

import implicit_geometry_kernel

ROOT = Path(__file__).resolve().parents[1]
PAGES = ["README.md", "docs/index.md", "docs/u/U1_installation.md"]
PIN = re.compile(r"implicit-geometry-kernel(?:\[[^\]]*\])? @ git\+https://github\.com/samhughes-fea/implicit-geometry-kernel@v([0-9][0-9.]*)")


def test_install_commands_pin_the_current_version():
    version = implicit_geometry_kernel.__version__.split("+")[0]  # a label after "+" names fixes on top of the release
    stale = []
    for page in PAGES:
        pins = PIN.findall((ROOT / page).read_text(encoding="utf-8"))
        assert pins, f"{page} has no install command"
        stale += [f"{page}: v{pin}" for pin in pins if pin != version]
    assert not stale, f"pins differ from __version__ {version}: {stale}"
