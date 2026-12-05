"""Find the private reference-blades checkout, as its RULES.md section 2 says.

The catalogue (https://github.com/samhughes-fea/reference-blades) is never copied
into this repository and is never a submodule of it. Clone it outside version
control, then the lookup is, in order:

1. the ``REFERENCE_BLADES_DIR`` environment variable;
2. ``<kernel root>/reference_blades/`` (git-ignored).

With neither, tests skip and examples print a one-line notice and exit 0. Nothing
downloads the data. Only examples, tests and scripts use this module; ``src/``
never reads the catalogue.
"""

from __future__ import annotations

import os
from pathlib import Path

KERNEL_ROOT = Path(__file__).resolve().parents[2]
SETUP_HINT = (
    "clone https://github.com/samhughes-fea/reference-blades to "
    f"{KERNEL_ROOT / 'reference_blades'} or set REFERENCE_BLADES_DIR"
)


class ReferenceBladesUnavailable(FileNotFoundError):
    """The private reference-blades checkout is not on this machine."""


def catalogue_dir(repo_root: Path = KERNEL_ROOT) -> Path:
    """Where the checkout should be: ``REFERENCE_BLADES_DIR``, else ``<repo_root>/reference_blades``."""
    env = os.environ.get("REFERENCE_BLADES_DIR", "").strip()
    return Path(env) if env else repo_root / "reference_blades"


def catalogue_root(repo_root: Path = KERNEL_ROOT) -> Path | None:
    """The checkout if it is present (it holds ``catalogue.yaml``), else ``None``."""
    root = catalogue_dir(repo_root)
    return root if (root / "catalogue.yaml").is_file() else None


def reference_blade_file(relpath: str, repo_root: Path = KERNEL_ROOT) -> Path:
    """``relpath`` (e.g. ``wind/iea15/IEA-15-240-RWT.yaml``) in the checkout.

    Raises
    ------
    ReferenceBladesUnavailable
        If the checkout or the file is missing.
    """
    path = catalogue_dir(repo_root) / relpath
    if not path.is_file():
        raise ReferenceBladesUnavailable(
            f"{relpath} needs the private reference-blades catalogue: {SETUP_HINT}")
    return path


def find_reference_blade(relpath: str, repo_root: Path = KERNEL_ROOT) -> Path | None:
    """Like :func:`reference_blade_file`, but ``None`` when missing (for ``skipif``)."""
    try:
        return reference_blade_file(relpath, repo_root)
    except ReferenceBladesUnavailable:
        return None
