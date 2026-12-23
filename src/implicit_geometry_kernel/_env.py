"""Environment settings of the kernel: ``IGK_<NAME>``, with the old ``SECTION_GEOMETRY_<NAME>`` for one release.

Standard library only, so any layer may import it.
"""

from __future__ import annotations

import os
import warnings

PREFIX = "IGK_"
"""Prefix of every environment variable the kernel reads."""
OLD_PREFIX = "SECTION_GEOMETRY_"
"""The old prefix (the package's earlier name); still read with a warning until 0.9.18."""


def env_source(name: str) -> tuple[str, str] | None:
    """The variable that sets ``name`` and its value: ``IGK_<name>``, else the old name (with a warning), else ``None``."""
    value = os.environ.get(PREFIX + name)
    if value is not None:
        return PREFIX + name, value
    old = os.environ.get(OLD_PREFIX + name)
    if old is not None:
        warnings.warn(
            f"the environment variable {OLD_PREFIX}{name} is deprecated; set {PREFIX}{name}. "
            f"{OLD_PREFIX}{name} is ignored from 0.9.18",
            DeprecationWarning,
            stacklevel=3,
        )
        return OLD_PREFIX + name, old
    return None


def env_setting(name: str, default: str) -> str:
    """The value of ``IGK_<name>``, else of the old ``SECTION_GEOMETRY_<name>`` (with a warning), else ``default``."""
    source = env_source(name)
    return default if source is None else source[1]


def env_flag(name: str) -> bool:
    """Whether ``IGK_<name>`` (or the old name) is ``1``, ``true`` or ``yes``."""
    return env_setting(name, "0").strip().lower() in {"1", "true", "yes"}
