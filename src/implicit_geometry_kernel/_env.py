"""Environment settings of the kernel: ``IGK_<NAME>``.

Standard library only, so any layer may import it.
"""

from __future__ import annotations

import os

PREFIX = "IGK_"
"""Prefix of every environment variable the kernel reads."""


def env_source(name: str) -> tuple[str, str] | None:
    """The variable that sets ``name`` and its value: ``IGK_<name>``, else ``None``."""
    value = os.environ.get(PREFIX + name)
    return None if value is None else (PREFIX + name, value)


def env_setting(name: str, default: str) -> str:
    """The value of ``IGK_<name>``, else ``default``."""
    return os.environ.get(PREFIX + name, default)


def env_flag(name: str) -> bool:
    """Whether ``IGK_<name>`` is ``1``, ``true`` or ``yes``."""
    return env_setting(name, "0").strip().lower() in {"1", "true", "yes"}
