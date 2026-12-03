"""Renamed-argument and renamed-field shims for one deprecation release (standard library only, so any layer may import it).

Each shim warns with ``DeprecationWarning`` and names the release that removes
the old name, so callers have one release to move (docs/MIGRATING.md).
"""

from __future__ import annotations

import functools
import warnings
from typing import Any

_UNSET: Any = object()


def renamed_argument(old: str, new: str, old_value: Any, new_value: Any, *, where: str, removed_in: str, stacklevel: int = 3) -> Any:
    """Return ``new_value``, or ``old_value`` with a warning when only the old name was given.

    ``old_value`` is ``_UNSET`` or ``None`` when the caller did not pass the old name.
    Passing both names is a ``TypeError``.
    """
    if old_value is _UNSET or old_value is None:
        return new_value
    if new_value is not _UNSET and new_value is not None:
        raise TypeError(f"{where}: give {new} or {old}, not both")
    warnings.warn(
        f"{where}({old}=...) is deprecated; pass {new}=... (same value). {old} goes in {removed_in}",
        DeprecationWarning,
        stacklevel=stacklevel,
    )
    return old_value


def renamed_dataclass_field(cls: type, old: str, new: str, *, removed_in: str) -> type:
    """Accept ``old=`` in ``cls(...)`` and read ``obj.old``, both warning, for a field renamed to ``new``."""
    init = getattr(cls, "__init__")
    where = cls.__name__

    @functools.wraps(init)
    def __init__(self, *args, **kwargs):
        if old in kwargs:
            value = kwargs.pop(old)
            kwargs[new] = renamed_argument(old, new, value, kwargs.get(new), where=where, removed_in=removed_in)
        init(self, *args, **kwargs)

    def getter(self):
        warnings.warn(
            f"{where}.{old} is deprecated; read {where}.{new}. {old} goes in {removed_in}",
            DeprecationWarning,
            stacklevel=2,
        )
        return getattr(self, new)

    setattr(cls, "__init__", __init__)
    setattr(cls, old, property(getter, doc=f"Deprecated alias of ``{new}`` (removed in {removed_in})."))
    return cls


def renamed_module_attribute(module_name: str, renames: dict[str, str], *, removed_in: str):
    """A module ``__getattr__`` that serves each old name in ``renames`` with a warning."""
    import sys

    def __getattr__(name: str):
        if name in renames:
            new = renames[name]
            warnings.warn(
                f"{module_name}.{name} is deprecated; use {new}. {name} goes in {removed_in}",
                DeprecationWarning,
                stacklevel=2,
            )
            return getattr(sys.modules[module_name], new)
        raise AttributeError(f"module {module_name!r} has no attribute {name!r}")

    return __getattr__
