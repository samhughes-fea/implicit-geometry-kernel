"""Deprecation shims (renamed arguments, fields and module names, deprecated callables) for one release (standard library only, so any layer may import it).

Each shim warns with ``DeprecationWarning`` and names the release that removes
the old name, so callers have one release to move (docs/MIGRATING.md).
"""

from __future__ import annotations

import functools
import threading
import warnings
from typing import Any, Mapping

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


_inside = threading.local()


def _with_note(doc: str | None, use: str, removed_in: str) -> str:
    import inspect

    body = inspect.cleandoc(doc or "")
    return f"{body}\n\n.. deprecated:: 0.9.10\n    Use {use}. Goes in {removed_in}.\n"


def deprecated(*, use: str, removed_in: str, name: str | None = None):
    """Mark a function or class as deprecated: calling it (or building the class) warns.

    The warning names ``use`` and the release ``removed_in`` that removes it. A
    deprecated callable that calls another one warns once, for the outer call.
    """

    def wrap(obj):
        label = name or getattr(obj, "__qualname__", getattr(obj, "__name__", str(obj)))
        message = f"{label} is deprecated; use {use}. It goes in {removed_in}"

        def guard(fn):
            @functools.wraps(fn)
            def inner(*args, **kwargs):
                depth = getattr(_inside, "depth", 0)
                if depth == 0:
                    warnings.warn(message, DeprecationWarning, stacklevel=2)
                _inside.depth = depth + 1
                try:
                    return fn(*args, **kwargs)
                finally:
                    _inside.depth = depth
            return inner

        if isinstance(obj, type):
            setattr(obj, "__init__", guard(obj.__init__))
            for attr, value in list(vars(obj).items()):
                if isinstance(value, classmethod):
                    setattr(obj, attr, classmethod(guard(value.__func__)))
            obj.__doc__ = _with_note(obj.__doc__, use, removed_in)
            return obj
        out = guard(obj)
        out.__doc__ = _with_note(obj.__doc__, use, removed_in)
        return out

    return wrap


def deprecated_exports(module_name: str, table: Mapping[str, tuple[str, ...]], *, removed_in: str):
    """A package ``__getattr__`` serving names that left its ``__all__``, each with a warning.

    ``table`` maps each old public name to ``("module:attribute", use)``: where the
    object lives now and what callers should use instead (docs/u/U5_stability.md,
    tier "internal"). The name keeps working until ``removed_in``; a third entry,
    ``("module:attribute", use, release)``, gives one name its own release.
    """
    import importlib

    def __getattr__(name: str):
        entry = table.get(name)
        if entry is None:
            raise AttributeError(f"module {module_name!r} has no attribute {name!r}")
        target, use, *own = entry
        warnings.warn(
            f"{module_name}.{name} is deprecated; use {use}. It leaves the public API in {own[0] if own else removed_in}",
            DeprecationWarning,
            stacklevel=2,
        )
        home, _, attribute = target.partition(":")
        return getattr(importlib.import_module(home), attribute)

    return __getattr__
