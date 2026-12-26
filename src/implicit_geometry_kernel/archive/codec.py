"""Encode kernel objects as JSON plus NumPy arrays, and decode them again (decision 0047).

The codec turns a value into JSON types and a table of arrays:

=============================  ==================================================
Value                          Encoded as
=============================  ==================================================
``None``, bool, int, str        itself
float                           itself; ``{"__float__": "nan" | "inf" | "-inf"}``
list                            a JSON list
tuple                           ``{"__tuple__": [...]}`` (a long numeric tuple:
                                ``{"__tuple_array__": key}``)
dict                            ``{"__map__": [[key, value], ...]}`` (any keys)
NumPy array or scalar           ``{"__array__": key}`` / its Python value
dataclass of the kernel         ``{"__class__": "module:Name", "state": {...}}``
other object of the kernel      the same, with its ``__dict__`` as the state
named tuple of the kernel       ``{"__class__": ..., "items": [...]}``
the same kernel object again    ``{"__ref__": n}`` (with ``share=True``; the first
                                one carries ``"__id__": n``)
=============================  ==================================================

With ``share=True`` (archive schema 2) a kernel object met more than once is written
once and referred to after, so a blade whose span laws share one outer shape stores
it once and loads with the sharing kept. The recipe digest encodes without sharing,
so it does not depend on which objects happen to be shared.

Objects are restored without calling their constructors: the state is put back as
it was saved, so a loaded aerofoil holds the same samples, whatever SciPy is
installed. Only classes defined in ``implicit_geometry_kernel`` are encoded or
loaded; anything else (a callable, a foreign class) raises :class:`ArchiveError`,
so an archive cannot name code to run.
"""

from __future__ import annotations

import dataclasses
import importlib
import math
from typing import Any, Callable

import numpy as np

__all__ = ["ArchiveError", "Decoder", "Encoder"]

_PACKAGE = "implicit_geometry_kernel"
_TUPLE_ARRAY_MIN = 32


class ArchiveError(ValueError):
    """A value cannot be archived, or an archive cannot be read."""


def _own_class(cls: type) -> bool:
    return cls.__module__ == _PACKAGE or cls.__module__.startswith(_PACKAGE + ".")


class Encoder:
    """Turns values into JSON types; arrays are kept in :attr:`arrays` under keys."""

    def __init__(self, skip: Callable[[Any, str], bool] | None = None, *, share: bool = False) -> None:
        self.arrays: dict[str, np.ndarray] = {}
        self._active: set[int] = set()
        self._skip = skip
        self._share = share
        self._written: dict[int, tuple[int, Any]] = {}  # id -> (ref number, the object, kept alive)

    def _array(self, arr: np.ndarray) -> str:
        if arr.dtype.hasobject:
            raise ArchiveError("object arrays cannot be archived")
        key = f"a{len(self.arrays):06d}"
        self.arrays[key] = np.ascontiguousarray(arr)
        return key

    def encode(self, value: Any, where: str = "$") -> Any:
        if value is None or isinstance(value, (bool, str)):
            return value
        if isinstance(value, (int, np.integer)) and not isinstance(value, np.bool_):
            return int(value)
        if isinstance(value, (float, np.floating)):
            v = float(value)
            return v if math.isfinite(v) else {"__float__": repr(v)}
        if isinstance(value, np.bool_):
            return bool(value)
        if isinstance(value, np.ndarray):
            return {"__array__": self._array(value)}
        if isinstance(value, (list, tuple, dict)) or dataclasses.is_dataclass(value) or hasattr(value, "__dict__"):
            if id(value) in self._active:
                raise ArchiveError(f"{where}: a reference cycle cannot be archived")
            self._active.add(id(value))
            try:
                return self._container(value, where)
            finally:
                self._active.discard(id(value))
        raise ArchiveError(f"{where}: a {type(value).__qualname__} cannot be archived")

    def _container(self, value: Any, where: str) -> Any:
        if isinstance(value, list):
            return [self.encode(v, f"{where}[{i}]") for i, v in enumerate(value)]
        if isinstance(value, tuple) and not hasattr(value, "_fields"):
            if len(value) >= _TUPLE_ARRAY_MIN and all(
                    isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, (bool, np.bool_))
                    for v in value):
                arr = np.asarray(value)
                return {"__tuple_array__": self._array(arr)}
            return {"__tuple__": [self.encode(v, f"{where}[{i}]") for i, v in enumerate(value)]}
        if isinstance(value, dict):
            return {"__map__": [[self.encode(k, f"{where}.key"), self.encode(v, f"{where}[{k!r}]")]
                                for k, v in value.items()]}
        cls = type(value)
        if isinstance(value, tuple):  # a named tuple
            if not _own_class(cls):
                raise ArchiveError(f"{where}: {cls.__module__}.{cls.__qualname__} is not a kernel class")
            return {"__class__": f"{cls.__module__}:{cls.__qualname__}",
                    "items": [self.encode(v, f"{where}[{i}]") for i, v in enumerate(value)]}
        if isinstance(value, type) or callable(value) and not dataclasses.is_dataclass(value):
            raise ArchiveError(f"{where}: a callable ({cls.__qualname__}) cannot be archived; "
                               "pass the values it would return instead")
        if not _own_class(cls):
            raise ArchiveError(f"{where}: {cls.__module__}.{cls.__qualname__} is not a kernel class")
        ref = None
        if self._share:
            if id(value) in self._written:
                return {"__ref__": self._written[id(value)][0]}
            ref = len(self._written)
            self._written[id(value)] = (ref, value)
        if dataclasses.is_dataclass(value):
            names = [f.name for f in dataclasses.fields(value)]
            state = {n: getattr(value, n) for n in names}
            extra = {k: v for k, v in getattr(value, "__dict__", {}).items() if k not in state}
            state.update(extra)
        else:
            state = dict(vars(value))
        out: dict[str, Any] = {}
        for k, v in state.items():
            if self._skip is not None and self._skip(value, k):
                out[k] = None  # left out on purpose; restored as None
                continue
            out[k] = self.encode(v, f"{where}.{k}")
        encoded: dict[str, Any] = {"__class__": f"{cls.__module__}:{cls.__qualname__}", "state": out}
        if ref is not None:
            encoded["__id__"] = ref
        return encoded


class Decoder:
    """Reverses :class:`Encoder` given its JSON and its arrays."""

    def __init__(self, arrays: dict[str, np.ndarray]) -> None:
        self.arrays = arrays
        self._objects: dict[int, Any] = {}

    def decode(self, data: Any) -> Any:
        if data is None or isinstance(data, (bool, int, float, str)):
            return data
        if isinstance(data, list):
            return [self.decode(v) for v in data]
        if not isinstance(data, dict) or len(data) not in (1, 2, 3):
            raise ArchiveError(f"unexpected archive value {data!r:.80}")
        if "__float__" in data:
            return float(data["__float__"])
        if "__array__" in data:
            return self._get(data["__array__"])
        if "__tuple_array__" in data:
            return tuple(self._get(data["__tuple_array__"]).tolist())
        if "__tuple__" in data:
            return tuple(self.decode(v) for v in data["__tuple__"])
        if "__ref__" in data:
            try:
                return self._objects[int(data["__ref__"])]
            except KeyError:
                raise ArchiveError(f"the archive refers to object {data['__ref__']!r} before writing it") from None
        if "__map__" in data:
            return {self.decode(k): self.decode(v) for k, v in data["__map__"]}
        if "__class__" in data:
            cls: Any = _load_class(str(data["__class__"]))
            if "items" in data:
                return cls(*(self.decode(v) for v in data["items"]))
            obj = cls.__new__(cls)
            if "__id__" in data:
                self._objects[int(data["__id__"])] = obj
            for k, v in data.get("state", {}).items():
                object.__setattr__(obj, k, self.decode(v))
            return obj
        raise ArchiveError(f"unexpected archive value {data!r:.80}")

    def _get(self, key: str) -> np.ndarray:
        try:
            return self.arrays[key]
        except KeyError:
            raise ArchiveError(f"the archive has no array {key!r}") from None


def _load_class(name: str) -> type:
    module, _, qual = name.partition(":")
    if not (module == _PACKAGE or module.startswith(_PACKAGE + ".")):
        raise ArchiveError(f"{name!r} is not a kernel class; refusing to load it")
    try:
        obj: Any = importlib.import_module(module)
        for part in qual.split("."):
            obj = getattr(obj, part)
    except (ImportError, AttributeError) as exc:
        raise ArchiveError(f"this kernel has no class {name!r} (saved by another version?)") from exc
    if not isinstance(obj, type) or not _own_class(obj):
        raise ArchiveError(f"{name!r} is not a kernel class")
    return obj
