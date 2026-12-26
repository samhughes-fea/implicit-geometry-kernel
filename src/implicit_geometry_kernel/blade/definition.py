"""The blade definition record: everything a blade is built from, as one value (decision 0054).

A :class:`BladeDefinition` stands between every input and the loft. It holds the
arguments of :class:`~implicit_geometry_kernel.blade.BladeGeometry` by name, in the
constructor's order and with its defaults, and nothing computed from them:

* ``BladeGeometry(definition)`` builds the blade, and the keyword form
  ``BladeGeometry(stations, layout, skin_thickness, ...)`` compiles its arguments to a
  definition first, so both take one constructor body (plan row BD3);
* ``blade.definition`` gives the record back, and two blades built from equal records
  are the same blade;
* the recipe digest and the archive (decision 0047) encode the record's arguments, and
  :func:`~implicit_geometry_kernel.blade.with_parameter` replaces one value in it
  (decision 0045).

The record is frozen: a field cannot be reassigned, and :meth:`BladeDefinition.replace`
returns a new record. Values are kept as given, not copied, so a caller who changes a
list after building a blade changes the record too; give tuples. Equality compares
values, not identities: arrays by shape, dtype and content, records and kernel objects
field by field, and a function (a span law given as a callable) only as itself.
:meth:`BladeDefinition.callable_laws` names the fields that hold a function, which the
archive cannot store (decision 0054, rule 5).

The record is provisional (U5): rows BD4 and BD5 move the file readers and the windIO
writer onto it, and BD6 promotes it to stable once the windIO round trip passes.
"""

from __future__ import annotations

import dataclasses
import functools
import types
from dataclasses import dataclass
from typing import Any, Mapping

import numpy as np

__all__ = ["BladeDefinition"]


@dataclass(frozen=True, eq=False)
class BladeDefinition:
    """The arguments a blade is built from, as one frozen, comparable value.

    The fields are the parameters of
    :class:`~implicit_geometry_kernel.blade.BladeGeometry`, with the same names, order,
    defaults and meanings (see that class for each). ``stations``, ``layout`` and
    ``skin_thickness`` are required. Nothing is checked here: the loft checks the values
    when it builds, so an invalid record raises where an invalid keyword call does.

    Examples
    --------
    >>> from implicit_geometry_kernel.blade import Airfoil, BladeDefinition, BladeGeometry, Station
    >>> foil = Airfoil.naca4("0012")
    >>> d = BladeDefinition(stations=(Station(0.0, 1.0, foil), Station(5.0, 0.6, foil)),
    ...                     layout="2D-F-LC-0R", skin_thickness=0.004, pitch_axis=0.3)
    >>> BladeGeometry(d).definition == d
    True
    >>> d.replace(skin_thickness=0.005) == d
    False
    """

    stations: Any
    layout: Any
    skin_thickness: Any
    spar_cap_thickness: Any = 0.0
    shear_web_thickness: Any = 0.0
    web_positions: Any = None
    web_offsets: Any = None
    n_airfoil_points: int = 161
    chord: Any = None
    twist: Any = None
    pitch_axis: Any = None
    offset: Any = None
    cap_windows: Any = None
    transverse: Any = ()
    stringers: Any = ()
    ply_drops: Any = ()
    merge_cap_and_skin: bool = False
    region_graph: Any = None
    tip_closure: Any = None
    airfoil_morph: str = "auto"
    web_x_from_pitch: Any = None
    cap_x_from_pitch: Any = None
    twist_sense: str = "nose_up"
    cap_edge_reference: str = "midplane"
    web_tilt_deg: Any = None
    web_tilt_anchor: str = "chord"
    wall_reference: str = "mid"
    span_interp: str = "auto"
    span_sampling: str = "raise"
    span_rtol: float = 5e-3
    trailing_edge: Any = None
    trailing_edge_depth: Any = None
    trailing_edge_ply_thickness: float = 1.0e-3
    span_law_kinds: Any = None

    @classmethod
    def field_names(cls) -> tuple[str, ...]:
        """The field names, in the constructor's order.

        Returns
        -------
        tuple of str
            One name per :class:`~implicit_geometry_kernel.blade.BladeGeometry` argument.
        """
        return tuple(f.name for f in dataclasses.fields(cls))

    def arguments(self) -> dict[str, Any]:
        """The record as constructor arguments, by name (a new dictionary, values not copied).

        Returns
        -------
        dict
            ``BladeGeometry(**definition.arguments())`` builds the same blade as
            ``BladeGeometry(definition)``.
        """
        return {name: getattr(self, name) for name in self.field_names()}

    def replace(self, **changes: Any) -> "BladeDefinition":
        """A new record with ``changes`` applied; this one is unchanged.

        Parameters
        ----------
        **changes
            Fields to replace, by name.

        Returns
        -------
        BladeDefinition
            The changed record.

        Raises
        ------
        TypeError
            If a name is not a field.
        """
        unknown = sorted(set(changes) - set(self.field_names()))
        if unknown:
            raise TypeError(f"unknown BladeDefinition fields: {unknown}")
        return dataclasses.replace(self, **changes)

    def callable_laws(self) -> tuple[str, ...]:
        """The fields that hold a function (a span law given as a callable).

        Such a record builds a blade but cannot be archived: the archive stores values,
        never code (decision 0047), and refuses it by the field's name.

        Returns
        -------
        tuple of str
            Field names, in the constructor's order; empty when the record is plain data.
        """
        return tuple(name for name in self.field_names() if _holds_callable(getattr(self, name)))

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, BladeDefinition):
            return NotImplemented
        return all(_same(getattr(self, n), getattr(other, n)) for n in self.field_names())

    __hash__ = None  # type: ignore[assignment]  # arrays and lists are not hashable


def _holds_callable(value: Any, _seen: frozenset[int] = frozenset()) -> bool:
    if _is_function(value):
        return True
    if id(value) in _seen:
        return False
    seen = _seen | {id(value)}
    if isinstance(value, Mapping):
        return any(_holds_callable(v, seen) for v in value.values())
    if isinstance(value, (list, tuple)):
        return any(_holds_callable(v, seen) for v in value)
    return False


def _is_function(value: Any) -> bool:
    """A function, method or partial: code, not a kernel record that happens to be callable."""
    return isinstance(value, (types.FunctionType, types.BuiltinFunctionType, types.MethodType,
                              functools.partial))


def _same(a: Any, b: Any) -> bool:
    """Value equality for definition fields (arrays, records, kernel objects, laws)."""
    if a is b:
        return True
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        if not (isinstance(a, np.ndarray) and isinstance(b, np.ndarray)):
            return False
        return a.shape == b.shape and a.dtype == b.dtype and bool(np.array_equal(a, b, equal_nan=a.dtype.kind in "fc"))
    if type(a) is not type(b):
        if isinstance(a, (int, float, np.number)) and isinstance(b, (int, float, np.number)) \
                and not isinstance(a, bool) and not isinstance(b, bool):
            return bool(a == b)
        return False
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    if isinstance(a, Mapping):
        return a.keys() == b.keys() and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, float):
        return a == b or (a != a and b != b)
    if isinstance(a, (bool, int, str, bytes, complex, np.number, type(None))):
        return bool(a == b)
    if _is_function(a):
        return False  # a law given as code equals only itself
    if dataclasses.is_dataclass(a):
        return all(_same(getattr(a, f.name), getattr(b, f.name)) for f in dataclasses.fields(a))
    state_a, state_b = getattr(a, "__dict__", None), getattr(b, "__dict__", None)
    if isinstance(state_a, dict) and isinstance(state_b, dict):
        return _same(state_a, state_b)
    return bool(a == b)
