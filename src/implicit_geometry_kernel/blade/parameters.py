"""Named scalar design parameters of a blade, for shape sensitivities.

A parameter is one number among a :class:`~implicit_geometry_kernel.blade.BladeGeometry`'s
inputs, named so a caller can read it, change it and get the changed blade:

* ``"skin_thickness"``, ``"spar_cap_thickness"``, ``"shear_web_thickness"``:
  a constant thickness (metres). A thickness given as a span law or per web
  has no single value and is refused.
* ``"chord[i]"``, ``"twist[i]"``, ``"pitch_axis[i]"``, ``"z[i]"``,
  ``"offset_x[i]"``, ``"offset_y[i]"``: that field of station ``i`` (in span
  order; negative ``i`` counts from the tip). A station field overridden by a
  span table (``chord=``, ``twist=``, ...) is refused, as the station value is
  not what the blade uses.

:func:`blade_family` gives ``p -> blade``, the form
:func:`~implicit_geometry_kernel.mesh.shell.morph.node_jacobian` takes, so
``node_jacobian(mesh, blade_family(geo, "chord[0]"), parameter_value(geo, "chord[0]"))``
is the derivative of every node with respect to the root chord.
"""

from __future__ import annotations

import dataclasses
import re
from numbers import Real
from typing import Any, Callable

_THICKNESS = ("skin_thickness", "spar_cap_thickness", "shear_web_thickness")
_STATION = {
    "chord": ("chord", "chord"),
    "twist": ("twist", "twist"),
    "pitch_axis": ("pitch_axis", "pitch_axis"),
    "z": ("z", None),
    "offset_x": ("offset", "offset"),
    "offset_y": ("offset", "offset"),
}
_PATTERN = re.compile(r"^([a-z_]+)\[(-?\d+)\]$")


def _station(inputs: dict[str, Any], field: str, index: int) -> tuple[list[Any], int]:
    stations = sorted(inputs["stations"], key=lambda s: s.z)
    try:
        k = range(len(stations))[index]
    except IndexError:
        raise ValueError(f"no station {index}: the blade has {len(stations)}") from None
    override = _STATION[field][1]
    if override is not None and inputs.get(override) is not None:
        raise ValueError(f"{field}[{index}] is overridden by the blade's {override!r} span table")
    return stations, k


def _get(inputs: dict[str, Any], name: str) -> float:
    if name in _THICKNESS:
        v = inputs[name]
        if not isinstance(v, Real):
            raise ValueError(f"{name} is a span law or per-member list, not one number")
        return float(v)
    m = _PATTERN.match(name)
    if not m or m.group(1) not in _STATION:
        raise ValueError(f"unknown blade parameter {name!r}; see available_parameters()")
    field, index = m.group(1), int(m.group(2))
    stations, k = _station(inputs, field, index)
    st = stations[k]
    if field == "offset_x":
        return float(st.offset[0])
    if field == "offset_y":
        return float(st.offset[1])
    return float(getattr(st, field))


def _set(inputs: dict[str, Any], name: str, value: float) -> dict[str, Any]:
    _get(inputs, name)  # validates
    out = dict(inputs)
    if name in _THICKNESS:
        out[name] = float(value)
        return out
    m = _PATTERN.match(name)
    assert m is not None
    field, index = m.group(1), int(m.group(2))
    stations, k = _station(inputs, field, index)
    st = stations[k]
    if field == "offset_x":
        new = dataclasses.replace(st, offset=(float(value), float(st.offset[1])))
    elif field == "offset_y":
        new = dataclasses.replace(st, offset=(float(st.offset[0]), float(value)))
    else:
        new = dataclasses.replace(st, **{field: float(value)})
    stations[k] = new
    out["stations"] = stations
    return out


def available_parameters(geo: Any) -> list[str]:
    """Every parameter name that :func:`parameter_value` accepts on ``geo``."""
    names = []
    for name in _THICKNESS:
        try:
            _get(geo.inputs, name)
        except ValueError:
            continue
        names.append(name)
    for i in range(len(geo.stations)):
        for field in _STATION:
            try:
                _get(geo.inputs, f"{field}[{i}]")
            except ValueError:
                continue
            names.append(f"{field}[{i}]")
    return names


def parameter_value(geo: Any, name: str) -> float:
    """The current value of parameter ``name`` on ``geo``."""
    return _get(geo.inputs, name)


def with_parameter(geo: Any, name: str, value: float) -> Any:
    """A new blade with parameter ``name`` set to ``value`` and every other input unchanged.

    The value is replaced in ``geo.definition`` (decision 0054) and the new record built.

    The new blade keeps the kind of each of ``geo``'s span laws (``geo.span_law_interp``):
    with ``span_interp="auto"`` the choice between PCHIP and linear depends on the knot
    values, and a step that re-ran it could change a law's kind and make the blade jump
    in the parameter (BG-117). A smooth law whose moved knots fail the sampling check is
    still built; its report is in the new blade's ``span_sampling_reports``.
    """
    inputs = _set(geo.inputs, name, value)
    if inputs.get("span_interp", "auto") == "auto":
        laws = {k: v for k, v in getattr(geo, "span_law_interp", {}).items() if k != "airfoil"}
        inputs["span_law_kinds"] = {**(inputs.get("span_law_kinds") or {}), **laws}
    return type(geo)(geo.definition.replace(**inputs))


def blade_family(geo: Any, name: str) -> Callable[[float], Any]:
    """``p -> with_parameter(geo, name, p)``, checked once for ``name``."""
    _get(geo.inputs, name)
    return lambda p: with_parameter(geo, name, p)


__all__ = ["available_parameters", "blade_family", "parameter_value", "with_parameter"]
