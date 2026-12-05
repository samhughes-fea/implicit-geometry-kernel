"""A whole blade from a windIO 2.x file: its outer shape, then its structure.

windIO (the WISDEM / IEA ontology) stores a blade as ``components.blade``: a
``reference_axis`` (``x`` prebend, ``y`` sweep, ``z`` span, each a ``grid`` /
``values`` table over the non-dimensional span ``s``), an ``outer_shape`` (chord,
twist in degrees, ``section_offset_y`` (the pitch axis in metres from the leading
edge) and the aerofoil at each ``spanwise_position``) and a ``structure`` (webs and
layers on ``nd_arc``). The aerofoil coordinates are in the file's top-level
``airfoils`` list.

:func:`read_windio_outer_shape` turns the outer shape into ``Station`` objects and
span tables over ``z``. :func:`blade_from_windio` (also
:meth:`BladeGeometry.from_windio`) builds the blade: by default with the layout, web
feet, cap windows, wall regions, transverse members and gauges the file's
``structure`` gives, or with a :class:`~implicit_geometry_kernel.blade.concepts.BladeConcept`
placed in the file's outer mould line instead.

Twist. windIO's twist is the kernel's theta (R1.3): positive turns the leading edge
towards the pressure side. ``BladeGeometry`` takes it with ``twist_sense="nose_down"``
(decision 0027).

Only windIO 2.x is read. A 1.x file (``outer_shape_bem``) is refused with a message;
convert it with windIO's own converter first. A file that names an aerofoil without
coordinates is refused too: the reader never invents a section.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.airfoil import Airfoil
from implicit_geometry_kernel.blade.stations import Station

#: The windIO major versions this reader takes.
WINDIO_MAJOR_VERSIONS = ("2",)

#: Floor on the pitch axis as a chord fraction (and 1 minus the ceiling). windIO's
#: ``section_offset_y`` can put the pitch axis at the leading edge of a root cylinder;
#: the loft needs it inside the section.
PITCH_AXIS_CLIP = 0.05

#: Skin, cap and web gauge floors in metres, used where the file gives no layer.
SKIN_FLOOR = 0.0025
CAP_FLOOR = 0.005
WEB_FLOOR = 0.004

Table = tuple[np.ndarray, np.ndarray]


@dataclass(frozen=True)
class WindIOOuterShape:
    """The outer shape of a windIO blade, on the kernel's span coordinate ``z``.

    ``stations`` are the file's aerofoil positions (twist as windIO gives it, the
    kernel's theta). ``chord``, ``twist``, ``pitch_axis`` (a chord fraction) and
    ``offset`` (``(sweep, prebend)`` per row) are ``(z, values)`` tables on the
    file's own grids. ``z_of_s`` maps windIO's non-dimensional span to ``z``: column
    0 is ``s``, column 1 is ``z``.
    """

    name: str
    version: str
    stations: tuple[Station, ...]
    chord: Table
    twist: Table
    pitch_axis: Table
    offset: Table
    z_of_s: np.ndarray

    def span_tables(self) -> dict[str, Any]:
        """The span tables as ``BladeGeometry`` keyword arguments."""
        return {"chord": self.chord, "twist": self.twist, "pitch_axis": self.pitch_axis,
                "offset": self.offset}


def read_windio_document(source: str | Path | Mapping[str, Any]) -> dict[str, Any]:
    """The windIO document at ``source`` (a path), or ``source`` itself (a mapping).

    Reading a file needs PyYAML (``pip install "implicit-geometry-kernel[reference]"``).
    """
    if isinstance(source, Mapping):
        return dict(source)
    try:
        import yaml
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError(
            'reading a windIO file needs PyYAML: pip install "implicit-geometry-kernel[reference]"'
        ) from exc
    path = Path(source)
    doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(doc, Mapping):
        raise ValueError(f"{path} is not a windIO document")
    out = dict(doc)
    out.setdefault("name", path.stem)
    return out


def _label(doc: Mapping[str, Any]) -> str:
    return str(doc.get("name", "windIO document"))


def _blade(doc: Mapping[str, Any]) -> Mapping[str, Any]:
    try:
        return doc["components"]["blade"]
    except (KeyError, TypeError):
        raise ValueError(f"{_label(doc)} has no components.blade") from None


def windio_version(doc: Mapping[str, Any]) -> str:
    """The document's windIO version, refusing anything but 2.x."""
    blade = _blade(doc)
    version = str(doc.get("windIO_version", "")).strip()
    if "outer_shape_bem" in blade or version.startswith("1"):
        raise ValueError(
            f"{_label(doc)} is windIO 1.x (outer_shape_bem); only windIO 2.x is read. "
            "Convert it with windIO's v1-to-v2 converter first.")
    if "outer_shape" not in blade:
        raise ValueError(f"{_label(doc)} has no components.blade.outer_shape")
    if version and version.split(".")[0] not in WINDIO_MAJOR_VERSIONS:
        raise ValueError(f"{_label(doc)} is windIO {version}; only windIO 2.x is read")
    return version or "2"


def _curve(block: Mapping[str, Any]) -> Table:
    return np.asarray(block["grid"], float), np.asarray(block["values"], float)


def _interp(block: Mapping[str, Any], s: float) -> float:
    return float(np.interp(s, *_curve(block)))


def _unique_z(z: np.ndarray, values: np.ndarray) -> Table:
    order = np.argsort(z, kind="stable")
    z, values = z[order], values[order]
    _, idx = np.unique(np.round(z, 12), return_index=True)
    return z[idx], values[idx]


def _z_table(z_of_s: np.ndarray, block: Mapping[str, Any]) -> Table:
    s, values = _curve(block)
    return _unique_z(np.interp(s, z_of_s[:, 0], z_of_s[:, 1]), values)


def _pitch_table(z_of_s: np.ndarray, outer: Mapping[str, Any]) -> Table:
    s_c, chord = _curve(outer["chord"])
    s_p, pitch_m = _curve(outer["section_offset_y"])
    s = np.unique(np.concatenate([s_c, s_p]))
    frac = np.interp(s, s_p, pitch_m) / np.maximum(np.interp(s, s_c, chord), 1e-12)
    frac = np.clip(frac, PITCH_AXIS_CLIP, 1.0 - PITCH_AXIS_CLIP)
    return _unique_z(np.interp(s, z_of_s[:, 0], z_of_s[:, 1]), frac)


def _offset_table(z_of_s: np.ndarray, axis: Mapping[str, Any]) -> Table:
    s_x, prebend = _curve(axis["x"])
    s_y, sweep = _curve(axis["y"])
    s = np.unique(np.concatenate([z_of_s[:, 0], s_x, s_y]))
    xy = np.column_stack([np.interp(s, s_y, sweep), np.interp(s, s_x, prebend)])
    return _unique_z(np.interp(s, z_of_s[:, 0], z_of_s[:, 1]), xy)


def _airfoils(doc: Mapping[str, Any], needed: list[str]) -> dict[str, Airfoil]:
    entries = {str(a.get("name")): a for a in doc.get("airfoils") or []}
    missing = []
    foils: dict[str, Airfoil] = {}
    for name in dict.fromkeys(needed):
        coords = (entries.get(name) or {}).get("coordinates") or {}
        x, y = coords.get("x"), coords.get("y")
        if not x or not y or len(x) != len(y):
            missing.append(name)
            continue
        foils[name] = Airfoil(np.column_stack([np.asarray(x, float), np.asarray(y, float)]), name)
    if missing:
        raise ValueError(
            f"{_label(doc)} names aerofoils with no coordinates: {', '.join(missing)}. "
            "Add their coordinates to the file's airfoils list; the reader does not invent a section.")
    return foils


def read_windio_outer_shape(source: str | Path | Mapping[str, Any]) -> WindIOOuterShape:
    """Stations and span tables of a windIO 2.x blade's outer shape.

    Parameters
    ----------
    source
        A path to a windIO YAML file, or the loaded document.

    Returns
    -------
    WindIOOuterShape
        One ``Station`` per distinct aerofoil position (twist as the file gives it),
        the chord, twist, pitch-axis and offset tables over ``z``, and the ``s`` to
        ``z`` map.

    Raises
    ------
    ValueError
        For a windIO 1.x file, a file with fewer than two aerofoil positions, or an
        aerofoil named without coordinates.
    """
    doc = read_windio_document(source)
    version = windio_version(doc)
    blade = _blade(doc)
    outer = blade["outer_shape"]
    axis = blade["reference_axis"]
    s_grid, z_vals = _curve(axis["z"])
    z_of_s = np.column_stack([s_grid, z_vals])
    rows = list(outer.get("airfoils") or [])
    foils = _airfoils(doc, [str(r["name"]) for r in rows])
    stations: list[Station] = []
    seen: set[float] = set()
    for row in rows:
        s = float(row["spanwise_position"])
        z = float(np.interp(s, s_grid, z_vals))
        key = round(z, 6)
        if key in seen:
            continue
        seen.add(key)
        chord = _interp(outer["chord"], s)
        pitch = float(np.clip(_interp(outer["section_offset_y"], s) / chord,
                              PITCH_AXIS_CLIP, 1.0 - PITCH_AXIS_CLIP))
        stations.append(Station(
            z, chord, foils[str(row["name"])], twist=_interp(outer["twist"], s),
            pitch_axis=pitch, offset=(_interp(axis["y"], s), _interp(axis["x"], s))))
    if len(stations) < 2:
        raise ValueError(
            f"{_label(doc)} has fewer than two aerofoil positions in outer_shape.airfoils, "
            "so it has no outer shape to loft")
    return WindIOOuterShape(
        name=_label(doc), version=version, stations=tuple(stations),
        chord=_z_table(z_of_s, outer["chord"]), twist=_z_table(z_of_s, outer["twist"]),
        pitch_axis=_pitch_table(z_of_s, outer), offset=_offset_table(z_of_s, axis),
        z_of_s=z_of_s)


# ----------------------------------------------------------------------------- gauges
def _sum_tables(tables: list[Mapping[str, Any]]) -> dict[str, np.ndarray] | None:
    if not tables:
        return None
    grid = np.unique(np.concatenate([_curve(t)[0] for t in tables]))
    values = np.zeros_like(grid)
    for table in tables:
        values += np.interp(grid, *_curve(table))
    return {"grid": grid, "values": values}


def _is_core(name: str) -> bool:
    text = name.lower()
    return any(w in text for w in ("foam", "filler", "balsa", "sandwich")) or text.endswith("_core")


def _is_skin_layer(name: str) -> bool:
    key = name.lower()
    if _is_core(key) or key.startswith("dp"):
        return False
    return "shell" in key or "skin" in key or "triax" in key


def _is_cap_layer(name: str) -> bool:
    return "spar_cap" in name.lower()


def _layer_gauge(layers: list[Mapping[str, Any]], keep) -> dict[str, np.ndarray] | None:
    return _sum_tables([layer["thickness"] for layer in layers
                        if not layer.get("web") and not _is_core(str(layer.get("name", "")))
                        and keep(str(layer.get("name", "")))])


def _web_gauge(layers: list[Mapping[str, Any]]) -> dict[str, np.ndarray] | None:
    by_web: dict[str, list] = {}
    for layer in layers:
        web = layer.get("web")
        if not web or _is_core(str(layer.get("name", ""))):
            continue
        by_web.setdefault(str(web), []).append(layer["thickness"])
    summed = [t for t in (_sum_tables(v) for v in by_web.values()) if t is not None]
    if not summed:
        return None
    grid = np.unique(np.concatenate([t["grid"] for t in summed]))
    stacked = np.column_stack([np.interp(grid, t["grid"], t["values"]) for t in summed])
    return {"grid": grid, "values": stacked.max(axis=1)}


def _gauge_law(table: dict[str, np.ndarray] | None, z_of_s: np.ndarray, floor: float):
    def gauge(z: float) -> float:
        if table is None:
            return floor
        s = float(np.interp(z, z_of_s[:, 1], z_of_s[:, 0]))
        return max(floor, float(np.interp(s, table["grid"], table["values"])))

    return gauge


def windio_gauges(structure: Mapping[str, Any], z_of_s: np.ndarray) -> dict[str, Any]:
    """Skin, spar-cap and shear-web thickness laws of ``z`` from a windIO ``structure``.

    Wall thickness is geometry here: it places each wall's mid-line. Core layers
    (foam, balsa, filler) are left out. Skin layers are the non-web layers named
    ``shell``, ``skin`` or ``triax``; cap layers those named ``spar_cap``; the web
    gauge is the thickest web's layers summed. Missing walls take the floors
    ``SKIN_FLOOR``, ``CAP_FLOOR`` and ``WEB_FLOOR``.
    """
    layers = list(structure.get("layers") or [])
    return {
        "skin_thickness": _gauge_law(_layer_gauge(layers, _is_skin_layer), z_of_s, SKIN_FLOOR),
        "spar_cap_thickness": _gauge_law(_layer_gauge(layers, _is_cap_layer), z_of_s, CAP_FLOOR),
        "shear_web_thickness": _gauge_law(_web_gauge(layers), z_of_s, WEB_FLOOR),
    }


def _layout_from_structure(structure: Mapping[str, Any]):
    from implicit_geometry_kernel.blade.windio import (
        cap_window_table_from_windio_structure,
        web_positions_from_windio_structure,
    )
    from implicit_geometry_kernel.section.layout.cap_placement import CapPlacementRule
    from implicit_geometry_kernel.section.layout.section_layout import SectionLayout

    webs = web_positions_from_windio_structure(structure) or ()
    windows = cap_window_table_from_windio_structure(structure)
    n = len(webs)
    if windows is not None:
        _z, vals = windows
        cap = CapPlacementRule.from_chord_windows(((float(vals[0, 0]), float(vals[0, 1])),))
        family = "B" if n == 0 else "D"
    elif n >= 2:
        cap, family = CapPlacementRule.continuous_box(), "D"
    elif n == 1:
        cap, family = CapPlacementRule.per_web_pads(), "C"
    else:
        cap, family = CapPlacementRule.none(), "A"
    return SectionLayout(web_chord_fracs=tuple(float(f) for f in webs), orientation="flapwise",
                         cap_placement=cap, structural_family=family)


# ----------------------------------------------------------------------------- blade
def blade_from_windio(source: str | Path | Mapping[str, Any], *, concept=None, **kwargs):
    """A ``BladeGeometry`` from a windIO 2.x file (see :meth:`BladeGeometry.from_windio`)."""
    from implicit_geometry_kernel.blade.loft import BladeGeometry
    from implicit_geometry_kernel.blade.topology import WallRegionGraph
    from implicit_geometry_kernel.blade.windio import transverse_members_from_windio
    from implicit_geometry_kernel.blade.windio_arc import (
        cap_side_windows_fn_from_windio_structure,
        web_feet_fn_from_windio_structure,
    )

    doc = read_windio_document(source)
    shape = read_windio_outer_shape(doc)
    structure = _blade(doc).get("structure") or {}
    common: dict[str, Any] = {**shape.span_tables(), "twist_sense": "nose_down",
                              **windio_gauges(structure, shape.z_of_s)}
    if concept is not None:
        common.update(kwargs)
        skin = common.pop("skin_thickness")
        return BladeGeometry.from_concept(concept, shape.stations, skin, **common)
    # the outer shape alone, on which the file's arcs are placed (web feet, cap edges)
    oml = BladeGeometry(shape.stations, "0A-LC-0R", SKIN_FLOOR, **shape.span_tables(),
                        twist_sense="nose_down")
    z_of_s = shape.z_of_s
    built: dict[str, Any] = {
        **common,
        "web_positions": web_feet_fn_from_windio_structure(structure, oml, z_of_s),
        "cap_windows": cap_side_windows_fn_from_windio_structure(structure, oml, z_of_s),
        "region_graph": WallRegionGraph.from_windio_structure(structure, z_of_s, geo=oml),
        "transverse": transverse_members_from_windio(structure, z_of_s),
    }
    built.update(kwargs)
    layout = built.pop("layout", None) or _layout_from_structure(structure)
    skin = built.pop("skin_thickness")
    return BladeGeometry(shape.stations, layout, skin, **built)


def layer_extents_from_windio(source: str | Path | Mapping[str, Any], geo, *, zs=None):
    """The file's skin and cap layers placed on ``geo`` as layer extents, and the layers skipped.

    See :func:`~implicit_geometry_kernel.blade.windio_layers.windio_layer_extents`;
    ``geo`` is usually ``blade_from_windio(source)``.
    """
    from implicit_geometry_kernel.blade.windio_layers import windio_layer_extents

    doc = read_windio_document(source)
    shape = read_windio_outer_shape(doc)
    return windio_layer_extents(_blade(doc).get("structure") or {}, geo, shape.z_of_s, zs=zs)


__all__ = [
    "WINDIO_MAJOR_VERSIONS",
    "WindIOOuterShape",
    "blade_from_windio",
    "layer_extents_from_windio",
    "read_windio_document",
    "read_windio_outer_shape",
    "windio_gauges",
    "windio_version",
]
