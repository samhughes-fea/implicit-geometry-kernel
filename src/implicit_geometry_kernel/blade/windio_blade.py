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

Conventions (decision 0033). The reader converts what files do differently at the
door and says so in :func:`windio_import_report`: which way the file measures
``nd_arc`` on a blunt trailing edge (``"surface"`` or windIO 2's ``"with_base"``,
detected from the anchor widths it gives in metres), each aerofoil's point order,
whether its ``x`` spans the chord (an aerofoil cut short of ``x = 1`` is stretched
to the unit chord), and how its trailing edge is given (closed, open, or with the
base listed as points).
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import warnings

import numpy as np

from implicit_geometry_kernel.blade.airfoil import Airfoil
from implicit_geometry_kernel.blade.stations import Station
from implicit_geometry_kernel.blade.windio_nd import (
    _WHOLE_ARC,
    _apart,
    _gaps,
    _raise_gaps,
    _refuse_missing_values,
    _refuse_part_web_layers,
)
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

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
    0 is ``s``, column 1 is ``z``. ``relative_thickness`` is the file's ``rthick``
    as a ``(z, values)`` table, or ``None`` when the file has none; the loft's bay
    blend follows it (windIO: ``rthick`` governs the aerofoil blend).
    """

    name: str
    version: str
    stations: tuple[Station, ...]
    chord: Table
    twist: Table
    pitch_axis: Table
    offset: Table
    z_of_s: np.ndarray
    relative_thickness: Table | None = None

    def span_tables(self) -> dict[str, Any]:
        """The span tables as ``BladeGeometry`` keyword arguments.

        Returns
        -------
        dict
            Keyword name to ``(z, values)`` table.
        """
        tables = {"chord": self.chord, "twist": self.twist, "pitch_axis": self.pitch_axis,
                  "offset": self.offset}
        if self.relative_thickness is not None:
            tables["relative_thickness"] = self.relative_thickness
        return tables


def read_windio_document(source: str | Path | Mapping[str, Any]) -> dict[str, Any]:
    """The windIO document at ``source`` (a path), or ``source`` itself (a mapping).

    Reading a file needs PyYAML (``pip install "implicit-geometry-kernel[reference]"``).

    Parameters
    ----------
    source : str or pathlib.Path or collections.abc.Mapping
        A path to a windIO YAML file, or an already-read document.

    Returns
    -------
    dict
        The windIO document.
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


def _structure(doc: Mapping[str, Any]) -> Mapping[str, Any]:
    """The blade's ``structure``, refused where a table the reader takes has a missing value (BG-306)."""
    structure = _blade(doc).get("structure") or {}
    _refuse_missing_values(structure)
    return structure


def _refuse_missing_shape_values(outer: Mapping[str, Any], axis: Mapping[str, Any]) -> None:
    """Refuse an outer shape with a missing value in a table the reader takes (BG-306)."""
    gaps = [f"{name}: {gap}" for name, block in (
        *((f"reference_axis {k}", axis.get(k)) for k in "xyz"),
        *((k, outer.get(k)) for k in ("chord", "twist", "section_offset_y", "rthick"))) for gap in _gaps(block)]
    rows = [r.get("spanwise_position", 0.0) for r in outer.get("airfoils") or ()]  # none at all is refused below
    gaps += [f"airfoils spanwise_position: {gap}" for gap in _gaps({"values": rows})]
    _raise_gaps(gaps)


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
    return _apart(np.asarray(block["grid"], float)), np.asarray(block["values"], float)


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


def _note_pitch_clip(frac: np.ndarray, s: np.ndarray) -> None:
    """Emit a ``clamp`` event where the file's pitch axis leaves ``[PITCH_AXIS_CLIP, 1 - PITCH_AXIS_CLIP]``."""
    frac, s = np.atleast_1d(np.asarray(frac, float)), np.atleast_1d(np.asarray(s, float))
    out = (frac < PITCH_AXIS_CLIP) | (frac > 1.0 - PITCH_AXIS_CLIP)
    if np.any(out):
        from implicit_geometry_kernel.provenance import emit_event

        emit_event("clamp", "blade.windio_blade.pitch_axis",
                   f"pitch axis outside [{PITCH_AXIS_CLIP}, {1.0 - PITCH_AXIS_CLIP}] of chord clipped",
                   s=s[out].tolist(), requested=frac[out].tolist(),
                   used=np.clip(frac[out], PITCH_AXIS_CLIP, 1.0 - PITCH_AXIS_CLIP).tolist())


def _pitch_table(z_of_s: np.ndarray, outer: Mapping[str, Any]) -> Table:
    s_c, chord = _curve(outer["chord"])
    s_p, pitch_m = _curve(outer["section_offset_y"])
    s = np.unique(np.concatenate([s_c, s_p]))
    c = np.interp(s, s_c, chord)
    if np.any(c <= 0.0):
        raise ValueError("windIO chord must be positive where the pitch axis is placed")
    frac = np.interp(s, s_p, pitch_m) / c
    _note_pitch_clip(frac, s)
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
    missing, gaps = [], []
    foils: dict[str, Airfoil] = {}
    for name in dict.fromkeys(needed):
        coords = (entries.get(name) or {}).get("coordinates") or {}
        x, y = coords.get("x"), coords.get("y")
        if not x or not y or len(x) != len(y):
            missing.append(name)
            continue
        holes = [f"aerofoil {name!r}, coordinates {k}: {gap}" for k, v in (("x", x), ("y", y))
                 for gap in _gaps({"values": v})]
        if holes:
            gaps += holes
            continue
        foils[name] = Airfoil(np.column_stack([np.asarray(x, float), np.asarray(y, float)]), name)
    if missing:
        raise ValueError(
            f"{_label(doc)} names aerofoils with no coordinates: {', '.join(missing)}. "
            "Add their coordinates to the file's airfoils list; the reader does not invent a section.")
    _raise_gaps(gaps)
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
        For a windIO 1.x file, a file with fewer than two aerofoil positions, an
        aerofoil named without coordinates, or a missing value in a table (BG-306).
    """
    doc = read_windio_document(source)
    version = windio_version(doc)
    blade = _blade(doc)
    outer = blade["outer_shape"]
    axis = blade["reference_axis"]
    _refuse_missing_shape_values(outer, axis)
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
        _note_pitch_clip(np.array([_interp(outer["section_offset_y"], s) / chord]), np.array([s]))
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
        z_of_s=z_of_s,
        relative_thickness=_z_table(z_of_s, outer["rthick"]) if outer.get("rthick") else None)


# ----------------------------------------------------------------------------- import report

@dataclass(frozen=True)
class AirfoilImportNote:
    """How one aerofoil of a windIO file is given, as the reader found it.

    ``point_order`` is ``"suction_first"`` (windIO's own order: trailing edge,
    suction side, leading edge, pressure side) or ``"pressure_first"``; the reader
    takes either. ``x_range`` is the file's smallest and largest ``x``;
    ``rescaled`` is ``True`` when that is not ``(0, 1)`` and the section is
    stretched to the unit chord. ``trailing_edge`` is ``"closed"`` (the two ends
    meet), ``"open"`` (they are ``te_gap`` apart, chord fractions) or ``"listed"``
    (the ends meet, but the last segment on a side runs down a base: a blunt
    trailing edge whose base is given as points, so the end-point gap understates
    it).
    """

    name: str
    point_order: str
    x_range: tuple[float, float]
    rescaled: bool
    trailing_edge: str
    te_gap: float


@dataclass(frozen=True)
class WindIOImportReport:
    """What the windIO reader converted, and why (decision 0033, rule 2).

    ``arc`` is the arc convention the reader uses for this file and its evidence
    (:class:`~implicit_geometry_kernel.blade.windio_arc.ArcConventionEvidence`).
    ``airfoils`` has one note per aerofoil the outer shape uses, file order.
    :meth:`notes` gives one plain line per thing the reader changed or a person
    should know.
    """

    name: str
    version: str
    arc: Any
    airfoils: tuple[AirfoilImportNote, ...]

    def notes(self) -> tuple[str, ...]:
        """One line for each convention converted or worth knowing; empty when none.

        Returns
        -------
        tuple of str
            The lines.
        """
        out = []
        how = "detected from the anchor widths" if self.arc.detected else "the default"
        out.append(f"nd_arc measured {'with the trailing-edge base' if self.arc.convention == 'with_base' else 'along the surfaces only'} ({how}; {self.arc.reason})")
        for a in self.airfoils:
            if a.point_order == "pressure_first":
                out.append(f"{a.name}: points run pressure side first; read in that order")
            if a.rescaled:
                out.append(f"{a.name}: x runs {a.x_range[0]:.5g} to {a.x_range[1]:.5g}; stretched to the unit chord")
            if a.trailing_edge == "listed":
                out.append(f"{a.name}: trailing-edge base given as points; its end-point gap understates it")
        return tuple(out)


def _is_listed_base(p: np.ndarray, first: bool) -> bool:
    from implicit_geometry_kernel.blade.windio_arc import _base_pieces

    if len(p) < 4:
        return False
    return _base_pieces(p if first else p[::-1]) > 0


def _airfoil_note(name: str, x: np.ndarray, y: np.ndarray) -> AirfoilImportNote:
    p = np.column_stack([x, y])
    te = 0.5 * (p[0] + p[-1])
    le = int(np.argmax(np.linalg.norm(p - te, axis=1)))
    first_mean = float(np.mean(p[: le + 1, 1]))
    second_mean = float(np.mean(p[le:, 1]))
    order = "suction_first" if first_mean >= second_mean else "pressure_first"
    x0, x1 = float(np.min(x)), float(np.max(x))
    gap = float(np.linalg.norm(p[0] - p[-1]))
    if gap > 1e-9:
        kind = "open"
    elif _is_listed_base(p, True) or _is_listed_base(p, False):
        kind = "listed"
    else:
        kind = "closed"
    rescaled = abs(x0) > 1e-3 or abs(x1 - 1.0) > 1e-3
    return AirfoilImportNote(name, order, (x0, x1), rescaled, kind, gap)


def windio_import_report(source: str | Path | Mapping[str, Any], *,
                         arc_convention: str = "auto") -> WindIOImportReport:
    """What :func:`blade_from_windio` converts in this file, and why (decision 0033).

    Parameters
    ----------
    source
        A path to a windIO YAML file, or the loaded document.
    arc_convention
        ``"auto"`` (default) detects it from the file
        (:func:`~implicit_geometry_kernel.blade.detect_arc_convention`);
        ``"surface"`` or ``"with_base"`` force it, and the report says so.

    Returns
    -------
    WindIOImportReport
        The conventions found and converted.
    """
    from implicit_geometry_kernel.blade.windio_arc import ArcConventionEvidence

    doc = read_windio_document(source)
    shape = read_windio_outer_shape(doc)
    structure = _structure(doc)
    if arc_convention == "auto":
        arc = _detect(structure, shape)
    else:
        from implicit_geometry_kernel.blade.windio_arc import _check_convention

        arc = ArcConventionEvidence(_check_convention(arc_convention), False, (),
                                    "set by the caller")
    entries = {str(a.get("name")): a for a in doc.get("airfoils") or []}
    used = dict.fromkeys(str(r["name"]) for r in _blade(doc)["outer_shape"].get("airfoils") or [])
    notes = []
    for name in used:
        coords = (entries.get(name) or {}).get("coordinates") or {}
        notes.append(_airfoil_note(name, np.asarray(coords["x"], float), np.asarray(coords["y"], float)))
    return WindIOImportReport(shape.name, shape.version, arc, tuple(notes))


def _oml_blade(shape: WindIOOuterShape, **blend):
    from implicit_geometry_kernel.blade.loft import BladeGeometry

    return BladeGeometry(shape.stations, "0A-LC-0R", SKIN_FLOOR, **{**shape.span_tables(), **blend},
                         twist_sense="nose_down", trailing_edge="pinch")


def _detect(structure: Mapping[str, Any], shape: WindIOOuterShape, oml=None):
    from implicit_geometry_kernel.blade.windio_arc import detect_arc_convention

    return detect_arc_convention(structure, oml if oml is not None else _oml_blade(shape),
                                 shape.z_of_s)


#: The share of the arc under which an open base makes no difference to the arc convention:
#: half of it, the most an arc moves by, is lost in an arc written to three decimals.
_BASE_SEEN = 1e-3


def _resolve_convention(arc_convention: str, structure, shape, oml) -> str:
    from implicit_geometry_kernel.blade.windio_arc import _check_convention, widest_base

    if arc_convention == "auto":
        oml = oml if oml is not None else _oml_blade(shape)
        found = _detect(structure, shape, oml)
        if not found.detected and (structure.get("webs") or structure.get("layers")):
            z, base, share = widest_base(oml)
            if share > _BASE_SEEN:
                warnings.warn(
                    "no width in metres in the file shows whether its arcs (nd_arc) count the base of the "
                    f"open trailing edge, so arc_convention={found.convention!r} is assumed: arc 0 is the corner "
                    "of the suction side. windIO's schema starts the arc at the middle of the base; that "
                    f"would move webs and layers by up to half a base, {0.5e3 * base:.3g} mm at z = {z:.4g} m. "
                    'Pass arc_convention="surface" or "with_base" to settle it (BG-287)',
                    UserWarning, stacklevel=4,
                )
        return found.convention

    return _check_convention(arc_convention)


def _anchor_source(source: str) -> str:
    from implicit_geometry_kernel.blade.windio_planes import ANCHOR_SOURCES

    if source not in ANCHOR_SOURCES:
        raise ValueError(f"anchor_source must be one of {', '.join(map(repr, ANCHOR_SOURCES))}; got {source!r}")
    return source


def _placed_anchors(structure, geo, z_of_s, *, anchor_source: str, arc_convention: str):
    """``structure`` with the arcs its planes give, if they are asked for, and those a width in metres gives."""
    from implicit_geometry_kernel.blade.windio_arc import resolve_arc_widths
    from implicit_geometry_kernel.blade.windio_planes import arcs_from_planes

    if anchor_source == "planes":
        structure = arcs_from_planes(structure, geo, z_of_s, arc_convention=arc_convention)
    return resolve_arc_widths(structure, geo, z_of_s, arc_convention=arc_convention)


def _warn_where_webs_leave_their_planes(structure, shape, oml, arc_convention: str, anchor_source: str) -> None:
    """Say where the file's web tables fit its web planes better in another reading; nothing is read differently."""
    from implicit_geometry_kernel.blade.windio_planes import web_plane_evidence

    if not any("plane_intersection" in a for a in structure.get("anchors") or ()):
        return
    smooth = _oml_blade(shape, airfoil_morph="pchip", relative_thickness=None, span_sampling="flag")
    found = web_plane_evidence(structure, (oml, smooth), shape.z_of_s, arc_convention=arc_convention)
    if found is None or not found.disagrees:
        return
    sign, side = found.best
    how = [text for text, on in (("arc 0 is at the pressure side's trailing edge, not the suction side's", side == "pressure"),
                                 ("the webs lean by the twist with its sign turned", sign < 0)) if on]
    warnings.warn(
        f"the web tables (nd_arc) and the web planes (plane_intersection) of {', '.join(map(repr, found.webs))} do not "
        f"describe the same webs: the lean differs by {found.misfit[1, 'suction']:.2g} degrees rms over {found.rows} rows. "
        f"These tables fit this file's planes better if {' and '.join(how)} ({found.misfit[found.best]:.2g} degrees). "
        "That is inferred from the fit; the file does not say it, and its planes could be wrong instead. The webs are placed by the "
        + ('planes, as anchor_source="planes" asks' if anchor_source == "planes" else
           'tables, as windIO defines them; anchor_source="planes" places them by the planes'),
        UserWarning, stacklevel=4,
    )


# ----------------------------------------------------------------------------- gauges
def _sum_tables(tables: list[Mapping[str, Any]]) -> dict[str, np.ndarray] | None:
    """The tables added, each counted only over its own grid (a windIO layer exists
    only there, BG-181): a table that starts or ends inside the others' span steps
    to zero over ``DEFAULT_TOLERANCES.parameter`` of the span fraction."""
    if not tables:
        return None
    curves = [_curve(t) for t in tables]
    lo = min(float(g[0]) for g, _ in curves)
    hi = max(float(g[-1]) for g, _ in curves)
    eps = DEFAULT_TOLERANCES.parameter
    knots = [g for g, _ in curves]
    knots += [np.array([g[0] - eps]) for g, _ in curves if g[0] > lo]
    knots += [np.array([g[-1] + eps]) for g, _ in curves if g[-1] < hi]
    grid = np.unique(np.concatenate(knots))
    values = np.zeros_like(grid)
    for g, v in curves:
        values += np.interp(grid, g, v, left=0.0, right=0.0)
    return {"grid": grid, "values": values}


def _max_tables(tables: list[dict[str, np.ndarray] | None]) -> dict[str, np.ndarray] | None:
    """The largest of the tables at every point of their grids together."""
    live = [t for t in tables if t is not None]
    if not live:
        return None
    grid = np.unique(np.concatenate([np.asarray(t["grid"], float) for t in live]))
    stacked = np.column_stack([np.interp(grid, t["grid"], t["values"], left=0.0, right=0.0)
                               for t in live])
    return {"grid": grid, "values": stacked.max(axis=1)}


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


def _web_tables(layers: list[Mapping[str, Any]],
                web_names: tuple[str, ...]) -> dict[str, dict[str, np.ndarray] | None]:
    """Each listed web's layers summed, its core included (BG-275).

    A web is one wall: its sandwich core is a layer of that wall, not a region of
    its own as a skin panel's core is, and ``windio_layer_extents`` places every
    layer of a listed web on it. Counting the same layers here makes each web's
    geometry as thick as its layers. A layer whose web is not listed is placed
    nowhere and counts nowhere."""
    by_web: dict[str, list] = {name: [] for name in web_names}
    for layer in layers:
        web = layer.get("web")
        if web and str(web) in by_web:
            by_web[str(web)].append(layer["thickness"])
    return {name: _sum_tables(v) for name, v in by_web.items()}


def _webs_le_to_te(structure: Mapping[str, Any]) -> tuple[str, ...] | None:
    """The file's web names in the order the blade's layout holds its webs
    (leading to trailing edge by span-median chord fraction), or ``None`` where
    the reader builds no web positions from the file."""
    from implicit_geometry_kernel.blade.windio_nd import (
        _anchors_by_name,
        _median_chord_frac,
        _web_start_end,
        web_positions_from_windio_structure,
    )

    if web_positions_from_windio_structure(structure) is None:
        return None
    anchors = _anchors_by_name(structure)
    webs = [w for w in (structure.get("webs") or ()) if isinstance(w, Mapping)]
    keyed = [(_median_chord_frac(*_web_start_end(w, anchors)), str(w.get("name"))) for w in webs]
    return tuple(name for _frac, name in sorted(keyed))


def _web_gauge_law(structure: Mapping[str, Any], layers: list[Mapping[str, Any]],
                   z_of_s: np.ndarray):
    """Each web's own gauge, in the layout's web order: a tuple at every ``z``.

    Where the file's webs give no positions the blade has no webs from the file,
    and the gauge is the thickest web's, one value."""
    names = tuple(str(w.get("name")) for w in (structure.get("webs") or ())
                  if isinstance(w, Mapping))
    tables = _web_tables(layers, names)
    order = _webs_le_to_te(structure)
    if not order or len(set(order)) != len(order):
        return _gauge_law(_max_tables(list(tables.values())), z_of_s, WEB_FLOOR)
    laws = [_gauge_law(tables[name], z_of_s, WEB_FLOOR) for name in order]

    def gauge(z: float) -> tuple[float, ...]:
        return tuple(law(z) for law in laws)

    return gauge


def _gauge_law(table: dict[str, np.ndarray] | None, z_of_s: np.ndarray, floor: float):
    def gauge(z: float) -> float:
        if table is None:
            return floor
        s = float(np.interp(z, z_of_s[:, 1], z_of_s[:, 0]))
        # a cut at a table's end, which z -> s can put a round-off past it, takes the end's
        # value: a web's own gauge there is its last row's layers, not the floor
        eps = DEFAULT_TOLERANCES.parameter
        grid = table["grid"]
        if grid[0] - eps <= s < grid[0]:
            s = float(grid[0])
        elif grid[-1] < s <= grid[-1] + eps:
            s = float(grid[-1])
        value = float(np.interp(s, grid, table["values"], left=0.0, right=0.0))
        # the floor stands in for a wall the file gives no layer for, not for a thin one
        # nor for the round-off beside the row where a layer fades to nothing (BG-273)
        return value if value > DEFAULT_TOLERANCES.coincident else floor

    return gauge


def _side_gauge_law(tables: Mapping[str, dict[str, np.ndarray] | None], z_of_s: np.ndarray,
                    floor: float):
    """The ``(suction, pressure)`` cap gauges of ``z``, a pair at every ``z``: equal
    where the sides agree, and ``floor`` for a side the file gives no cap layer."""
    suction = _gauge_law(tables.get("suction"), z_of_s, floor)
    pressure = _gauge_law(tables.get("pressure"), z_of_s, floor)

    def gauge(z: float) -> tuple[float, float]:
        return (suction(z), pressure(z))

    return gauge


def _whole_loop_table(layer: Mapping[str, Any], anchors: Mapping[str, Any]) -> dict[str, np.ndarray] | None:
    """The layer's thickness where its arcs cover the whole loop (start 0, end 1), else 0."""
    from implicit_geometry_kernel.blade.windio_nd import resolve_nd_arc_table

    start = resolve_nd_arc_table(layer.get("start_nd_arc"), anchors)
    end = resolve_nd_arc_table(layer.get("end_nd_arc"), anchors)
    if start is None or end is None:
        return None
    grid, values = _curve(layer["thickness"])
    rows = np.unique(np.concatenate([grid, start[0], end[0]]))
    rows = rows[(rows >= grid[0]) & (rows <= grid[-1])]
    covers = (np.interp(rows, *start) <= _WHOLE_ARC) & (np.interp(rows, *end) >= 1.0 - _WHOLE_ARC)
    if not covers.any():
        return None
    if covers.all():
        return {"grid": grid, "values": values}
    # the arcs open or close the loop at rows of their own, which the thickness may not have (BG-286)
    grid, values = rows, np.interp(rows, grid, values)
    return {"grid": grid, "values": np.where(covers, values, 0.0)}


def _skin_table(layers: list[Mapping[str, Any]], structure: Mapping[str, Any], skin_id,
                cap_names: frozenset[str]) -> dict[str, np.ndarray] | None:
    if skin_id is None:
        return _layer_gauge(layers, _is_skin_layer)
    if isinstance(skin_id, str):
        if skin_id != "whole_loop":
            raise ValueError(f"skin_id must be None, 'whole_loop' or a list of layer names; got {skin_id!r}")
        from implicit_geometry_kernel.blade.windio_nd import _anchors_by_name

        anchors = _anchors_by_name(structure)
        tables = [_whole_loop_table(layer, anchors) for layer in layers
                  if not layer.get("web") and not _is_core(str(layer.get("name", "")))
                  and str(layer.get("name", "")) not in cap_names]
        return _sum_tables([t for t in tables if t is not None])
    names = {str(item) for item in skin_id}
    return _layer_gauge(layers, lambda name: name in names)


_SIDE_TOKENS = {"suction": ("ss", "suction", "upper"), "pressure": ("ps", "pressure", "lower")}


def _side_from_name(name: str) -> str | None:
    import re

    words = set(re.split(r"[^a-z0-9]+", name.lower()))
    found = [side for side, tokens in _SIDE_TOKENS.items() if words & set(tokens)]
    return found[0] if len(found) == 1 else None


def _cap_tables(layers: list[Mapping[str, Any]],
                cap_sides: Mapping[str, str] | None) -> dict[str, dict[str, np.ndarray] | None]:
    """Each side's cap gauge: the cap layers of that side added (BG-181).

    ``cap_sides`` names each cap layer's side. Without it the cap layers are those
    named ``spar_cap``, and a layer's side is read from its name (``ss``, ``suction``,
    ``upper``; ``ps``, ``pressure``, ``lower``); a cap layer whose name gives no side
    counts on both."""
    if cap_sides is None:
        caps = [layer for layer in layers if _is_cap_layer(str(layer.get("name", "")))
                and not layer.get("web") and not _is_core(str(layer.get("name", "")))]
        side_of = {str(layer.get("name", "")): _side_from_name(str(layer.get("name", "")))
                   for layer in caps}
    else:
        caps = [layer for layer in layers if str(layer.get("name", "")) in cap_sides]
        side_of = {str(k): str(v) for k, v in cap_sides.items()}
    out = {}
    for side in ("suction", "pressure"):
        out[side] = _sum_tables([layer["thickness"] for layer in caps
                                 if side_of.get(str(layer.get("name", ""))) in (side, None)])
    return out


def windio_gauges(structure: Mapping[str, Any], z_of_s: np.ndarray, *, skin_id=None,
                  cap_sides: Mapping[str, str] | None = None) -> dict[str, Any]:
    """Skin, spar-cap and shear-web thickness laws of ``z`` from a windIO ``structure``.

    Wall thickness is geometry here: it places each wall's mid-line. Core layers
    (foam, balsa, filler) are left out of the skin and cap gauges, where a core is a
    panel of its own. By default skin layers are the non-web
    layers named ``shell``, ``skin`` or ``triax``; cap layers those named
    ``spar_cap``, added per side; each web's gauge is its own layers summed, its core
    included, a tuple in the layout's web order (leading to trailing edge) at every
    ``z`` (BG-275). These gauges are geometric, the room each wall takes; a web's
    includes its core, so stiffness must come from the layers, never from a gauge
    times one laminate's moduli. Where the file
    gives a wall no layer, it takes the floor ``SKIN_FLOOR``, ``CAP_FLOOR`` or
    ``WEB_FLOOR``; a layer thinner than the floor keeps its own thickness.

    ``skin_id="whole_loop"`` takes the skin as every non-web, non-core, non-cap
    layer where its arcs cover the whole loop (gelcoat, veils and linings included),
    whatever its name; a sequence of layer names takes exactly those layers.
    ``cap_sides`` (``{layer name: side}``, as
    ``windio_arc.cap_layer_sides_from_windio_structure``
    gives) names each cap layer's side; without it a layer's side is read from its
    name. Each side's cap gauge is that side's cap layers added, and the gauge is
    the pair ``(suction, pressure)`` at every ``z``, the floor standing in for a side
    with no cap layer (BG-181). Every layer counts only
    over its own grid. A layer that covers only part of its web is refused with a
    ``ValueError`` (BG-290), and so is a table with a missing value (BG-306).
    """
    _refuse_missing_values(structure)
    _refuse_part_web_layers(structure)
    layers = list(structure.get("layers") or [])
    cap_names = frozenset(cap_sides or ())
    return {
        "skin_thickness": _gauge_law(_skin_table(layers, structure, skin_id, cap_names),
                                     z_of_s, SKIN_FLOOR),
        "spar_cap_thickness": _side_gauge_law(_cap_tables(layers, cap_sides), z_of_s, CAP_FLOOR),
        "shear_web_thickness": _web_gauge_law(structure, layers, z_of_s),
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


def _layout_from_side_windows(structure: Mapping[str, Any], side_windows, union):
    """As :func:`_layout_from_structure`, with the cap placement taken from the caps
    ``cap_id`` chose: each side's window where both sides have a cap, at the middle
    of the caps' span."""
    from implicit_geometry_kernel.blade.windio import web_positions_from_windio_structure
    from implicit_geometry_kernel.section.layout.cap_placement import CapPlacementRule
    from implicit_geometry_kernel.section.layout.section_layout import SectionLayout

    base = _layout_from_structure(structure)
    if side_windows is None or union is None:
        return base
    zg = union[0]
    at = side_windows(float(zg[len(zg) // 2]))
    if not at or set(at) != {"suction", "pressure"}:
        return base
    webs = web_positions_from_windio_structure(structure) or ()
    cap = CapPlacementRule.from_side_windows(at["suction"], at["pressure"])
    return SectionLayout(web_chord_fracs=tuple(float(f) for f in webs), orientation="flapwise",
                         cap_placement=cap, structural_family="B" if not webs else "D")


# ----------------------------------------------------------------------------- blade
def blade_from_windio(source: str | Path | Mapping[str, Any], *, concept=None,
                      arc_convention: str = "auto", anchor_source: str = "arcs", cap_id=None, skin_id=None,
                      **kwargs):
    """A ``BladeGeometry`` from a windIO 2.x file (see :meth:`BladeGeometry.from_windio`).

    The blade keeps its recipe (the loaded document and these arguments) as
    ``_door``, so :func:`implicit_geometry_kernel.archive.save` can store it: the
    web and cap tables this reader builds are functions, which an archive cannot hold.

    ``arc_convention`` is how the file's ``nd_arc`` is measured on a blunt trailing
    edge: ``"auto"`` (default) detects it from the file's anchor widths, as
    :func:`windio_import_report` reports; ``"surface"`` or ``"with_base"`` force it.

    ``anchor_source`` is what places the webs and caps of a file that gives both their arcs and their planes
    (``plane_intersection``): ``"arcs"`` (default) or ``"planes"``. With ``"planes"`` each plane is intersected with
    the placed blade (R3 Section 3.11), and whatever refers to an anchor with a plane follows it. A web or cap without
    one keeps its arcs, with a warning that names it. A file with no plane at all is refused.

    ``cap_id`` chooses the spar-cap layers, as
    ``windio_arc.cap_side_series_from_windio_structure``
    does: ``None`` (default) is the name rule, and warns where a file with webs
    names no cap; ``"between_webs"``, for a file whose caps are not named as caps,
    takes the unidirectional layers of the web box that holds the most unidirectional
    thickness on both sides at every station, by the file's materials, and raises
    where the file cannot say (BG-208); a sequence of names is an explicit list. Given, the same layers set
    the cap gauge, the cap windows, the region graph and the layout's cap placement.
    ``skin_id`` chooses the skin layers that set the skin gauge (see
    ``windio_gauges``): ``None`` is the name rule, ``"whole_loop"`` every layer
    that covers the whole loop.

    Parameters
    ----------
    source : str or pathlib.Path or collections.abc.Mapping
        A windIO YAML file, or the loaded document.
    concept : BladeConcept, optional
        Structure to use instead of the file's. Its webs are not the file's, so
        every web takes the gauge of the file's thickest web, core included
        (BG-275): a thinner file web's layers then fill less than their wall.
    arc_convention : str, optional
        ``"auto"`` (default), ``"surface"`` or ``"with_base"``.
    anchor_source : str, optional
        ``"arcs"`` (default) or ``"planes"``, as above.
    cap_id : str or collections.abc.Sequence of str, optional
        Spar-cap layer rule, as above.
    skin_id : str, optional
        Skin layer rule, as above.
    **kwargs
        Other :class:`~implicit_geometry_kernel.blade.BladeGeometry` arguments, which
        override the file's.

    Returns
    -------
    BladeGeometry
        The blade.
    """
    from implicit_geometry_kernel.provenance import capture_events

    doc = read_windio_document(source)
    with capture_events() as events:
        geo = _blade_from_windio(doc, concept=concept, arc_convention=arc_convention,
                                 anchor_source=anchor_source, cap_id=cap_id, skin_id=skin_id, **kwargs)
    geo._events = tuple(events)
    geo._door = {"method": "from_windio", "source": doc,
                 "kwargs": {"concept": concept, "arc_convention": arc_convention, "cap_id": cap_id, "skin_id": skin_id,
                            # only where asked for, so the recipe digest of a blade read by its arcs stays what it was
                            **({} if anchor_source == "arcs" else {"anchor_source": anchor_source}), **kwargs}}
    return geo


def _blade_from_windio(source: Mapping[str, Any], *, concept=None,
                       arc_convention: str = "auto", anchor_source: str = "arcs", cap_id=None, skin_id=None,
                       **kwargs):
    from implicit_geometry_kernel.blade.loft import BladeGeometry
    from implicit_geometry_kernel.blade.topology import WallRegionGraph
    from implicit_geometry_kernel.blade.windio import transverse_members_from_windio
    from implicit_geometry_kernel.blade.windio_arc import (
        cap_side_windows_fn_from_windio_structure,
        web_feet_fn_from_windio_structure,
    )

    from implicit_geometry_kernel.blade.windio_arc import (
        cap_layer_sides_from_windio_structure,
        cap_union_table_from_windio_structure,
    )
    from implicit_geometry_kernel.blade.windio_nd import end_webs_with_their_layers
    from implicit_geometry_kernel.blade.windio_planes import names_without_plane

    _anchor_source(anchor_source)

    doc = read_windio_document(source)
    shape = read_windio_outer_shape(doc)
    # a web ends where its layers end (BG-142)
    structure = end_webs_with_their_layers(_structure(doc))
    # the outer shape alone, on which the file's arcs are placed (web feet, cap edges),
    # and arcs the file gives as a width in metres (BG-139)
    oml = _oml_blade(shape)
    conv = _resolve_convention(arc_convention, structure, shape, oml)
    _warn_where_webs_leave_their_planes(structure, shape, oml, conv, anchor_source)
    structure = _placed_anchors(structure, oml, shape.z_of_s, arc_convention=conv,
                                anchor_source=anchor_source if concept is None else "arcs")
    if "materials" not in structure and doc.get("materials"):
        # cap_id="between_webs" tells a spar cap by its material (BG-208)
        structure = {**structure, "materials": doc["materials"]}
    cap_sides = None
    if concept is None:
        # each cap layer's side from where it lies, not from its name (BG-181)
        cap_sides = cap_layer_sides_from_windio_structure(structure, oml, shape.z_of_s,
                                                          cap_id=cap_id, arc_convention=conv)
        if cap_id is None and not cap_sides and structure.get("webs"):
            warnings.warn(
                "the file has webs but no layer named as a spar cap ('spar' or 'cap' in "
                "its name), so the caps are 5 mm placeholders; pass "
                'cap_id="between_webs" or cap_id=[cap layer names] (BG-208)',
                UserWarning, stacklevel=3,
            )
        if cap_id == "between_webs" and not cap_sides and structure.get("webs"):
            # a warning, as for the default reading: a blade with webs and no spar cap is
            # a blade the file may describe, and the reading is the same either way
            warnings.warn(
                'cap_id="between_webs" found no spar cap: the file names none, and no '
                "layer of a unidirectional material (orthotropic, E1 >= 2 E2) lies on a "
                "box between two webs, so the caps are 5 mm placeholders; if the blade "
                "has spar caps, pass cap_id=[cap layer names] (BG-219)",
                UserWarning, stacklevel=3,
            )
    if anchor_source == "planes" and (left := names_without_plane(structure, frozenset(cap_sides or ()))):
        warnings.warn(f"the file gives no plane (plane_intersection) for {', '.join(map(repr, left))}, so "
                      "their arcs (nd_arc) place them", UserWarning, stacklevel=3)
    common: dict[str, Any] = {**shape.span_tables(), "twist_sense": "nose_down",
                              **windio_gauges(structure, shape.z_of_s, skin_id=skin_id,
                                              cap_sides=cap_sides)}
    if concept is not None:
        # the concept's webs are not the file's: every web takes the thickest file web's gauge
        per_web = common["shear_web_thickness"]
        common["shear_web_thickness"] = lambda z, _g=per_web: float(np.max(np.atleast_1d(_g(z))))
        common.update(kwargs)
        skin = common.pop("skin_thickness")
        return BladeGeometry.from_concept(concept, shape.stations, skin, **common)
    z_of_s = shape.z_of_s
    cap_windows = cap_side_windows_fn_from_windio_structure(structure, oml, z_of_s, cap_id=cap_id,
                                                            arc_convention=conv)
    built: dict[str, Any] = {
        **common,
        "web_positions": web_feet_fn_from_windio_structure(structure, oml, z_of_s,
                                                           arc_convention=conv),
        "cap_windows": cap_windows,
        "region_graph": WallRegionGraph.from_windio_structure(structure, z_of_s, geo=oml,
                                                              arc_convention=conv, cap_id=cap_id),
        "transverse": transverse_members_from_windio(structure, z_of_s),
    }
    built.update(kwargs)
    layout = built.pop("layout", None)
    if layout is None and cap_id is not None:
        union = cap_union_table_from_windio_structure(structure, oml, z_of_s, cap_id=cap_id,
                                                      arc_convention=conv)
        layout = _layout_from_side_windows(structure, cap_windows, union)
    layout = layout or _layout_from_structure(structure)
    skin = built.pop("skin_thickness")
    return BladeGeometry(shape.stations, layout, skin, **built)


def layer_extents_from_windio(source: str | Path | Mapping[str, Any], geo, *, zs=None,
                              arc_convention: str = "auto", anchor_source: str | None = None,
                              outer_first: bool = True):
    """The file's skin, cap and web layers placed on ``geo`` as layer extents, and the layers skipped.

    ``source`` is a path or an already-read windIO document; ``geo`` is usually
    ``blade_from_windio(source)``. ``arc_convention`` as :func:`blade_from_windio`.
    ``anchor_source`` too, and by default the one ``geo`` was read with, so that the layers lie on its webs and caps.
    ``outer_first`` lists each stack from the outer mould line inward. The
    extents are those of ``implicit_geometry_kernel.blade.windio_layers.windio_layer_extents``
    with the document's own ``z_of_s``.

    Parameters
    ----------
    source : str or pathlib.Path or collections.abc.Mapping
        A path to a windIO file or an already-read document.
    geo : object
        The blade the layers are placed on, usually ``blade_from_windio(source)``.
    zs : numpy.ndarray, optional
        Span stations at which the extents are sampled; ``None`` uses the document's own
        stations.
    arc_convention : str, optional
        How the file measures arc length, as in :func:`blade_from_windio`; ``"auto"``
        detects it.
    anchor_source : str, optional
        ``"arcs"`` or ``"planes"``; ``None`` takes the one ``geo`` was read with by :func:`blade_from_windio`, and
        ``"arcs"`` for any other blade.
    outer_first : bool, optional
        List each stack from the outer mould line inward.

    Returns
    -------
    tuple
        ``(extents, skipped)``: the layer extents and the names of the layers skipped.
    """
    from implicit_geometry_kernel.blade.windio_layers import _cuts_kept, windio_layer_extents

    if anchor_source is None:
        anchor_source = ((getattr(geo, "_door", None) or {}).get("kwargs") or {}).get("anchor_source", "arcs")
    _anchor_source(anchor_source)
    doc = read_windio_document(source)
    shape = read_windio_outer_shape(doc)
    structure = _structure(doc)
    conv = _resolve_convention(arc_convention, structure, shape, None)
    structure = _placed_anchors(structure, geo, shape.z_of_s, anchor_source=anchor_source, arc_convention=conv)
    with _cuts_kept(geo):
        return windio_layer_extents(structure, geo, shape.z_of_s, zs=zs, outer_first=outer_first, arc_convention=conv)


__all__ = [
    "WINDIO_MAJOR_VERSIONS",
    "AirfoilImportNote",
    "WindIOImportReport",
    "WindIOOuterShape",
    "blade_from_windio",
    "layer_extents_from_windio",
    "read_windio_document",
    "read_windio_outer_shape",
    "windio_gauges",
    "windio_import_report",
    "windio_version",
]
