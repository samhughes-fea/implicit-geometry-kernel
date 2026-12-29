"""What the windIO blade reader converts in a file: conventions, aerofoil point orders and bases (decision 0033)."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.windio_blade import (
    _blade,
    _detect,
    _structure,
    read_windio_document,
    read_windio_outer_shape,
)

__all__ = ["AirfoilImportNote", "WindIOImportReport", "windio_import_report"]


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
