"""Planform CSV in and a windIO document out so a geometry round-trips."""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

import numpy as np

from implicit_geometry_kernel.blade.airfoil import Airfoil
from implicit_geometry_kernel.blade.loft import BladeGeometry
from implicit_geometry_kernel.blade.stations import Station


def read_planform_csv(path, airfoil: Airfoil | None = None, **blade_kw) -> BladeGeometry:
    """Read ``z,chord,twist,pitch_axis,offset_x,offset_y[,airfoil]`` rows.

    ``airfoil`` is used when the file has no airfoil column (NACA 4-digit codes
    or ellipse). Layout and thicknesses come from ``blade_kw``.
    ``pitch_axis`` is required on ``blade_kw`` unless a pitch-axis column
    is present (then that column is passed through as ``pitch_axis``).
    """
    text = Path(path).read_text(encoding="utf-8")
    rows = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.replace(";", ",").split(",")]
        if parts[0].lower() in {"z", "span"}:
            continue
        rows.append(parts)
    if len(rows) < 2:
        raise ValueError("planform CSV needs at least two stations")
    has_pitch_col = all(len(parts) > 3 for parts in rows)
    stations = []
    for parts in rows:
        z, chord = float(parts[0]), float(parts[1])
        twist = float(parts[2]) if len(parts) > 2 else 0.0
        pitch = float(parts[3]) if len(parts) > 3 else 0.25
        ox = float(parts[4]) if len(parts) > 4 else 0.0
        oy = float(parts[5]) if len(parts) > 5 else 0.0
        foil = airfoil
        if len(parts) > 6 and parts[6]:
            token = parts[6]
            if token.lower().startswith("ellipse"):
                foil = Airfoil.ellipse(float(token.split(":")[-1]) if ":" in token else 1.0)
            else:
                code = token.upper().replace("NACA", "").strip()
                foil = Airfoil.naca5(code) if len(code) == 5 else Airfoil.naca4(code)
        if foil is None:
            raise ValueError("give an airfoil column or the airfoil= argument")
        stations.append(Station(z, chord, foil, twist=twist, pitch_axis=pitch, offset=(ox, oy)))
    layout = blade_kw.pop("layout", "2D-F-LC-0R")
    skin = blade_kw.pop("skin_thickness", 0.004)
    if "pitch_axis" not in blade_kw:
        if not has_pitch_col:
            raise TypeError("pitch_axis is required (or a pitch-axis CSV column)")
        blade_kw["pitch_axis"] = (
            [s.z for s in stations],
            [s.pitch_axis for s in stations],
        )
    return BladeGeometry(stations, layout, skin, **blade_kw)


def write_windio(geo: BladeGeometry, version: str | None = None) -> dict[str, Any]:
    """The blade's outer shape as a windIO document (a ``dict``, ready for ``yaml.safe_dump``).

    Parameters
    ----------
    geo
        The blade.
    version
        ``"2.0"`` writes a windIO 2.0 document: ``components.blade`` with its
        ``reference_axis`` (``x`` prebend, ``y`` sweep, ``z``) and ``outer_shape``
        (chord, twist as the kernel's theta, ``section_offset_y`` and the aerofoil at
        each station), and the aerofoil coordinates in ``airfoils``.
        :func:`~implicit_geometry_kernel.blade.read_windio_outer_shape`
        reads it back. Its ``comments`` text carries the
        :class:`~implicit_geometry_kernel.provenance.Provenance` (windIO allows no
        other extra key; :func:`~implicit_geometry_kernel.provenance.read_provenance`
        reads it, decision 0047). ``"1"`` writes the old windIO 1.x-style ``outer_shape_bem``
        block. Leaving ``version`` out writes ``"1"`` with a ``DeprecationWarning``:
        the default becomes ``"2.0"`` in 0.9.10 and ``"1"`` goes then (decision 0027).

    Returns
    -------
    dict
        The windIO document.
    """
    if version is None:
        warnings.warn(
            "write_windio(geo) without version writes the windIO 1.x outer_shape_bem block; "
            'pass version="2.0" for a windIO 2.0 document (the default from 0.9.10) or '
            'version="1" to keep it until then',
            DeprecationWarning,
            stacklevel=2,
        )
        version = "1"
    if str(version).split(".")[0] == "2":
        return _windio_v2(geo)
    if str(version).split(".")[0] != "1":
        raise ValueError(f'write_windio writes version "2.0" or "1", not {version!r}')
    return _outer_shape_bem(geo)


def _windio_v2(geo: BladeGeometry) -> dict[str, Any]:
    zs = np.array([s.z for s in geo.stations], float)
    span = float(zs[-1] - zs[0]) or 1.0
    grid = ((zs - zs[0]) / span).tolist()
    theta = 1.0 if getattr(geo, "twist_sense", "nose_up") == "nose_down" else -1.0
    chords, twists, offsets_y, prebend, sweep = [], [], [], [], []
    for z in zs:
        c, t, p, off, _ = geo.interpolate(float(z))
        chords.append(float(c))
        twists.append(theta * float(t))
        offsets_y.append(float(p) * float(c))
        sweep.append(float(off[0]))
        prebend.append(float(off[1]))
    airfoils: dict[str, dict[str, Any]] = {}
    positions = []
    for s, station in zip(grid, geo.stations):
        foil = station.airfoil
        name = str(foil.name)
        if name in airfoils and not np.allclose(
                airfoils[name]["_points"], foil.contour_points(spacing="cosine")):
            name = f"{name}@{s:.6g}"
        if name not in airfoils:
            pts = foil.contour_points(spacing="cosine")
            airfoils[name] = {
                "name": name,
                "coordinates": {"x": pts[:, 0].tolist(), "y": pts[:, 1].tolist()},
                "rthick": float(foil.max_thickness),
                "_points": pts,
            }
        positions.append({"name": name, "spanwise_position": s,
                          "configuration": ["default"], "weight": [1.0]})
    for entry in airfoils.values():
        entry.pop("_points")
    from implicit_geometry_kernel.provenance import collect_provenance, windio_comment

    return {
        "comments": windio_comment(collect_provenance("windio", details={"version": "2.0", "stations": zs.tolist()})),
        "windIO_version": "2.0",
        "airfoils": list(airfoils.values()),
        "components": {
            "blade": {
                "reference_axis": {
                    "x": {"grid": grid, "values": prebend},
                    "y": {"grid": grid, "values": sweep},
                    "z": {"grid": grid, "values": zs.tolist()},
                },
                "outer_shape": {
                    "chord": {"grid": grid, "values": chords},
                    "twist": {"grid": grid, "values": twists},
                    "section_offset_y": {"grid": grid, "values": offsets_y},
                    "airfoils": positions,
                },
            }
        },
    }


def _outer_shape_bem(geo: BladeGeometry) -> dict[str, Any]:
    zs = np.array([s.z for s in geo.stations], float)
    span = float(zs[-1] - zs[0]) or 1.0
    grid = ((zs - zs[0]) / span).tolist()
    chords, twists, pitches, ox, oy = [], [], [], [], []
    for z in zs:
        c, t, p, off, _ = geo.interpolate(float(z))
        chords.append(c)
        twists.append(t)
        pitches.append(p)
        ox.append(off[0])
        oy.append(off[1])
    return {
        "outer_shape_bem": {
            "reference_axis": {
                "x": {"grid": grid, "values": ox},
                "y": {"grid": grid, "values": oy},
                "z": {"grid": grid, "values": zs.tolist()},
            },
            "chord": {"grid": grid, "values": chords},
            "twist": {"grid": grid, "values": twists},
            "pitch_axis": {"grid": grid, "values": pitches},
            "airfoil_position": {
                "grid": grid,
                "labels": [s.airfoil.name for s in geo.stations],
            },
        }
    }
