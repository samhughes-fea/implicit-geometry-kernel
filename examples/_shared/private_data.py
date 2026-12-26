"""Find the private blade data checkout and read its windIO blades.

Published blades are never copied into this repository. Tests, examples and
prototypes read them from a checkout outside version control: ``PRIVATE_DATA_DIR``,
else a git-ignored ``private_data/`` folder at the repository root. Each caller
skips, or prints a line and exits 0, when :func:`catalogue_root` gives None.
The published-blade figure gallery lives with the data now; this module keeps only
the lookup and the reader the kernel's own checks use.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np

from implicit_geometry_kernel import Airfoil, BladeGeometry, read_windio_outer_shape
from implicit_geometry_kernel.blade import blade_from_windio

REPO = Path(__file__).resolve().parents[2]


def catalogue_root() -> Path | None:
    """The private data checkout, or None when there is none on this machine."""
    env = os.environ.get("PRIVATE_DATA_DIR", "").strip()
    candidates = [Path(env)] if env else []
    candidates.append(REPO / "private_data")
    for path in candidates:
        for marker in (
            path / "wind" / "nrel5mw" / "nrel5mw.yaml",
            path / "nrel5mw" / "nrel5mw.yaml",
        ):
            if marker.is_file():
                return path
    return None


def catalogue_yaml(root: Path, rel: str) -> Path:
    """Resolve a blade YAML; catalogue folders are ``wind/<blade>/``."""
    wind = root / "wind" / rel
    if wind.is_file():
        return wind
    return root / rel


def _curve(block: dict) -> tuple[np.ndarray, np.ndarray]:
    return np.asarray(block["grid"], float), np.asarray(block["values"], float)


def _interp(block: dict, s: float) -> float:
    grid, values = _curve(block)
    return float(np.interp(s, grid, values))


def _z_table(z_of_s: np.ndarray, block: dict) -> tuple[np.ndarray, np.ndarray]:
    s, values = _curve(block)
    z = np.interp(s, z_of_s[:, 0], z_of_s[:, 1])
    order = np.argsort(z)
    z, values = z[order], np.asarray(values, float)[order]
    _, idx = np.unique(np.round(z, 12), return_index=True)
    return z[idx], values[idx]


def _pitch_table(z_of_s: np.ndarray, outer: dict) -> tuple[np.ndarray, np.ndarray]:
    s_c, chord = _curve(outer["chord"])
    s_p, pitch_m = _curve(outer["section_offset_y"])
    s = np.unique(np.concatenate([s_c, s_p]))
    c = np.interp(s, s_c, chord)
    p = np.interp(s, s_p, pitch_m)
    frac = np.clip(p / np.maximum(c, 1e-12), 0.05, 0.95)
    z = np.interp(s, z_of_s[:, 0], z_of_s[:, 1])
    order = np.argsort(z)
    z, frac = z[order], frac[order]
    _, idx = np.unique(np.round(z, 12), return_index=True)
    return z[idx], frac[idx]


def _offset_table(z_of_s: np.ndarray, axis: dict) -> tuple[np.ndarray, np.ndarray]:
    s_x, prebend = _curve(axis["x"])
    s_y, sweep = _curve(axis["y"])
    s = np.unique(np.concatenate([z_of_s[:, 0], s_x, s_y]))
    z = np.interp(s, z_of_s[:, 0], z_of_s[:, 1])
    xy = np.column_stack([np.interp(s, s_y, sweep), np.interp(s, s_x, prebend)])
    order = np.argsort(z)
    z, xy = z[order], xy[order]
    _, idx = np.unique(np.round(z, 12), return_index=True)
    return z[idx], xy[idx]


def _airfoil(entry: dict) -> Airfoil:
    coords = entry["coordinates"]
    points = np.column_stack([np.asarray(coords["x"], float), np.asarray(coords["y"], float)])
    return Airfoil(points, str(entry["name"]))


def load_windio(path: Path) -> tuple[str, BladeGeometry, np.ndarray]:
    """``(name, blade, z_of_s)`` of a windIO file, read by the kernel's
    ``blade_from_windio`` (decision 0027)."""
    shape = read_windio_outer_shape(path)
    return shape.name, blade_from_windio(path), shape.z_of_s
