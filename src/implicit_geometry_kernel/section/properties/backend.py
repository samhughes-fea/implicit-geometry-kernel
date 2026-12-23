"""Property backend configuration for section_geometry."""

from __future__ import annotations

from typing import Literal

import numpy as np

from implicit_geometry_kernel._env import env_setting, env_source
from implicit_geometry_kernel.integration.spec import QuadtreeSpec

PropsBackend = Literal["grid", "quadtree", "hybrid", "green"]

#: Which of the kernel's two integration methods (``integration.INTEGRATION_METHODS``) each
#: backend is: ``hybrid`` and ``green`` integrate the walls round their boundaries, ``quadtree``
#: and ``grid`` sum over cells. The two boundary backends still send residual labels to the quadtree.
BACKEND_METHOD: dict[str, str] = {"hybrid": "boundary", "green": "boundary", "quadtree": "area", "grid": "area"}


def _rotation_invariant_min_extent(verts: np.ndarray) -> float:
    """Minor-axis extent of planar points (rotation-invariant, ~max thickness)."""
    v = np.asarray(verts, dtype=float).reshape(-1, 2)
    if len(v) < 3:
        return float(min(np.ptp(v[:, 0]), np.ptp(v[:, 1])))
    c = v - v.mean(axis=0)
    _, vecs = np.linalg.eigh(np.cov(c.T))
    proj = c @ vecs
    return float(np.ptp(proj, axis=0).min())


def props_backend_from_env(default: PropsBackend = "hybrid") -> PropsBackend:
    """The property backend named by ``IGK_PROPS_BACKEND`` (aliases accepted), else ``default``.

    A set variable emits a ``setting`` event, and a value that names no backend a
    ``fallback`` event, into the result's provenance (decision 0047).
    """
    from implicit_geometry_kernel.provenance import emit_event

    source = env_source("PROPS_BACKEND")
    variable, env = source if source is not None else ("IGK_PROPS_BACKEND", None)
    raw = (default if env is None else env).strip().lower()
    out: PropsBackend | None = None
    if raw in {"grid", "uniform", "uniform_grid"}:
        out = "grid"
    elif raw in {"quadtree", "qt", "adaptive"}:
        out = "quadtree"
    elif raw in {"hybrid", "constructive", "dual"}:
        out = "hybrid"
    elif raw in {"green", "boundary", "green_theorem"}:
        out = "green"
    if env is not None:
        if out is None:
            emit_event("fallback", "section.properties.backend",
                       f"{variable}={env!r} names no backend; using {default!r}",
                       variable=variable, value=env, used=default)
        else:
            emit_event("setting", "section.properties.backend",
                       f"{variable}={env!r} chose the {out!r} backend",
                       variable=variable, value=env, used=out)
    return default if out is None else out


def quadtree_spec_for_airfoil(
    airfoil_sdf,
    *,
    chord: float,
    padding: float = 0.1,
    max_depth: int | None = None,
    min_cell_size: float | None = None,
    refine_band: float | None = None,
    max_cells: int | None = None,
    root_cell_size: float | None = None,
    thin_band: bool = False,
) -> QuadtreeSpec:
    """Default ``QuadtreeSpec`` sized to an airfoil bounding box."""
    verts = np.asarray(getattr(airfoil_sdf, "vertices", airfoil_sdf), dtype=float)
    depth = int(max_depth if max_depth is not None else env_setting("QT_DEPTH", "7"))
    mcs = float(min_cell_size if min_cell_size is not None else 0.0015 * float(chord))
    band = float(refine_band if refine_band is not None else 0.012 * float(chord))
    mc = int(max_cells if max_cells is not None else env_setting("QT_MAX_CELLS", "150000"))
    band_scale = float(env_setting("QT_BAND_SCALE", "1.5"))
    if root_cell_size is None:
        minor = _rotation_invariant_min_extent(verts)
        root_cell_size = max(minor * (1.0 + 2.0 * padding), 4.0 * mcs)
    return QuadtreeSpec.from_points(
        verts,
        padding=padding,
        max_depth=depth,
        min_cell_size=mcs,
        refine_band=band,
        refine_band_scale=band_scale,
        refine_probes="minimal",
        max_cells=mc,
        square_cells=True,
        root_cell_size=float(root_cell_size),
        thin_band=bool(thin_band),
    )


def quadtree_spec_to_dict(spec: QuadtreeSpec) -> dict[str, float | int | bool | str | None]:
    """A :class:`QuadtreeSpec` as a plain dict, for reports and JSON."""
    return {
        "x_min": float(spec.x_min),
        "x_max": float(spec.x_max),
        "y_min": float(spec.y_min),
        "y_max": float(spec.y_max),
        "max_depth": int(spec.max_depth),
        "min_cell_size": float(spec.min_cell_size),
        "refine_band": float(spec.refine_band),
        "refine_band_scale": float(spec.refine_band_scale),
        "refine_probes": str(spec.refine_probes),
        "max_cells": int(spec.max_cells) if spec.max_cells is not None else None,
        "square_cells": bool(spec.square_cells),
        "root_cell_size": float(spec.root_cell_size) if spec.root_cell_size is not None else None,
        "thin_band": bool(spec.thin_band),
        "cut_rule": str(spec.cut_rule),
        "cut_order": int(spec.cut_order),
    }
