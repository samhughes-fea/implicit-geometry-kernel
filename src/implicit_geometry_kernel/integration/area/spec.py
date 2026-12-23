"""Quadtree area-mesh specification."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL


@dataclass
class QuadtreeSpec:
    """Configuration for adaptive quadtree area meshing.

    ``thin_band``: if True, ``refine_band`` is a tube radius added to
    ``scale * diag`` rather than a cavity cap that stops coarse refine.

    ``cut_rule``: ``"linear"`` (default) integrates a cut leaf as the polygon through
    its edge crossings, ``O(h^2)`` (R7.10); ``"saye"`` integrates it with ``cut_order``
    Gauss points per direction between the roots of each field, ``O(h^{2 cut_order})``
    (R7.23).
    """

    x_min: float
    x_max: float
    y_min: float
    y_max: float
    max_depth: int = 6
    min_cell_size: float = 0.005
    refine_band: float = 0.03
    refine_band_scale: float = 1.5
    refine_probes: str = "minimal"
    max_cells: int = 20000
    square_cells: bool = True
    root_cell_size: float | None = None
    thin_band: bool = False
    cut_rule: str = "linear"
    cut_order: int = 3

    @classmethod
    def from_points(
        cls,
        pts: np.ndarray,
        *,
        padding: float = 0.05,
        **kwargs: object,
    ) -> QuadtreeSpec:
        """Bounding box from planar points ``(N, 2)`` in metres with relative padding."""
        arr = np.asarray(pts, dtype=float).reshape(-1, 2)
        xmin, ymin = arr.min(axis=0)
        xmax, ymax = arr.max(axis=0)
        span_x = max(float(xmax - xmin), _TOL.coincident)
        span_y = max(float(ymax - ymin), _TOL.coincident)
        pad_x = padding * span_x
        pad_y = padding * span_y
        kw = {k: v for k, v in kwargs.items() if k in cls.__dataclass_fields__}
        return cls(
            x_min=float(xmin - pad_x),
            x_max=float(xmax + pad_x),
            y_min=float(ymin - pad_y),
            y_max=float(ymax + pad_y),
            **kw,  # type: ignore[arg-type]
        )


# Backward-compatible alias (root_blend_model naming).
QuadTreeSpec = QuadtreeSpec
