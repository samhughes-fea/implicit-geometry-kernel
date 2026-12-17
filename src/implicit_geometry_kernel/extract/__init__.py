"""In-plane geometry extractors: polylines and feature curves, not meshes."""

from implicit_geometry_kernel._deprecation import deprecated_exports
from implicit_geometry_kernel.extract.curves import (
    feature_curve,
    locate_shell_vertex,
)
from implicit_geometry_kernel.extract.marching import extract_zero_loops

__all__ = [
    "extract_zero_loops",
    "feature_curve",
    "locate_shell_vertex",
]

__deprecated__ = {
    # decision 0030, amendment 1 (plan TE5): three shapes from the measures; this
    # one's "blunt" is the "truncated" shape there
    "classify_trailing_edge": (
        "implicit_geometry_kernel.extract.curves:classify_trailing_edge",
        "blade.trailing_edge_measures(geo, z).structure_shape",
    ),
}
__getattr__ = deprecated_exports(__name__, __deprecated__, removed_in="0.9.16")
