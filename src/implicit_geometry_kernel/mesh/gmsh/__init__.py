"""Gmsh benchmark wrapper (optional extra ``[mesh]``), decision 0019.

Meshes the same blade with Gmsh so the native mesher,
:func:`implicit_geometry_kernel.mesh.shell_mesh`, can be benchmarked against it
(element quality, counts, wall time). It is not the production mesh: consumers
use ``shell_mesh`` (decision 0005). ``gmsh`` is imported only when a function here
runs.
"""

from implicit_geometry_kernel.mesh.gmsh.plane import (
    fill_rib_cells,
    mesh_rib_cells,
    mesh_rib_cells_many,
    triangulate_ring,
)
from implicit_geometry_kernel.mesh.gmsh.shell import (
    junction_web_errors,
    mesh_shell,
    write_shell_msh,
)

__all__ = [
    "fill_rib_cells",
    "junction_web_errors",
    "mesh_rib_cells",
    "mesh_rib_cells_many",
    "mesh_shell",
    "triangulate_ring",
    "write_shell_msh",
]
