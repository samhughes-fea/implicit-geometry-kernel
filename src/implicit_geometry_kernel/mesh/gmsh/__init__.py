"""Gmsh benchmark wrapper (optional extra ``[mesh]``), decision 0019.

Meshes the same blade with Gmsh so the native mesher,
:func:`implicit_geometry_kernel.mesh.shell_mesh`, can be benchmarked against it
(element quality, counts, wall time). It is not the production mesh: consumers
use ``shell_mesh`` (decision 0005). ``gmsh`` is imported only when a function here
runs.

:func:`mesh_partitions` is the like-for-like benchmark: it meshes the partition
mesher's own partitions and station rings with Gmsh and returns a ``ShellMesh``.
:func:`mesh_shell` meshes the older template strips.
"""

from implicit_geometry_kernel.mesh.gmsh.plane import (
    fill_rib_cells,
    mesh_rib_cells,
    mesh_rib_cells_many,
    triangulate_ring,
)
from implicit_geometry_kernel.mesh.gmsh.partitions import mesh_partitions, station_rows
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
    "mesh_partitions",
    "mesh_shell",
    "station_rows",
    "triangulate_ring",
    "write_shell_msh",
]
