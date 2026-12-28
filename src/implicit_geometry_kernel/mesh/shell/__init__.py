"""Conforming blade shell mesh (quads on skin/webs, triangles on ribs/tip)."""

from implicit_geometry_kernel.mesh.shell.shell_mesh import (
    TIP_H_OVER_C,
    MeshRecipe,
    ShellMesh,
    SURFACES,
    mesh_stations,
    orient_shell_elements,
    column_shell_mesh,
    shell_mesh,
)

from implicit_geometry_kernel.mesh.shell.blocks import BLOCK_KINDS, BlockGraph, BlockGraphError, BlockMember, ShellBlock
from implicit_geometry_kernel.mesh.shell.partition_mesh import PartitionMeshError, partition_mesh
from implicit_geometry_kernel.mesh.shell.share_rates import layer_share_rates
from implicit_geometry_kernel.mesh.shell.smooth_section import SECTION_CURVES, UnderSampledSection
from implicit_geometry_kernel.mesh.shell.invariants import (
    ShellMeshInvariantError,
    assert_quadratic_shell_mesh,
    assert_shell_mesh,
    check_junctions,
    check_quadratic_shell_mesh,
    check_shell_mesh,
    check_skeleton,
    junction_offsets,
)
from implicit_geometry_kernel.mesh.shell.types import SKELETON_LINE_KINDS, SkeletonLine
from implicit_geometry_kernel.mesh.shell.quadratic import (
    MID_METHODS,
    FoldedElementsWarning,
    QuadraticShellMesh,
    quadratic_shell_mesh,
    scaled_jacobians,
)

__all__ = [
    "BLOCK_KINDS",
    "BlockGraph",
    "BlockGraphError",
    "BlockMember",
    "ShellBlock",
    "MID_METHODS",
    "FoldedElementsWarning",
    "PartitionMeshError",
    "SECTION_CURVES",
    "UnderSampledSection",
    "QuadraticShellMesh",
    "quadratic_shell_mesh",
    "scaled_jacobians",
    "ShellMeshInvariantError",
    "assert_quadratic_shell_mesh",
    "assert_shell_mesh",
    "check_junctions",
    "check_quadratic_shell_mesh",
    "check_shell_mesh",
    "check_skeleton",
    "junction_offsets",
    "SKELETON_LINE_KINDS",
    "SkeletonLine",
    "partition_mesh",
    "TIP_H_OVER_C",
    "MeshRecipe",
    "ShellMesh",
    "SURFACES",
    "mesh_stations",
    "orient_shell_elements",
    "column_shell_mesh",
    "shell_mesh",
    "layer_share_rates",
]
