"""The blade's conforming shell mesh, with its checks, fills and writers. Geometry stays in the kernel.

Layout:

* ``mesh.shell`` — conforming shell mesh
* ``mesh.health`` — classify/flag registry (engineer judgement)
* ``mesh.quality`` — per-element metrics and check rollups
* ``mesh.tables`` — edges/corners/CSV dump
* ``mesh.export`` — VTK writers
* ``mesh.fill`` — polygon Voronoi and Steiner Delaunay
* ``mesh.gmsh`` — optional Gmsh benchmark wrapper (decision 0019)
* ``mesh.solid`` — partition-conformal solid mesh of a section and the layered blade solid (decision 0049)

``shell_mesh`` is the blade's conforming shell mesh (quads on the skin and webs,
triangles on ribs and the tip). ``quadratic_shell_mesh(mesh, geo)`` makes it
curved and second order (8-node quads, 6-node triangles; plan G20). Import from this package or the subpackages
above (``mesh.shell``, ``mesh.export``, ``mesh.fill``). The flat module paths
(``mesh.shell_mesh`` as a module, ``mesh.vtk``, ``mesh.polygon``,
``mesh.polygon_voronoi``, ``mesh.delaunay``), deprecated in 0.9.5, were removed in 0.9.6.
"""

from implicit_geometry_kernel._deprecation import deprecated_exports
from implicit_geometry_kernel.mesh.export import (
    read_vtu_arrays,
    write_mid_surfaces,
    write_solid_vtu,
    write_vtk,
    write_vtu,
)
from implicit_geometry_kernel.mesh.fill import polygon_mesh_ring
from implicit_geometry_kernel.mesh.health import (
    HEALTH_CLASSES, HEALTH_CODES, HealthClass, HealthHit, HealthThresholds,
    diff_study_folders, run_mesh_health,
)
from implicit_geometry_kernel.mesh.section_probe import MeshSection, MeshSegment, probe_mesh
from implicit_geometry_kernel.mesh.quality import MeshCheck, MeshRunQuality, mesh_check, mesh_quality
from implicit_geometry_kernel.mesh.shell import (
    FoldedElementsWarning, MeshRecipe, QuadraticShellMesh, ShellMesh, column_shell_mesh, mesh_stations, quadratic_shell_mesh, shell_mesh,
)
from implicit_geometry_kernel.mesh.shell.fields import (
    LayerAssignment, SubPartitionAssignment, apply_layer_extents, assign_layer_extents, assign_sub_partitions,
    element_curvature, face_coordinates, layer_intervals, node_parameters,
)
from implicit_geometry_kernel.mesh.shell.morph import morph_mesh, node_jacobian
from implicit_geometry_kernel.mesh.shell.frames import (
    ElementAxes, ReferenceFrames, axis_directions, chord_directions, element_axes, reference_frames,
)
from implicit_geometry_kernel.mesh.shell.orient import orient_shell_elements
from implicit_geometry_kernel.mesh.shell.sizing import CurvatureMetric, curvature_metric
from implicit_geometry_kernel.mesh.shell.reach import shell_medial_radii
from implicit_geometry_kernel.mesh.shell.random_field import KarhunenLoeve, karhunen_loeve, shell_karhunen_loeve
from implicit_geometry_kernel.mesh.shell.node_records import (
    NodeRecords, node_records,
)
from implicit_geometry_kernel.mesh.shell.tolerance import (
    NodePositionCovariance, NodePositionJacobian, node_position_covariance, node_position_jacobian,
)
from implicit_geometry_kernel.mesh.solid import (
    LayeredSolidMesh,
    SpanLayer,
    SectionSolidMesh,
    TopologyChangeError,
    layered_solid_mesh,
    section_solid_mesh,
)
from implicit_geometry_kernel.mesh.tables import write_mesh_tables

__all__ = [
    # public doors for deep imports downstream packages used (plan AF2)
    "ReferenceFrames", "chord_directions", "element_curvature", "orient_shell_elements", "read_vtu_arrays",
    "reference_frames", "CurvatureMetric", "curvature_metric",
    "ElementAxes", "axis_directions", "element_axes",
    "HEALTH_CLASSES", "HEALTH_CODES", "HealthClass", "HealthHit", "HealthThresholds",
    "FoldedElementsWarning",
    "MeshCheck", "MeshRecipe", "MeshRunQuality", "MeshSection", "MeshSegment", "probe_mesh", "QuadraticShellMesh", "ShellMesh",
    "LayerAssignment", "SubPartitionAssignment", "apply_layer_extents", "assign_layer_extents",
    "assign_sub_partitions",
    "column_shell_mesh", "diff_study_folders", "layer_intervals", "mesh_check", "node_parameters", "face_coordinates", "NodeRecords", "node_records", "shell_medial_radii", "KarhunenLoeve", "karhunen_loeve", "shell_karhunen_loeve", "mesh_quality", "mesh_stations", "polygon_mesh_ring", "SectionSolidMesh", "section_solid_mesh", "LayeredSolidMesh", "SpanLayer", "TopologyChangeError", "layered_solid_mesh", "quadratic_shell_mesh", "run_mesh_health", "shell_mesh", "write_mesh_tables", "write_mid_surfaces", "write_solid_vtu", "write_vtk", "write_vtu",
    "morph_mesh", "node_jacobian", "NodePositionCovariance", "NodePositionJacobian", "node_position_covariance",
    "node_position_jacobian",
]

__deprecated__ = {
    # old public name: (where it lives now, what to use instead); warns until 0.9.18
    "mesh_failures": ("implicit_geometry_kernel.mesh.tables.checks:mesh_failures", "write_mesh_tables"),
    "off_root_open_edges": ("implicit_geometry_kernel.mesh.tables.dump:off_root_open_edges", "write_mesh_tables"),
    "trailing_face_failures": ("implicit_geometry_kernel.mesh.tables.checks:trailing_face_failures", "write_mesh_tables"),
    "transition_band_failures": ("implicit_geometry_kernel.mesh.tables.checks:transition_band_failures", "write_mesh_tables"),
    "probe": ("implicit_geometry_kernel.mesh.section_probe:probe_mesh", "mesh.probe_mesh (blade.probe is the blade field's probe)"),
}
__getattr__ = deprecated_exports(__name__, __deprecated__, removed_in="0.9.18")
