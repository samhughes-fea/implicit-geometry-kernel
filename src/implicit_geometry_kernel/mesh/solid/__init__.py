"""The kernel's partition-conformal solid meshes (decision 0049, BG-106).

``section_solid_mesh`` meshes one section's material, on either plane of a section
jet or a cut, as layered quadrilaterals (``Q4``/``Q8``) with triangles only where a
region degenerates (the trailing-edge wedge) and in fill regions.
``layered_solid_mesh`` sweeps those section meshes along the span on the stations and
columns of the shell mesh, into hexahedra and wedges (decision 0050 rule 7).
Provisional (U5).
"""

from implicit_geometry_kernel.mesh.solid.layered import LayeredSolidMesh, SpanLayer, TopologyChangeError, layered_solid_mesh
from implicit_geometry_kernel.mesh.solid.section import SectionSolidMesh, section_solid_mesh

__all__ = ["LayeredSolidMesh", "SectionSolidMesh", "SpanLayer", "TopologyChangeError", "layered_solid_mesh", "section_solid_mesh"]
