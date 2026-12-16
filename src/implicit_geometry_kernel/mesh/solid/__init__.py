"""The kernel's partition-conformal solid mesh (decision 0049, BG-106).

``section_solid_mesh`` meshes one section's material, on either plane of a section
jet or a cut, as layered quadrilaterals (``Q4``/``Q8``) with triangles only where a
region degenerates (the trailing-edge wedge) and in fill regions. Provisional (U5).
"""

from implicit_geometry_kernel.mesh.solid.section import SectionSolidMesh, section_solid_mesh

__all__ = ["SectionSolidMesh", "section_solid_mesh"]
