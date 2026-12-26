# 0032. Solid geometry is exported for benchmarks; Gmsh meshes it; the shell mesh stays the product

**Decision.** The kernel's products stay the shell mesh (decision 0005) and the
reduced-order geometry: the shell graph, cells and cell pathways for multi-cell
models. For validation only, the kernel also exports the exact solid geometry
it already builds, for a section, a station or the whole blade: the
constructive section polygons (skin, caps, webs, cores) and the SDF/CSG blade.
The optional Gmsh wrapper meshes that geometry with solid elements. This
extends [0019](0019-gmsh-benchmark-wrapper.md) from shells to solids. Issue #228.

**Why.** The maintainer chose this on 2026-12-08: a solid mesh is only ever a
benchmark for the shell mesh. A benchmark has to be independent of the model it
checks. A solid made by pushing the shell mesh through its thickness would carry
the shell's own idealisations (one mid-surface, eccentric caps per
[0004](0004-cap-on-skin-mid-surface.md) and [0016](0016-property-only-sub-partitions.md),
idealised T-joints) and would test little. The constructive polygons have none of
those idealisations, and Gmsh is already the kernel's benchmark mesher. It is the same
reference [0030](0030-trailing-edge-treatment.md) already uses at the trailing edge
(rule 6: the exact solid, not PreComp).

**Follows.**
- No native solid mesher. Solid meshes come from `mesh.gmsh` only, and
  `gmsh` is still imported only when a `mesh.gmsh` function runs.
- A solid mesh is never a production mesh and no consumer is told to use one
  in place of `shell_mesh`.
- Solid regions and elements carry the same partition and sub-partition keys as
  the shell mesh, so a consumer can compare the two region by region.
- Planned: `SectionCut.solid_regions()` and `mesh.gmsh.section_solid_mesh`
  first; blade or span-range solid volumes only if a 3D check is needed
  (plan row L10). Done: `mesh.gmsh.section_solid_mesh`, and `mesh.gmsh.span_solid_mesh`
  for the layered solid of decision 0049 (#228).
- Amended 2026-12-12 by the maintainer's boundary supplement: the section-plane regions
  (`SectionCut.solid_regions()`, decision 0040) are also a hand-off to section models,
  not only a benchmark. They carry the partitions' layer keys, never a laminate or a
  material, and the kernel does not mesh them for a section solver.

*Amended by [0049](0049-kernel-ships-the-solid-mesh.md) (2026-12-15): the kernel now ships a native partition-conformal solid mesh, the section-plane mesh and the layered blade solid; Gmsh stays the benchmark mesher.*
