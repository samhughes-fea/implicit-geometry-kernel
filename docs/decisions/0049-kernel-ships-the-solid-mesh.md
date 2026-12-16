# 0049. The kernel ships the solid mesh too: a partition-conformal solid mesher beside the shell mesher

*Decided by the maintainer on 2026-12-15 (issue #357, BG-106). Amends
[0032](0032-solid-geometry-for-benchmarks.md) and its 2026-12-12 amendment, and the
`SCOPE.md` lines that kept solid meshes out of the kernel.*

**Decision.** The kernel owns two production meshes, built on the same partitions,
skeleton and layer intervals:

1. the partition mid-surface conformal **shell** mesh (decisions
   [0005](0005-kernel-shell-mesh.md), [0015](0015-partition-mesher.md),
   [0021](0021-curved-second-order-shell-mesh.md)), unchanged;
2. a partition-conformal **solid** mesh, in two forms:
   - the **section-plane mesh** of a section jet or cut, on either plane: each region
     that tiles the section ([0042](0042-section-regions-tile-the-section.md)) meshed
     as structured `(a, n)` patches from a shared skeleton, every layer interface
     ([0036](0036-position-through-the-wall.md)) and region boundary a mesh line, so
     the mesh conforms with no ties; quadrilaterals, linear and quadratic with
     mid-side nodes on the true curves, and triangles only where a region degenerates;
   - the **layered blade solid**: the section-plane meshes swept between the shell
     mesh's stations into layered hexahedra (wedges where a region degenerates),
     linear and quadratic, conforming with the shell mesh's partitions and the layer
     extents ([0028](0028-layer-extents.md)).

Both carry keys, not stacks: region, partition, sub-partition, layer key and stack
position per element, the wall frame and the fibre reference frame of
[0046](0046-ply-angle-reference-field.md) at each element, each node's parameters
(run, `a`, `n`, and station; [0038](0038-mesh-nodes-carry-their-parameters.md) through
the wall), and the mesh's geometric derivatives: node velocities per layer thickness
([0045](0045-design-derivatives-of-the-field.md)) and span rates of first and second
order (BG-105).

**Why.** The maintainer's request of 2026-12-15: meshing is the kernel's
responsibility, and the kernel should take over solid conformal meshing as it took
over the shell model's blade mesh (shell-fem decision 0002). The section-plane mesh
is geometry a section model was computing on top of the kernel (BG-106, plan gap
G35): offsetting skins, stacking layers and caps, landing web feet, filling the
trailing-edge wedge, and differentiating every node. One kernel mesh means every
solid consumer analyses the same discretised geometry, and the shell and solid
models of one blade share their partitions node for node.

**Follows.**
- 0032 is amended: there is now a native solid mesher, and the kernel meshes the
  section regions for a section solver. What stays from 0032: a solid built by
  pushing the shell mesh through its thickness is not a benchmark of the shell mesh;
  the solid mesher works from the regions and layer intervals, not from the shell's
  idealisations. Gmsh stays the benchmark mesher for shells and solids
  ([0019](0019-gmsh-benchmark-wrapper.md)) and is never a production mesh.
- No materials, ply angles, element formulations or stiffness: consumers bind layer
  keys to laminates and own their elements ([0001](0001-geometry-only.md)).
- Prerequisites: the regions must tile (SG-044, SG-045, BG-104).
- Checks with the code: element areas add to each region's area; each layer interval
  is a union of element rows; Jacobians positive; stored parameters recover the
  positions; geometric section properties converge to the Green's theorem values (V3);
  the layered solid's volume per region converges to the region's swept area.
- The API enters as provisional (U5) until the first consumers have switched.
- Consumers that mesh a blade section's solid themselves deprecate that code once the
  kernel release ships, as the shell model did.
