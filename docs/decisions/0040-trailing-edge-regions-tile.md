# 0040. The trailing edge is one set of regions that tile its zone

*Accepted by the maintainer on 2026-12-12 (issue #282, PR #283).*

**Decision.** At every station the trailing edge is treated by at most one region kind
from [0030](0030-trailing-edge-treatment.md): a closure on an aft-facing face, a bond
behind the point where the two stacks meet, or neither on a sharp edge. The region joins
the skin loop where the two trailing-edge skins end. In the section plane, the skins, the
closure or bond, and the joint and foot-band regions of
[0016](0016-property-only-sub-partitions.md) are intervals in `(a, n)` of their hosts
(decisions 0036, 0037) and tile the trailing-edge zone with no gap or overlap. These are
the regions `SectionCut.solid_regions()` returns (plan L10,
[0032](0032-solid-geometry-for-benchmarks.md)); a section model may mesh them.

**Why.** The bond, the closure and the foot bands each have their own placement rules
today. A section model that meshes the trailing edge rebuilds them, and its defects sit
in that rebuild. One tiling, checked by area, makes the shell mesh, the section regions
and the solid benchmark describe the same material.

**Follows.**
- Closure checks in `tests/canonical/test_trailing_edge_regions.py`: on a flatback to
  sharp blade, each station has at most one treatment and both kinds occur; a closure's
  ends are the trailing-edge skins' ends and a bond starts where both skins end. All pass
  on 0.9.11.
- The area tiling check is added with `solid_regions()` (L10). Using the regions as a
  section model's mesh input, not only as a benchmark, amends 0032 and is the
  maintainer's call.
