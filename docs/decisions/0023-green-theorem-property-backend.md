# 0023. Green's theorem is a second property-integration path beside the quadtree

**Decision.** Section properties have two integration paths for the walls and
cores: area integration (the quadtree, and the shoelace on each wall polygon in
`"hybrid"`, the default) and boundary integration, backend `"green"`. The green
backend emits the same polygons, recognises which edges of each label's ring sample
the aerofoil or one of its inward offsets, and integrates those on the section-curve
spline and its parallel curves (R7.20), keeping only the cuts straight. It is opt in
(`SectionOptions(props_backend="green")` or `SECTION_GEOMETRY_PROPS_BACKEND=green`);
`"hybrid"` stays the default and the golden numbers do not move.

**Why.** The polygon's error is second order in the aerofoil's point spacing (R7.8),
and on a real section it, not the integration, sets the accuracy of the walls. The
spline through the same points converges faster and its moments are exact (R7.16);
the missing piece was knowing which polygon edges are curves (maintainer, 2026-12-03:
"the Green's theorem property integration method should sit alongside the quadtree
area integration method as two property integration paths").

**How the edges are known.** Not from the geometry alone: guessing from the distance
to the aerofoil mistakes cut lines near the trailing edge for offsets. Instead,
`section.boundary.record_offsets` records every inward offset the emitter makes, and
an edge is an arc only if both ends sit on one edge of the aerofoil polygon or of a
recorded offset; polygon Booleans keep their input vertices, so the match is exact.
The emitter itself is unchanged; it gained only `chord_frame=True`, to return its
polygons before the twist is applied.

**Follows.**
- New wall or core constructions that want curved edges in the green backend must
  build them from `offset_polygon_inward` of the aerofoil polygon (they do today). A
  region built some other way is integrated as its polygon.
- The spline's corner angle for properties is 75 degrees, above a uniformly sampled
  NACA leading edge (about 34 degrees at 161 points per side, 47 at 81, 65 at 41)
  and below any sharp trailing edge. It was 45 degrees in #164, which took the
  leading edge of an 81-point section for a corner.
- Section-property sensitivities differentiate the same tagged boundaries (R7.19).
- Not done: integrating the source aerofoil's own analytic curve instead of a spline
  through its samples. It would remove the leading-edge limit, but changes which
  curve is the section's geometry, so it needs its own decision.
