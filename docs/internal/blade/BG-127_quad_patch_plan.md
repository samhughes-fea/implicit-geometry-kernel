# BG-127 follow-up plan for regular shell quads at topology events

**Status, 2026-12-20.** The historical web-bay and seed-guide meshes are the
comparison baseline. The per-station closure, seed guides and aft allocator
are integrated through the public mesher. Regression probes cover the
exposed pressure-side strip opening with four webs live on both sides.
The goal is to qualify one 3D patch construction across geometrically feasible
blade concepts, mesh spacings and shell sub-partitions.

Patch boundaries follow the 3D traces of web feet, cap and band edges, the
TE seam or skin-only guides. Their starts, stops and changes of incidence
give the topology vertices. The station-based construction samples these
traces on span rows, adding rows for supported events such as a web seed
or change in the physical TE closure. Each aft seed foot supplies its own
local x/c to trace inboard on the corresponding SS or PS midsurface.
[Spatial topology follow-up](../../d/D7_bug_log/BG-127_local_transition_plan.md#spatial-topology-for-patch-construction)
[BG-127 evidence and figures](../../d/D7_bug_log/BG-127_bay_partition_proposal.md)

The [root cause review](../../d/D7_bug_log/BG-127_bay_partition_proposal.md#root-cause-review-2026-12-20)
records the original geometry measurements and identifies the historical
mesh builds used for comparison.

## 1. Freeze the failures and the comparison baseline

1. Use the public `shell_mesh` entry point with the example 09 geometry. Run
   `4D-F-PA-10R` at h = 0.12 m. Locate the pressure-side TE strip at
   z = 1.2–1.309 m by its span, skin side and bounding features. Record its
   actual connectivity. At the 1.2 m row the fourth web foot and closure
   boundary are 0.51 mm apart. The worst quad has edge lengths of about
   116 mm and 0.064 mm, an aspect ratio of 1,827 and a scaled Jacobian of 0.94.
2. Record the current four- and five-web results at h = 0.04, 0.08, 0.12 and
   0.20 m. Include root-to-maximum-chord quality and the neighbourhoods of the
   actual seeds and outboard terminations. A run at the default gallery
   spacing alone can miss the sliver seen at 0.12 m.
   In the five-web regression, require a nonempty selection for each expected
   patch and cover its whole event interval. Its current three nearest-row
   probes can skip a renamed or missing patch and miss an outlier between rows.
3. Reproduce two event failures with a controlled section oracle. In the first,
   a web enters and exits between consecutive defining sections with the
   same endpoint state. In the second, two distinct events are 0.4 mm apart
   and station deduplication merges them. Add a geometry-backed case where
   the loft permits a short live interval.
4. Save a compact table with concept, geometry inputs, h, event and patch
   identifiers, bounding features, span interval, element counts and the
   quality measures in step 6. Match features across runs by geometry and
   identity. Node and element indices may change with spacing.

**Exit check.** Each failure is reproducible independently of the rendered
view. The event probes and the four-web sliver can be rerun while developing.
[Current end-to-end regressions](../../../tests/test_shell_topology.py)

## 2. Find where the TE strip becomes narrow

1. At the affected rows, measure the arc width between the real fourth-web
   pressure foot and the real closure boundary on the midsurface. Sample
   adaptively around their closest approach. Repeat for the five-web case
   and on SS to determine whether each pair crosses, touches, or stays
   physically distinct.
2. Trace those same bounds through ring ordering, the graded edge measure,
   the count allocation, strip stitching, and vertex relaxation. Record
   width, minimum requested edge count, allocated count and actual spacing
   at each stage. Check whether the initial allocation carries excess
   columns into the narrow row and whether relaxation redistributes them
   inside the strip.
3. Compare runs across h with the geometry held fixed. Check whether the
   worst row moves because an existing near-contact is sampled differently
   or because the mesher changes the constraints or strip connectivity.
4. Check the material data across the two real boundaries. Record which
   constraints must remain separate and which can share a node when they
   represent the same geometric point. Keep the geometry of both boundaries
   when their separation is real.
5. At an opening, measure the one-sided tangents to both boundaries in 3D.
   Record the attainable corner at the contact separately from the aspect
   and skew of ordinary quads. On the example PS opening the tangent angle
   is about 11.6 degrees. An acceptance target above that angle at the apex
   would require changing the boundary geometry.
   Repeat with finer section sampling to check convergence. The closure is
   cut at the nearest run vertex to each measured face end, so the location
   and angle from one discretised section model carry that sampling error.

**Exit check.** Attribute the 1,827:1 quad to measured geometry width and
specific decisions about column counts or node placement. Use this trace to
choose the smallest effective change in step 5.
[Aft column allocation and stitching](../../../src/implicit_geometry_kernel/mesh/shell/aft_patch.py)

## 3. Make topology events independent of the mesh rows

1. Gather authored web ends, band windows and other declared span limits
   before choosing automatic or explicitly requested mesh rows. Use stable
   feature identity for each event so a cap name that changes at a cut can
   still be tracked.
2. Investigate continuous geometry measures for detection, including whether
   a web axis reaches the available skin and the signed gap between relevant
   boundaries. Split the search at defining knots and known changes in the
   governing geometry. Search for interior crossings and tangencies even
   when the endpoint states match. Use an interval bound where the geometry
   representation supports it. Where only sampled states are available,
   document the search resolution and report an unresolved interval if the
   observations cannot distinguish competing event sequences.
3. Record the root bracket, affected members, and topology on each side.
   Include cap/closure contact even when the live webs and the presence of
   the named TE closure agree on both sides. Treat the birth of exposed PS
   or SS skin independently of a physical pinch of the whole closure.
   Build the web from its verified live span intervals. Retain separate rows
   for events that bound a genuine interval. Events that share a cut can
   share the row while retaining their own identities and side states.
   Deduplicate ordinary spacing rows against those event rows using the
   geometry and span tolerances.
4. Verify the event list before generating connectivity, with tests for a
   short-lived web, an authored end, two nearby events, coincident events,
   a repeated live interval, and an explicit station list that skips the
   event. Vary h and the supplied rows to check event locations and member
   states to the detector's documented tolerance.

**Exit check.** Every confirmed live interval has its own first and last
row. The result respects the physical web extent and exposes an unresolved
case explicitly with its feature and span bracket.
[Existing event detection and station merging](../../../src/implicit_geometry_kernel/mesh/shell/stations.py)

## 4. Build conforming patches between event rows

1. For each event interval, enumerate the live webs and the active skin,
   cap and band boundaries. Construct the SS and PS patch adjacency from
   these constraints. Give shared boundaries a single ordered sequence of
   nodes, including at a junction used by a web or a transverse member.
2. Match the separate SS and PS rootward guides to their real seed feet.
   Track each guide on its skin within its bounding arc. Where the exact
   seed x/c is unreachable inside the bay, use the in-bay continuation,
   record the resulting x/c deviation, and verify that the guide stays
   ordered and joins the seed. Treat contact with a physical boundary at an
   interior station as a patch layout case.
3. Handle the changes in adjacency at a web seed or termination and at a
   cap or band edge. A seed converts an interior skin guide into a shared
   web-foot boundary. A termination can join adjacent bays while retaining
   interior columns for connectivity. Physical cap and band steps remain
   element edges and continue to supply their existing property ownership.
4. Exercise closure changes separately. Track the actual geometry of each
   side of the TE closure through interruption and through a true pinch.
   Use ordinary SS and PS skin as all-quad patches and report the physical
   closure's transition triangles separately under the existing convention.
   Any all-quad requirement for the physical closure would need a verified
   closure transition and boundary counts that admit a quadrilateral fill.

**Exit check.** The patch boundaries join exactly at every event row. Web,
skin, ribs and tip use shared node IDs where required. Existing partition
ownership, layers, thickness and eccentricity checks pass.
[Physical skin bay construction](../../../src/implicit_geometry_kernel/mesh/shell/partition_mesh.py)

## 5. Resolve the narrow TE strip with local column transitions

1. Start with the reproduced four-web interval. Use the measured minimum
   strip width and its spanwise variation to choose the local chordwise
   count and span spacing. Include the constraints on both bounding
   sides of the strip. Preserve the grading in adjacent bays so the
   repair does not concentrate poor elements at the next shared edge.
   Use the actual span-edge length and strip width to check whether even one
   column can meet the aspect target. Apply feasible count bounds inside the
   shared allocation, and refine or change the local patch topology when the
   bounds conflict with conformity. Check the number of elements added in
   unaffected bays when refining shared station rows.
2. Try the smallest conforming layout that reduces the forced count through
   the narrow part. Where opposite edge counts agree, retain the mapped
   quad strip. Where they differ, choose compatible shared edge counts and
   evaluate a local all-quad transition that distributes the count change
   across the wider part of the patch. Verify edge parity for a quad-only
   fill, shared-node connectivity and consistent winding before relaxing
   interior nodes.
3. Use the spatial width and measured corner shear to choose whether to
   change column count, adjust span spacing, or relax interior nodes on the
   midsurface. Limit adjustment to the affected interval and its conforming
   neighbours. Keep the two real edges and the seed junctions fixed to their
   geometry. A truly pinched or unresolved interval should identify the
   limiting geometry in its result or diagnostic.
4. Compare against the baseline before selecting a layout. Inspect the
   original sliver and the surrounding patches, including the first row
   outboard of each seed. Check for a new worst element, an increase in
   work across the blade, or an ownership change caused by the transition.
   Record section-build time, meshing time and added rows and elements to
   show how cost changes with h and the number of events.

**Exit check.** The four-web sliver regression fails on the baseline and
passes with the new layout. The same algorithm handles analogous strips on
both skins and on the five-web and leading-edge-anchored layouts.

## 6. Establish and run the qualification matrix

1. Run strict conformity and junction checks and verify the element type
   per patch. Measure per-patch worst and 95th-percentile aspect ratio, worst
   corner angle, minimum scaled Jacobian, worst warpage, and the shortest
   chordwise edge relative to h. Save the location and bounding features of
   outliers. Review limits against the baseline and the intended FE use
   before setting numeric regression thresholds. Qualify the root and
   transition and each outboard event neighbourhood independently, so a
   narrow strip cannot disappear into a blade-wide percentile.
2. Run the focused cases on each change. Cover the two clipped aft layouts
   across the four investigated spacings, the near-contact and hidden-event
   probes, explicit station rows, spline and polyline sections, and a
   material band whose edge meets a web foot or the closure. Include a
   close-event pair and an exact shared event row.
3. Rerun all 18 example 09 meshes at gallery spacing and repeat the public
   shell, skeleton, shape-quality, export and snapshot checks. Compare
   the affected patches and record any justified changes outside them.
   Regenerate the gallery and verify the SS and PS traces in the unfolded
   view and the XZ and YZ projections.
4. Expand to the catalogue keys across web count, structural family,
   flapwise and chord-normal orientation, and LC, LE and PA anchoring.
   Use a common feasible geometry by family where possible. Cover round
   root blends, tapered and twisted blades, sharp and finite-width TE,
   representative band steps, and rib counts. Report geometry
   infeasibility, meshing failures and completed quality results distinctly.
   Rerun the chord-normal PA cases on a section fixture that builds, and
   complete the previously inconclusive five-web family C PA case.
   Repeat a small set on uniformly rescaled geometry with h scaled by the
   same factor to check that close-event treatment and quality do not depend
   on the nominal blade length.

**Exit check.** Every feasible case in the stated matrix meets the
conformity and per-patch quality criteria, or is listed with its unresolved
feature and span interval. Record the geometry and spacing range actually
qualified, the closure policy, and any remaining limits in the D manual
before expanding the supported claim.
[Existing shape metrics](../../../src/implicit_geometry_kernel/mesh/quality/metrics.py)

## Local execution record

1. Both PA cases reproduce the opening in the section graph. The new
   regressions select the pressure-side patch by its partition and contact
   interval. They require a nonempty all-quad patch and check both aspect
   and corner angles.
2. The D manual records the measured gap, the propagated column count and
   the geometry of the acute contact. Tracking the cap end by the cap's
   side and role removes a duplicate held line when skin replaces closure
   as its neighbour.
3. The station tests cover a change inside two equal endpoint states and a
   geometry-backed live interval shorter than 1 mm. The detector uses a
   finite stencil. Catching all live intervals below its sample spacing
   still requires a continuous geometry bound.
4. The public mesher connects each detected live interval and uses the same
   web-foot nodes on its adjacent skin bays. The per-cut closure footprint
   supports the existing closure triangles. Spline sections and a
   pressure-skin band sharing the closure boundary were exercised.
5. The shared count solve and local span grading reduce the sliver at
   automatic spacing while keeping ordinary skin as quads. Conforming
   count transitions with interior nodes on the skin remain an option
   where geometry or explicit rows make shared column counts unsuitable.
   Such a template needs node-parameter and consumer checks because the
   shell currently stores its skin and web nodes on shared station cuts.
6. The D manual records the qualification measurements. A strict pass
   verifies conformity and positive Jacobians. Aspect ratio and worst
   corner angle have separate limits and are recorded even for strict passes.

## Follow-up implementation and remaining checks

1. Search exact section cuts at defining stations, declared member limits
   and span-law knots, with four subintervals between the knots. The same
   search checks the SS and PS cap/closure changes. A failed cut inside a
   bracket reports that bracket as unresolved. Band window ends stay
   prescribed rows. A continuous bound for an event between probes is
   still needed. An experimental closure-to-bond anchor at 2.811810 m on
   the five-web example passed strict checks and increased the worst
   aspect ratio outside the aft root/transition from 264.91 to 296.94.
   The closure-to-bond case still needs its own transition layout.
2. A projected cap boundary can create a short edge at a real web foot.
   Allow its columns to redistribute where the projected line has no
   material step to represent. Check both bays sharing that station.
   A narrow strip between a real cap and a prescribed seed guide needs
   a different treatment because its edge width is fixed.
3. Keep the comparison by feature interval. The fifth-web seed, the
   pressure-side opening at 1.1975 m, the fifth-web termination and the
   fourth-web termination have different limiting edges. The current
   allocation can change the count through the physical closure and
   maintain the all-quad ordinary skins. A local all-quad template is
   still needed where a count change must take place entirely in skin.
4. Use the matrix to distinguish conforming builds from shape
   qualification. The next sizing experiment is a second local
   check on automatic rows, using the measured 3D edge length after
   inserting a row. The tapered 5C outlier first appears on a row added
   by span grading. Dividing that interval into five in a prescribed-row
   trial cut its closure aspect from 253.13 to 51.42. The four extra
   shared rows added 535 shell elements. A local automatic transition
   needs the same conformity while limiting refinement of adjacent
   patches and retaining the original station rows.
