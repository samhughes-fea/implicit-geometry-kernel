# BG-127 follow-up plan for local conforming transitions

The [previous plan](../../internal/blade/BG-127_quad_patch_plan.md) covers event
detection, persistent web-foot guides and catalogue qualification. This
follow-up addresses the pressure-side openings and the departure from the
physical trailing-edge closure while preserving the existing SS and PS
web-bay boundaries.

## Pressure-cap subdivision at closure loss

**BG-127 remains open.** In each of the four recorded 5D interruption configurations, the two-block pressure cap removed all detected 3D intersections. On the 80 mm automatic mesh the cut starts at the closure endpoint at z = 1.887274 m, turns across the section there and ends on the existing inboard row. The cap keeps its 14 perimeter intervals. Both subpatches share every node on the cut. The seven intersections and six reversed facets in the previous harmonic layout fell to zero. The shortest cap edge increased from 2.65 nm to 64.1 µm, the length of the shortest fixed perimeter edge.

The 80 mm automatic cap still has a 4.25° minimum angle, 54.9 maximum aspect ratio and 640 maximum neighbour shell-volume ratio. The adjacent closure reaches aspect 342. On the other three meshes the minimum cavity quad Jacobian remains negative on the suction cap. Both prescribed-row cases also invert closure quads. The forward skin and web each retain a triangle at the shared contact in all four trials. The selector matched no 4D interruption in the earlier matrix.

The next experiment should keep the loss corner and its shared cut, then solve the edge counts and spacing jointly on the pressure cap, suction cap and closure across loss and recovery. Track the short fixed edge and test how far its spacing must propagate to recover regular corner angles and neighbour volumes. Include the forward skin and web in the parity solve before embedding an all-quad candidate. Repeat the four interruption cases first, then use the other matrix windows to check the event selector and unrelated patches. [Measured results and reproduction](../../../examples/blade/09_blade_concepts/blade_skin_quad_partitioning_maths_report.md#11-subdivide-the-continuing-pressure-cap-at-closure-loss)

## Shared web-foot contact trial

**Status: open.** The experiment locates a change of physical owner on either
foot of the common live web bounding a TE event window. Its trigger is a
change between the two one-sided section cuts inside an existing element edge.
It records the bracket, the 3D point, the host edge and all three incident
faces. The split uses one node ID on the aft skin, forward skin and web.
Both pieces of the edge must have incidence three in the assembled mesh.

In the 5D automatic 80 mm mesh, the pressure cap still covers 4.827 mm
of arc between the foot and closure immediately before the contact at
z = 1.977519 m. The closure owns that arc immediately after it. The two
attached quads each gain a fifth boundary edge. With their opposite
boundaries fixed, an all-quad fill on either face is impossible by parity.
We tested a triangle and a quad on each face and a modulus-ranked layout
in the adjoining aft skin. Both node placements introduced seven aft-skin
intersections. All seven lie around the closure loss at z = 1.88715–1.88727 m.
The shortest edge joins two free pressure-cap nodes and measures 2.65 nm after
harmonic placement. Trial a different subdivision of that pressure-cap face.
The separate automatic root wedge had no between-node contact in the
tested cavities. [Before-and-after map](../../../examples/blade/09_blade_concepts/web_contact_trial/5D-F-PA-10R_0.08_auto_interruption_48.png) · [Physical measurements](../../../examples/blade/09_blade_concepts/blade_skin_quad_partitioning_maths_report.md#10-split-a-shared-web-foot-edge)

The existing 5D secondary-web regression measured a minimum aft-skin
corner of 58.438° on the production 80 mm mesh. It requires more than
60°. The same test failed with the same angle before this trial. Keep
this check alongside strict shell construction when testing a repair.

The matrix repeated 192 strict baseline builds. Of 20 selected 4D/5D windows,
19 assembled a shared split and all 19 were rejected. The automatic
5D 80 mm root wedge produced no embedded candidate. [Matrix measurements](../../../examples/blade/09_blade_concepts/web_contact_trial/qualification.csv)

## Spatial topology for patch construction

Define the patch graph on the 3D shell. Its edges follow the web-foot,
cap, band and closure traces. Its vertices mark a seed, termination,
intersection, contact, split or merge. A physical contact that persists
along a curve contributes that curve and its endpoints. Record each
vertex's XYZ coordinates, incident patches and location in their surface
charts. XZ, YZ and XY views project this same geometry.

For a truncated TE, track the two corners separately. At a blunt or
cylindrical TE, track the limits of the aft-facing arc on their respective
skins. Two ends with the same span and chord projection can still be
separated in the thickness direction. A cap can also meet a closure
along an oblique trace. Close the feature graph where the geometry and
incidence require it, then use those edges to construct shared mesh
boundaries. The current mesher represents selected changes using section
rows. The extension needs to preserve feature identity and node sharing
when a patch boundary lies between sections or is oblique to them.

Qualify the extension with an oblique cap or band intersection, a
same-section SS/PS pair with separate nodes, a tangency with unchanged
feature order, and a true SS–PS merge at a bond. Match each event by
physical feature identity before measuring mesh quality in its local
neighbourhood.

## Patch graph, shared counts and modulus

The root wedge crosses a change in the section graph at z = 0.062132 m on 4D and 5D. The pressure-side endpoint of the named closure moves 4.800 mm across the observed bracket. On 5D the mid-cut of the 5.74° closure triangle lies on the pressure cap to within 0.002 mm. Resolve that boundary before remeshing the wedge. A coupled count trial found one candidate transition face, and a separate 4D skin/closure trial used modulus to rank shared column allocations. The study records the fixed interfaces, admissible count changes, actual cell quality and remaining geometry checks. [Example 09 investigation](../../../examples/blade/09_blade_concepts/blade_skin_quad_partitioning_maths_report.md#6-bg-127-investigation-on-the-example-09-meshes)

## Qualification across concepts

### SS and PS reflection at the transition TE

The Example 09 gallery records section-arc maps and physical element quality for both edges of all 18 concepts at the gallery pitch of 80 mm. Zero follows the physical seam through the named closure, including rows where a cap reaches the seam. Measure the two closure widths along the section graph first, then compare the mesh nodes on that same row. [Map definitions and regeneration command](../../../examples/blade/09_blade_concepts/README.md#reading-the-shell-maps)

| Concept | Maximum SS/PS closure-width difference (mm) | Maximum reflected-node gap (mm) | Minimum quad scaled Jacobian | Maximum quad corner skew (°) | Maximum quad aspect | Maximum quad neighbour volume ratio |
|---|---:|---:|---:|---:|---:|---:|
| 2D-F-LC-10R | <0.001 | 75.3 | 0.811 | 35.4 | 2.94 | 3.56 |
| 4D-F-PA-10R | 217.0 | 36.9 | 0.897 | 26.1 | 41.5 | 48.0 |
| 5D-F-PA-10R | 219.1 | 36.5 | 0.848 | 31.6 | 20.6 | 52.5 |

These extrema cover the transition TE chart and can occur on different rows or elements. On 5D at z = 0.065683 m, the named closure extends 225.4 mm toward SS and 6.3 mm toward PS. On every concept with three or fewer webs, its two widths agree within 0.001 mm throughout the sampled transition window. The two-web control still has a 75.3 mm node mismatch and much smaller quad aspect and volume jumps. Forcing the rows to mirror each other would move real cap/closure boundaries on 4D and 5D. [5D row measurements](../../../examples/blade/09_blade_concepts/figures/5D-F-PA-10R/conformal_maps/row_symmetry.csv)

BG-127 remains open. On 5D the minimum scaled Jacobian over the displayed skin is 0.197 on closure triangle 98. The largest quad corner deviation is 31.6° on the trailing-edge suction cap. A repair trial should preserve the measured closure endpoints and compare candidate column counts and node placement on the incident patches. Check adjacent-cell volume ratios along with aspect and skew, and report closure triangles separately from quads. [5D per-patch quality](../../../examples/blade/09_blade_concepts/figures/5D-F-PA-10R/conformal_maps/patch_quality.csv)

### Patch-graph qualification

The local mapping trial measured a finite-width handoff at the fifth-web seed. Immediately before loss, the 5D closure covers 13.405 mm of suction-side arc from the seam. Between the two event brackets, suction and pressure caps meet at the seam. The first recovered closure covers 13.332 mm of suction-side arc. The two ends of the original bay both have a named closure. Its lower and upper element labels alone cannot describe the intervening ownership. [Boundary traces and mapping method](../../../examples/blade/09_blade_concepts/blade_skin_quad_partitioning_maths_report.md#9-map-the-local-closure-handoff)

The automatic 80 mm cavity between the aft web feet has 11 exterior edges. Extending it by one bay outboard gives 13. The next enlargement has 16, but a physical interface meets the pressure web foot at z = 1.977519 m, between its existing nodes at 1.962411 and 2.000042 m. A local split on that web interface would require a conforming change on its adjoining faces. The experiment records the obstruction and separately evaluates a layout with one closure triangle on the original exterior. [Original and candidate 5D meshes](../../../examples/blade/09_blade_concepts/event_map_trial/5D-F-PA-10R_interruption_48.png)

The 192 strict baseline builds yielded 20 local trial windows across the gallery and catalogue comparisons. Thirteen had no feasible tested cavity and all seven embedded candidates were rejected. In the 5D 80 mm interruption bay the harmonic placement changed minimum quad scaled Jacobian from 0.848 to −0.040, maximum quad aspect from 17.6 to 342 and the maximum quad neighbour volume ratio from 9.37 to 562. The section chart had zero folded cells while the 3D check found two intersecting pairs. Extend the next cavity into the incident web face at the between-row contact, sharing the new web-foot node with the skin and cap. [Per-patch measurements](../../../examples/blade/09_blade_concepts/event_map_trial/patch_quality.csv) · [Qualification and root wedge decision](../../../examples/blade/09_blade_concepts/blade_skin_quad_partitioning_maths_report.md#root-wedge-and-matrix-decision)

The patch-graph audit follows each concept's event brackets, checks both ends of the span and includes an event-free control where available. At 80 mm it covered 376 windows on the 18 gallery concepts. At 120 mm it covered 360 windows on all 120 registered constant-section cases. The physical cap footprint crosses the cap-thickness gap rule in both the 4D and 5D root brackets. Preserving that gap at SS/PS seams removed the 4.8 mm endpoint shift but produced a 12 ?m chord edge swept across a full span bay. Releasing optional partition guides still degraded neighbouring quads. BG-127 remains open for a transition patch that couples this geometry event to shared counts and local span pitch. [Matrix results and trial measurements](../../../examples/blade/09_blade_concepts/blade_skin_quad_partitioning_maths_report.md#7-concept-matrix-qualification)

## Local pitch trial and volume checks

BG-127 remains open. A three-parent cavity kept the same exterior nodes and sampled its new nodes on the physical section runs. On 4D at 80 mm it reduced maximum aspect from 6878 to 1156, inverted adjoining cells and raised the largest edge-neighbour volume ratio from 21.6 to 944.9. The summed shell volume in the cavity increased by 16.94%. The 120 mm case and both embedded 5D trials also failed. Keep per-parent volume changes alongside the cavity sum. Opposing changes on the cap and closure can cancel.

The production 5D loft loses the named closure near 1.887274 m and recovers it near 1.893819 m inside the same bay. Inserting both rows across the whole section raised web aspect from 3.17 to 522.94. The prescribed mesh also carries a closure owner into a row where its corners lie on pressure skin. Follow both ends of each physical run through these changes before assigning the transition face and its shared counts. The graph audit now probes inside event-adjacent closure bays. [Paired measurements, chart evidence and reproduction](../../../examples/blade/09_blade_concepts/blade_skin_quad_partitioning_maths_report.md#8-local-span-pitch-at-a-cap-and-closure)

## Station-based repair steps

1. **Freeze the baseline.** Build 4D-F-PA-10R and 5D-F-PA-10R through
   `shell_mesh` with 41 prescribed rows at h = 0.12 m, and at automatic
   gallery spacing. Isolate the 4D pressure strip near the 1.197502 m
   separation and the 5D closure at 2.100185 m. Record the limiting edges,
   owning feature, row topology, shared node IDs and the quality of the
   adjacent and outboard bays.
2. **Classify each constraint.** Compare actual shell graph incidence on
   either side of the event. Distinguish a web foot, cap edge, closure
   endpoint or band edge from a held mesh line. Use each aft web's seed x/c
   and the ordered limits of its SS or PS bay. Measure the real clearance
   before deciding how many columns the strip can support.
3. **Trial the smallest conforming transition.** Freeze the edge traces and
   counts at the ends of the repair interval. Grade rows or replace the
   interior connectivity within that interval. Neighbouring cells that
   share a subdivided edge must use its identical ordered node sequence.
   Keep section sampling, shared web junctions, material ownership and
   closure triangles consistent with decisions 0015, 0018 and 0030.
4. **Check feasibility and compare alternatives.** Where a short edge and
   long span edge share a corner, assess whether grading alone can meet the
   aspect and Jacobian targets on both sides of the shared edge. If it
   cannot, trial a count transition with compatible boundary parity, or
   report the geometric constraint that prevents the requested shape.
   Compare the complete touched neighbourhood and outboard web ends.
5. **Integrate a verified candidate.** Exercise automatic and prescribed
   spacing, changing closure exposure, bands and smooth sections. Require
   improved limiting quality with no inverted cells, missing web feet,
   ownership shifts or displaced outliers. Add a regression selecting the
   actual partition and event interval. Retain reduced-scope fixes only
   where their eligibility is reproducible from geometry and topology.
6. **Run and record qualification.** Rebuild the two PA controls across
   spacings, then the full example 09 gallery for any accepted production
   change. Record maximum and tail aspect, angle deviation, scaled Jacobian,
   cells added, and any layout limitations. Keep BG-127 open until the
   qualifying shell patches meet the shape criteria.

## Local execution record

The 4D prescribed mesh allocates three pressure-side skin columns across
the 0.512 mm opening at the 1.2 m row. The worst confirmed edge pair is
0.169 mm chordwise and 314.585 mm spanwise. On 5D the 5.37 µm edge at
2.100185 m appeared after relaxation moved free closure nodes together.
The 0.185 mm bay on its inboard side comes from the proximity of the
2.100 m requested row and the pressure-side separation. Both rows represent
distinct constraints in this recipe.

The first grading trial reduced the 4D opening's worst aspect but changed
coordinates outside the target interval through z = 5.40 m.
The blanket relaxation-width floor reduced the 5D aspect outlier while
lowering the minimum scaled Jacobian to 0.054. Both trials were superseded
by local changes.

### Integrated changes

- **Physical opening.** Generate candidate section cuts inside a coarse
  prescribed bay. Match the complete ordered skin and member rows at each
  perimeter by shared node correspondence and physical skeleton keys.
  Use the original perimeter coordinates and node IDs, with new section
  rows inside the bay. Candidate bays can be accepted independently.
  Recheck junctions, edge incidence, orientation and shape after replacement.
- **Closure spacing.** Identify free closure nodes next to an edge that
  shrank by more than half during relaxation and gives a quad aspect above
  100. Move the node along its existing section curve between its
  neighbours. Keep its connectivity and ownership and require the incident
  scaled Jacobian and skew extrema to hold separately for quads and
  triangles. The quad and closure triangle counts stay fixed at this event.

### Prescribed-row verification

Both cases use 41 equally spaced requested rows and h = 0.12 m. In each
case the repair adds two cuts inside z = 1.2–1.5 m and preserves its two
perimeter rows. The span-bay repair uses the full section at each added
cut, including the SS skin and webs, to maintain shared edges at all
junctions.

| Case | Measured region | Worst aspect before | Worst aspect after |
| --- | --- | ---: | ---: |
| 4D-F-PA-10R | PS opening at 1.2–1.5 m | 1,859.60 | 58.37 |
| 5D-F-PA-10R | PS opening at 1.2–1.5 m | 1,236.89 | 59.99 |
| 5D-F-PA-10R | Closure at 2.100185–2.181818 m | 15,302.21 | 239.50 |

The whole-mesh maximum becomes 354.56 on 4D and 452.67 on 5D. The 4D
maximum now lies on the existing outboard fourth-web bay. The 5D maximum
is on the fourth web in the short bay immediately preceding separation.
The whole-mesh minimum scaled Jacobian is 0.746 on 4D and 0.270 on 5D.
The short 5D bay still exceeds the aspect target after the closure spacing
correction. Achieving regular quads there requires a transition that
changes the interior counts of the locally affected skin and web patches.
In the repaired pressure strip the minimum scaled Jacobian is 0.909 on 4D
and 0.671 on 5D. In the 5D closure bay after separation it is 0.988. A
trial with three additional cuts after that separation produced coincident
nodes and failed the strict mesh check.

### Matrix checks

- All 18 example 09 meshes passed the strict checks at h = 0.08 m. Their
  cell counts and recorded per-patch aspect, angle, skew and Jacobian
  measurements matched the earlier gallery run.
- Both PA concepts also passed strict checks at h = 0.04, 0.12 and 0.20 m
  with automatic rows. Their worst whole-blade shape metrics matched the
  earlier sweep. The 0.04 m cases still have outboard quads below the 0.3
  scaled-Jacobian target.
- The half-scale, double-scale and band cases passed the strict checks.
  The prescribed spline case also passed the strict checks and still has
  a 1,860:1 pressure-strip outlier. The local repair remains subject to
  matching perimeter rows and acceptable shape on each affected bay.
- Both prescribed-row regressions verified the added sections and exact
  exterior element coordinates, ownership and property data. The shell,
  partition, Jacobian, quadratic and VTU test run passed 80 tests with two
  skips. The section, blade and API snapshot checks passed.

### Maximum-chord closure-to-bond junction

The reported pinch in the 5D maximum-chord TE view includes two closure
triangles between z = 2.805195 and 2.883117 m at h = 0.08 m. Their smallest
corner is 0.95° and minimum scaled Jacobian is 0.033. Exact section cuts
bracket the physical closure-to-bond change near z = 2.811810 m. The mid
ring seam continues through the change, where the SS and PS skins share
the bond junction specified by decision 0030. The coarse mesh extends
the terminal closure to the next regular station, distorting the faces
around that physical junction.

The mesher now trials the first verified bonded cut inside a poor closure
bay. The trial fixes the counts, coordinates, and ordered edge sequences
at its perimeter. Free skin columns at the changeover can align with those
rows while real cap, web, closure and bond constraints remain fixed. The
mesh keeps the trial only when the closure triangles improve, adjacent
skin and web quads meet the shape checks, and the strict junction and mesh
invariants hold.

On 5D at h = 0.08 m, the bond now begins at z = 2.811810 m. The two
terminal closure triangles' maximum aspect fell from 59.83:1 to 5.28:1,
their minimum angle rose from 0.95° to 10.85°, and their minimum scaled
Jacobian rose from 0.033 to 0.351. The adjacent ordinary skin quads have a
minimum corner of 71.95° and minimum scaled Jacobian of 0.951. The mesh
adds 122 elements inside the repair bay. The regenerated
[5D maximum-chord TE figure](../../../examples/blade/09_blade_concepts/figures/5D-F-PA-10R/regions/max_chord_te.png)
shows the new junction row just outboard of the last finite closure row.
The regression verifies that the two skins and the bond share the node
at the handoff and that element coordinates, owners and properties outside
the bay match the baseline. All 18 gallery meshes passed strict checks.
4D also uses the handoff row. Both concepts kept their previous
whole-blade quad aspect, skew and scaled-Jacobian extrema.

### Root-to-transition closure and fifth-web seed

The 5D transition TE view covers the root through z = 2.10 m. At gallery
spacing the closure triangle in the bay from z = 2.037674 to 2.100185 m
has edges of 4.03, 62.81 and 62.95 mm and a minimum angle of 3.67°.
At the fifth-web seed, the exposed closure length changes from about
237 mm on the preceding cut to 22 mm at the seed as the adjacent cap
runs reach the aft face. The worst pressure-side cap quad after the
seed has a 2.41 mm edge and reaches 33.77:1 aspect ratio.

These are finite-closure and cap-foot events. They precede the
closure-to-bond handoff at z = 2.811810 m. The grading trial holds the
physical section geometry, shared nodes and property ownership at each
bay perimeter while testing less acute closure triangles and a shorter
span pitch next to the fifth-web foot. Two vertices of the limiting closure
triangle sit on fixed features. Moving its third vertex alone leaves the
small edge constrained by the surrounding cells. The first midpoint trial
improved the closure at z = 1.811–1.849 m. The limiting triangle and narrow
fifth-web cap edge required a different allocation of the shared columns.

The automatic span mesh now trials one exact section cut inside each
selected finite-closure bay. The column allocation favours shorter bays
for closure triangles. A trial keeps the SS and PS web feet, node
sequences and coordinates at the original perimeter rows. It also keeps
existing property owners and checks each newly exposed run against its
own section. Acceptance uses triangle angles, aspect and scaled Jacobian,
along with the surrounding quads' aspect, scaled Jacobian and skew.

At the gallery spacing of 0.08 m, four 5D bays accepted a cut between
z = 1.811 and 2.100 m. Two 4D bays accepted a cut between z = 0.664 and
0.814 m.

| 5D patch | Metric | Before | After |
| --- | --- | ---: | ---: |
| Closure, z = 2.038–2.100 m | Minimum triangle angle | 3.67° | 7.36° |
| Same closure bay | Minimum triangle scaled Jacobian | 0.127 | 0.252 |
| Same closure bay | Maximum triangle aspect ratio | 15.61 | 7.80 |
| Skin at fifth-web seed, z = 1.887–1.962 m | Maximum quad aspect ratio | 33.77 | 17.58 |
| Same seed bay | Minimum skin quad angle | 63.59° | 58.44° |
| Same seed bay | Maximum skin quad skew angle | 26.41° | 31.56° |
| Full 5D transition view | Maximum skin quad aspect ratio | 33.77 | 22.64 |
| Full 5D transition view | 95th-percentile skin quad aspect ratio | 2.67 | 2.94 |

At that stage the worst 5D closure triangle in the displayed window
was near z = 0.704–0.744 m at 4.32°. A sharper local bound on quad skew
and explicit rows for the newly sampled run changes remain part of the
event-grid work. Finite-face grading currently applies to automatic span
stations. The regression checks the closure at z = 2.100 m, the pressure
cap at the fifth-web seed, the maximum-chord bond handoff and the exterior
of every repaired bay. All 18 gallery concepts passed strict shell checks
at 0.08 m. Element counts changed on 4D and 5D.

Before the follow-up below, the prescribed-row 5D topology fixture fell
below its 50° minimum skin quad angle. The earlier narrow-strip repair
inserted a row at z = 1.210233 m, where the first pressure-side quad
outboard of the 1.200 m section had angles of 42.14° and 137.87°.

## Diagnose distortion against the patch boundaries

1. Reproduce the prescribed-row pressure-side opening and the automatic
   finite-closure outlier on 5D. Keep 4D as a control. Identify each outlier
   by its host, side, bounding feature traces and topology-event interval.
   Record the owner row and element edge coordinates for reproduction.
2. Inspect the section graph on each side of the event. Compare the
   physical width and the feature order with the mesher's span and
   chordwise edges. Identify which end nodes follow web feet, cap edges,
   closure endpoints or held guides, and which can slide on their section.
3. Trace the same patch through column allocation, stitching, relaxation
   and any local span repair. Separate a topology mismatch or a physical
   bottleneck from a poor column count or node distribution. Trial a change
   only in the stage that causes the distortion.
4. Compare candidates over the full touched neighbourhood. Require
   positive Jacobians and unchanged shared perimeter edges, and measure
   scaled Jacobian, aspect and angular skew for quads and closure
   triangles. Keep any genuinely new section owner tied to its own cut.
5. Verify repaired patches through the existing prescribed and automatic
   regressions. Rerun the gallery at 0.08 m and record limiting cases and
   quality trade-offs here.

### Execution record

Run Example 09's quality audit with `--trace-skin-outliers` to include the
event interval, section feature keys and held flags, ordered boundary
nodes, corner arc coordinates and fractions, and physical element edges.
The section fractions are measured along the meshed row between the
bounding feature nodes.

```text
python examples/blade/09_blade_concepts/qualify_shell_patches.py bg127-audit.json --keys 4D-F-PA-10R 5D-F-PA-10R --h 0.08 0.12 --trace-skin-outliers
```

**Prescribed pressure-side opening.** The event grid puts the
cap/closure separation at z = 1.197502 m. The failing quad is the first
cell outboard of the prescribed z = 1.200 m row. Its inboard edge is
0.254 mm wide after the perimeter is restored. The opposite edge on the
first added row is 9.664 mm wide, and one span edge has about 11.3 mm of
in-plane displacement over a 10.23 mm span step. The minimum corner was
42.142° at stitching and 42.141° after relaxation and perimeter matching.
The physical opening limits the chordwise size. The short span pitch
made the mapped transition excessively oblique.

The mesher now retries a rejected narrow-strip bay by lengthening the
first or last step at its fixed perimeter. It estimates the required
pitch from the measured shear and checks the rebuilt elements against the
angular envelope and aspect and Jacobian limits. In the 5D fixture the
first cut moves to z = 1.216160 m. Its minimum and maximum corners become
52.40° and 127.62°, and its minimum scaled Jacobian rises from 0.671 to
0.792. The prescribed rows and shared interfaces retain their geometry.

**Automatic inboard closure.** The event grid puts the suction-side
cap/closure separation at z = 0.744263 m. The acute triangles immediately
inboard share an apex on the suction cap/skin boundary. The limiting
triangle joins a short edge at the outboard row to a span edge of about
40 mm. A separate fixed-perimeter trial at z = 0.724305 m places the
change in column count in a shorter interval. The minimum triangle angle
rises from 4.32° to 7.81° and the minimum scaled Jacobian rises from
0.148 to 0.255. The adjacent outboard bay has a separate transition
around the pressure-side foot and can share the same event row.

Nearby bays can share a trial. Isolated closure intervals use their own
fixed-perimeter trial so an incompatible count on one interval leaves the
others eligible for repair. The 18 gallery meshes passed strict checks
at 0.08 m. The 5D mesh grew from 24,979 to 25,310 elements, and the 4D
mesh kept 21,696 elements. The 4D and 5D audit found every required
event row and an all-quad ordinary skin at 0.08 m and 0.12 m.

**Remaining root closure.** The worst 5D closure triangle in the view
is now 5.74° at z = 0.025766–0.065683 m, immediately outboard of the
fourth-web seed. Its 4.03 mm section edge joins the held fifth-web
pressure-side guide to the real pressure skin/cap boundary. Its other
edges are about 40 mm, and its apex lies on the same held guide on the
seed row. This is a constrained closure transition for the patch layout
work. Moving only free skin nodes leaves these three vertices fixed.

## Doubly curved patch placement experiment

The [Example 09 comparison](../../../examples/blade/09_blade_concepts/compare_patch_placement.py)
uses the existing curvature metric on a sampled partition surface. It compares
that metric with a physical-distance control using the same optimiser and
acceptance checks. Both trials keep the element connectivity, span rows and
perimeter fixed. Only interior nodes whose incident cells all belong to the
same tested patch can slide. They move along the exact section run between
their neighbours. Web feet, cap edges and held guides stay fixed.

```text
python examples/blade/09_blade_concepts/compare_patch_placement.py bg127-placement.json --workers 4
```

The comparison uses the current production meshes at 80 and 120 mm, with
automatic rows and with 41 prescribed rows. It samples both principal
curvatures on the patch and freezes the resulting metric for each comparison.
The curvature target uses the kernel's chordal-error allowance, the nominal
mesh spacing as its maximum edge length and a target anisotropy bound of 3.
The acceptance envelope covers worst and 95th-percentile skew, aspect ratio,
metric aspect ratio, diagonal-midpoint mismatch and the angle between the two
triangle normals. It also checks the minimum scaled Jacobian, orientation and
sampled surface deviation. A result must improve a skew or diagonal-mismatch
measure to qualify.

| Case | Curvature metric | Physical-distance control |
| --- | --- | --- |
| 4D, 80 mm automatic | Rejected by the shape checks | Rejected by the shape checks |
| 4D, 80 mm prescribed | Worst diagonal mismatch 0.01828 → 0.01715 | Same within rounding |
| 4D, 120 mm automatic | Worst diagonal mismatch 0.07953 → 0.07119 | 0.07953 → 0.07131 |
| 4D, 120 mm prescribed | Rejected by the surface-deviation check | Rejected by the surface-deviation check |
| 5D, 80 mm automatic | Rejected by the shape checks | Worst skew 0.10572 → 0.10228 and minimum scaled Jacobian 0.98579 → 0.98668 |
| 5D, 80 mm prescribed | No material gain | No material gain |
| 5D, 120 mm automatic | No material gain | No material gain |
| 5D, 120 mm prescribed | No material gain | No material gain |

The curvature metric requested different lengths along the two principal
directions on only 4 of the 72 quads in the 4D 120 mm automatic patch, and on
none of the 21 in the 4D 80 mm prescribed patch. The physical-distance
control recovered the same gains to engineering precision. The comparison
remains in the qualification tools. The production mesher continues to use
its existing placement.

The largest sampled span-edge deviation across these patches was 0.803 mm,
about 37% of the local chordal budget. The largest section-edge deviation
was 0.918 mm, about 47% of budget. The 5D prescribed patch reaches a 39:1
aspect ratio over a 0.185 mm span interval between the requested 2.100 m cut
and the closure-separation event. The narrow interval is a station-layout
constraint. Chordwise sliding recovered little regularity there.

For the remaining root closure, the isolated connected cavity contains one
triangle and has three perimeter edges. An all-quad fill with that perimeter
would require an even number of boundary edges. The connected cavity that
includes the next bay has 16 perimeter edges, eight quads and two triangles.
This larger perimeter clears the parity check. Fixed-perimeter trials with
an added section in the isolated interval all failed column allocation,
including trials permitting one column per nonzero interval at the new cut.
Wider trials spanning the root through z = 0.105599 m built conforming meshes
and retained the 5.74° triangle. A new layout needs to resolve the shared
counts at the internal station as well as the outer perimeter.

## Coupled root cavity and prescribed-row alignment

### 1. Two-bay root closure

The 5D 80 mm root trial held the sections at z = 0.025766 m and
0.105599 m and used one shared internal row. In the first bay the
pressure-side cap separates the closure wedge from the wider closure.
The wedge has no section edge at its inboard apex and one at its outboard
row. The adjacent cap fixes both span edges. The wedge therefore has an
odd perimeter even though the two-bay union has 16 exterior edges. In an
all-quad fill each interior edge counts twice and each perimeter edge
once among the quad edges, so the perimeter count must be even. The
wedge requires a change in the cap interface or the station constraint.
Enumerating two-row stitch paths gave one legal fill for the
wedge, the existing triangle. The wider second bay permits six
minimum-triangle placements before filtering for interior guides. The
best triangle angle there is 35.54°, up from 25.21°, with its neighbouring
quad angle falling from 68.70° to 35.65°. The first-bay triangle is
unaffected by those placements.

Adding cuts inside the wedge failed the column solve with either the
normal sizing demand or a one-edge lower bound per nonzero interval. Moving the
automatic shared row outboard with the normal sizing demand widened the
triangle's chord edge. A move from 0.065683 m to 0.066481 m preserved the
202 exterior row nodes and the existing owners, and raised the limiting
triangle angle from 5.74° to 6.09° and its scaled Jacobian from 0.197 to
0.209. Across both bays the quad aspect maximum rose from 20.58 to 21.00,
the minimum scaled Jacobian stayed at 0.928 to three decimals, and the
maximum skew fell from 0.243 to 0.242. Splicing that trial into the
gallery mesh passed the strict shell and junction checks and preserved
the coordinates, connectivity and properties of all 25,099 exterior
cells. The 0.069675 m trial reached 7.36°
with normal sizing but raised the worst quad aspect to 22.64. The
one-edge trial at 0.085641 m reached 11.38° and dropped the worst quad
scaled Jacobian to 0.271. The production mesher retains its existing
automatic root layout. BG-127 remains open for a root cavity that can
change the shared cap and closure edge layout while preserving the
physical lines and exterior interfaces.

### 2. Fixed prescribed sliver and alignment

The 5D pressure-side cap/closure separation lies at z = 2.100185333821 m,
0.185 mm from the requested z = 2.100000 m cut. Quad-only strips between
the fixed rows must pair their edges in order. A midpoint-cut trial
preserved the 233 perimeter nodes. Both the normal and reduced column
demands roughly doubled the worst 80 mm suction-side aspect ratio from
362:1 to 723:1 and the pressure-side ratio from 357:1 to 714:1.

`shell_mesh(..., station_align_tol=0.0005)` allows an interior requested
row to use the exact cut of a unique mandatory event within 0.5 mm.
Both requested endpoints stay fixed. The mesh provenance records the
original position, used position and tolerance for station alignment.
The option defaults to zero. With 41 rows, 4D has no requested
row eligible for movement at this tolerance. In 5D only the 2.100000 m
row moves. Both target spacings keep the separation and all other
requested rows. The audit window from 1.8 m to 2.4 m includes both skins,
the caps, closure and webs.

| 5D target | Worst SS aspect | Worst PS aspect | Worst closure quad aspect | Worst web aspect |
| --- | ---: | ---: | ---: | ---: |
| 80 mm, fixed → aligned | 361.67 → 32.70 | 356.83 → 36.88 | 239.50 → 18.05 | 396.33 → 7.81 |
| 120 mm, fixed → aligned | 404.36 → 32.70 | 401.71 → 36.89 | 239.50 → 18.05 | 452.67 → 7.81 |

The minimum closure quad scaled Jacobian rose from 0.270 to 0.960 at
both spacings, and maximum skew fell from 0.826 to 0.182. On the SS,
PS and webs, the scaled Jacobian and skew extrema changed by less than
0.00005. A separate closure sliver near the fifth-web seed remains in
the prescribed mesh, with the local minimum triangle angle at 2.98°
after alignment.

### 3. Physical-distance placement

On the viable 80 mm root trial, the only selected movable skin patch
was at the leading edge on the pressure side. Physical-distance
placement checked all 18 incident quads. Maximum skew fell from 0.06440
to 0.05816 and minimum scaled Jacobian rose from 0.99488 to 0.99583.
Maximum sampled surface deviation fell from 1.359 mm to 1.356 mm, within
the chordal budget. The aft closure and its fixed vertices were outside
that node-placement trial. On the aligned 5D aft skin, the wider
z = 1.8–2.7 m search found eight incident pressure-side quads at each
spacing. The physical-distance trial changed skew by less than
0.000001 and did not improve aspect. The coarse prescribed spans in
that pressure-side patch still produce about 5.62 mm of sampled surface
deviation, above the local chordal budget.

Use `--station-align-tol 0.0005 --window 1.8 2.7` with the placement
comparison to reproduce the aligned aft-skin trial.

### 4. Qualification

```text
python examples/blade/09_blade_concepts/qualify_shell_patches.py bg127-aligned.json --keys 4D-F-PA-10R 5D-F-PA-10R --h 0.08 0.12 --station-count 41 --station-align-tol 0.0005 --workers 2
```

Strict shell and junction checks passed for both concepts at 80 and
120 mm with automatic rows, with 41 fixed requested rows and with the
0.5 mm alignment option. Ordinary skin cells remained quadrilateral
and the alignment audit found every required event row. All 18 gallery
concepts passed strict checks at the default 80 mm automatic spacing.
Their station and element counts matched across both verification passes.

The separate 60° aft-skin angle regression still fails for 5D at 80 mm.
The limiting suction cap quad has a 58.44° corner in the
1.887148–1.924779 m bay, with all four nodes on the fifth-web foot and the
cap/skin boundary. Two quads sharing the pressure-side skin/closure
edge in the 1.829677–1.848834 m bay also miss the angle limit. The
pre-alignment gallery mesh has the same three cells and angles.
[Topology regression](../../../tests/test_shell_topology.py)

### Apparent overlaps in the 5D transition view

The 80 mm gallery view contains 6,304 elements from the root to the
transition crop at 2.10 m. The orange bands that appear to cross in the
perspective view follow closure columns through changes in column count.
The section-coordinate view traces the same connectivity and shows the
columns separating and joining at closure triangles.

An intersection audit checked all 54 span bays in the crop. A cut
through a quad or closure triangle is a line segment with endpoints
that vary linearly across the bay. For each bounding-box candidate pair
the audit solved the orientation polynomials and checked for crossings
at their roots and between them. It found zero unintended intersections
in 6,743 candidate pairs. The check also found zero unintended
intersections after splitting the quads along either diagonal. The 55
station rows had no unintended intersections along their skin and web
edges. An independent depth-buffered render showed the same visible
column layout.

The unwrapped aft-skin map accompanies the separate 3D view. The gallery
also writes a flat companion for each region view, using the leading
edge as the arc origin for the forward views and the trailing-edge seam
for the aft views.
The map outlines closure triangles with a corner below 10° and quads
with a corner outside 60–120°. The inboard triangle still reaches
5.74°, and the worst aft quad reaches 58.44°. These are the remaining
shape defects in this view.

```text
python examples/blade/09_blade_concepts/blade_concepts.py --keys 5D-F-PA-10R --transition-te-only
```

[5D transition trailing-edge figure](../../../examples/blade/09_blade_concepts/figures/5D-F-PA-10R/regions/transition_te.png)
[5D flat aft-skin mesh](../../../examples/blade/09_blade_concepts/figures/5D-F-PA-10R/regions/transition_te_flat.png)

### Span grading across the 5D root and transition

The root LE view has five 2:1 span-pitch changes at z = 0.704347,
0.813593, 1.144205, 1.810521 and 1.848834 m. At the first of these
the pitch drops from 39.92 to 19.96 mm. Before the fifth-web seed it
drops from 38.31 to 19.16 mm and then returns to 38.31 mm. All five
changes occur at automatically placed rows between required geometry events.
The aft closure grading carries each cut through the whole ring,
so the LE shows abrupt size changes despite a minimum quad corner
of 81.07° and a minimum scaled Jacobian of 0.988 in its flat view.

The aft view shows the same span rows and the chordwise changes in
closure column counts. It contains 12 closure triangles below 10°
and three quads outside 60–120°. The 5.74° root triangle is separate
from the 2:1 pitch jumps and has the three-edge perimeter identified
in the coupled root trial.

Redistributing six optional cuts preserved the three trial perimeters,
the geometry event rows and the material owners. The largest adjacent
pitch ratio in the crop fell from 2.00 to 1.55. Rebuilding the closure
stitch degraded the minimum quad corner in the 0.664430–0.882922 m
window from 66.37° to 48.43° even though the strict checks passed.
A second trial kept the connectivity and each interior skin node's
section-arc fraction between its bounding features. At a 1.60 pitch
ratio the worst touched quad angle dropped by 1.32° and the worst
touched triangle angle dropped by 1.16°. Increasing
the cost of changing closure column count reduced the triangle count
in the crop from 29 to 25, kept the same 12 acute triangles and
increased the maximum pitch ratio to 3.47. These candidates did not
qualify as mesh repairs.

The qualification report records minimum and maximum span pitches and
the largest adjacent pitch ratio. With `--trace-skin-outliers`, it
records the two pitches and topology-anchor status at each shared row.

[5D flat root leading-edge view](../../../examples/blade/09_blade_concepts/figures/5D-F-PA-10R/regions/root_le_flat.png)

## Systematic Topology Event Grid Fix (2026-12-21)

### Diagnosis from Flat Conformal Views

Analysis of `transition_te_flat.png` and the topology event audit (`bg127-detailed.json`) reveals seven critical topology events in the 5D-F-PA-10R transition TE region (z=0-2.1m):

| z (m) | Event | Type | Pitch Ratio | Topology Anchor |
|-------|-------|------|-------------|-----------------|
| 0.026 | web_3 seed | web_intersection | 1.55:1 | Yes |
| 0.744 | SS cap/closure separation | cap_closure_contact | 1.74:1 | Yes |
| 1.198 | PS cap/closure separation | cap_closure_contact | 1.44:1 | Yes |
| 1.849 | Internal span row | span grading | 2.00:1 | No |
| 1.887 | web_4 seed | web_intersection | - | Yes |
| 2.038 | SS cap/closure separation | cap_closure_contact | 1.20:1 | Yes |
| 2.100 | PS cap/closure separation | cap_closure_contact | 1.31:1 | Yes |

### Root Cause: Three Coupled Mechanisms

1. **Column count transitions at web seeds**: When web_3 seeds at z=0.026m and web_4 at z=1.887m, the number of columns in adjacent skin patches changes abruptly. The current LP-based column allocation creates sharp transitions that distort nearby quads.

2. **Cap/closure separation events**: At z=0.744, 1.198, 2.038, and 2.100m, the closure patch separates from cap patches. This changes the patch topology and forces column reallocation, creating skew in the transition rows.

3. **Span pitch grading**: The 2:1 pitch ratio at z=1.849m (between web_4 seed and cap/closure events) amplifies chordwise distortions through the mapping from topology grid to physical coordinates. This is an automatic row, not a topology anchor.

### Systematic Fix Plan

#### Phase 1: Event-Aware Column Allocation

Modify `aft_patch.py::_mesh_clipped_aft_bays` to:
- Add cost penalty for column count changes within 0.1m of cap/closure separation events
- Spread count transitions over multiple bays when the event interval exceeds 0.3m
- Preserve exact counts at web seed/termination anchors

#### Phase 2: Graded Span Pitch Near Events

Modify `partition_mesh.py::_narrow_strip_rows` and automatic station placement to:
- Limit pitch ratios to 1.5:1 within 0.1m of topology anchors
- Insert additional automatic rows where needed to smooth transitions
- Preserve exact event locations while smoothing intermediate pitches

#### Phase 3: Patch-Local Node Relaxation with Triangle Support

Extend `aft_patch.py::_relax_aft_quads` to:
- Include closure triangles in the relaxation objective
- Weight node movement by distance from fixed boundaries (web feet, cap edges, closure endpoints)
- Check Jacobian and aspect for both quads and triangles
- Allow larger movement near closure apex where triangles dominate

#### Phase 4: Qualification and Gallery Verification

- Regenerate 5D-F-PA-10R at h=0.08m with automatic rows
- Verify all seven topology events are preserved at exact locations
- Measure improvement in:
  - Minimum closure triangle angle (target: greater than 8 degrees)
  - Minimum skin quad angle (target: greater than 58 degrees)
  - Maximum adjacent pitch ratio near events (target: less than 1.6:1)
- Run full 18-concept gallery at h=0.08m
- Verify no regression in other blade concepts

### Expected Outcomes

After the systematic fix:
- Root closure triangle at z=0.026-0.066m: 5.74 degrees to greater than 8 degrees
- SS cap/closure at z=0.744m: acute triangles eliminated
- Web_4 seed region at z=1.85-2.00m: distorted quads regularized
- Maximum adjacent pitch ratio in transition region: 2.0 to less than 1.6
- All 18 gallery concepts pass strict checks with improved quality metrics

### Implementation Status

- Phase 1: Event-aware column allocation - **COMPLETED** (2026-12-21): Modified `_mesh_clipped_aft_bays` in `aft_patch.py` to accept `topology_events` parameter and apply 3.0x cost multiplier within 0.1m of cap/closure separations, decaying to 1.0x at 0.3m. Updated `partition_mesh.py` to pass topology events. Tested on 5D-F-PA-10R at h=0.08m, mesh generates with 25,310 elements. **Finding**: Phase 1 alone increases outlined cells in flat view - column allocation changes are necessary but not sufficient.
- Phase 2: Graded span pitch - NOT STARTED
- Phase 3: Triangle-aware relaxation - NOT STARTED
- Phase 4: Qualification and gallery verification - NOT STARTED

### Local grading regression

In the working-copy event-grading experiment, reading an event bracket into
`lo, hi` overwrote the two arrays of strip widths. An 80 mm bay with a
0.1 mm strip then lost all 19 interior rows when a cap/closure event was
present. Giving the bracket endpoints separate names restored the 4 mm
pitch. The regression is exercised by
`test_event_bracket_preserves_narrow_strip_widths`. The measured PR baseline
predates this experimental bracket loop. Comparing both calculations on the
actual 80 mm automatic inputs gave identical proposals on 4D (zero extra
rows) and 5D (18). The 3D control did not enter the narrow-strip helper.

