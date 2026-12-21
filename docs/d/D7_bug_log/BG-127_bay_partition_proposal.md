# BG-127. Partition the suction and pressure skins between webs

**Status.** Open for qualification, reviewed 2026-12-20. The public web-bay
mesher now uses the actual closure footprint on each cut. The original
measurements below are retained for comparison.

## Root cause review, 2026-12-20

On both example 09 PA geometries, the fourth web (`shear_web_3`) is already
live when its pressure foot and the end of the closure separate. The physical
closure is present on both sides of that event. These section-graph measurements
are independent of mesh spacing.

| z (m) | Live webs | Exposed PS skin arc between cap/foot and closure (mm) | Closure arc (mm) |
| ---: | ---: | ---: | ---: |
| 1.19750 | 4 | absent | 505.166 |
| 1.19751 | 4 | 0.00171 | 505.165 |
| 1.20000 | 4 | 0.51167 | 504.741 |
| 1.30900 | 4 | 40.7628 | 449.441 |

The PS strip opens at a **cap/closure contact**, between 1.19750 and 1.19751 m.
The four-web seed is at 0.025766 m. The fifth web on the five-web geometry
enters later, at 1.887148 m. Rootward guides from those seed feet can improve
the inboard patch layout. They do not identify this intermediate change in
adjacency. The section regression checks the live web set, closure, exposed
arc and endpoints on both concepts.
[Section regression](../../../tests/test_bg127_sliver.py)

At h = 0.12 m the station loop gives the 0.51167 mm PS run a graded
edge measure of 0.00426, rounding up to **one** edge locally. The previous
mesh carried eight columns through this row. Before the local integration
the public path rejected the changed closure membership at z = 0.0257664 m with automatic
rows, or 0.078 m with the explicit regression rows. That revision stopped
before column allocation. An intermediate web-bay build reproduced
the sliver at 1,815:1 with the same geometry and spacing.

The initial strip allocator takes the maximum request over its span.
The aft-patch flow solver reconciles graded widths and shared constraints,
then overwrites the affected counts. Count bounds must enter that solve
to affect the final connectivity.
With one column, any quad spanning the reported 109 mm row interval from the
0.51167 mm edge still has aspect at least 213:1. For a 100:1 limit the axial
step there would have to be at most 51.2 mm, and shorter if the span edge
slants. The two bounding curves have a 3D opening angle of about 11.6 degrees,
estimated from their endpoints at 1.19751 and 1.19752 m. An exact conforming
patch following those tangents cannot guarantee a 30-degree minimum corner at
the apex. Report the limiting geometry separately from excess distortion in
the surrounding quads.
[Active strip allocator](../../../src/implicit_geometry_kernel/mesh/shell/partition_mesh.py)
· [Aft patch allocator](../../../src/implicit_geometry_kernel/mesh/shell/aft_patch.py)

For qualification, the earlier h = 0.12 m stress run also reported aft-quarter
quad maxima of 154:1 on 4D-F-LE-0R and 409:1 on 4D-F-LC-0R. Those maxima
need their own feature attribution. The earlier 18-concept gallery pass
established conformity at h = 0.08 m. It did not test a worst-aspect limit
on every root/transition patch.

As a current control, `shell_mesh` with `strict=True` passed on 3D-F-PA-10R
at h = 0.12 m. Its 567 root-to-maximum-chord skin quads with centre x/c
above 0.75 had a maximum aspect of 33.37, a 95th percentile of 15.84 and a
worst corner of 35.41 degrees.

## Event-based mesh changes

The public mesher places the 3D SS and PS web-bay boundaries on the actual
feet. Section-local seed x/c continues each entering aft foot inboard.
A cap end retains its mesh-line identity when the adjoining run changes
between skin and closure. The remaining closure footprint comes from each
section's shell graph. Its count changes can use the closure triangles
allowed by decision 0030. Ordinary skin continues as quads.

The mesher inserts bracketed cap/closure contacts before filling regular
rows. It keeps geometrically distinct web events, including events less than
1 mm apart, and uses the verified live cut on each web interval. The
detector samples four subintervals per defining interval for web entries
and exits. A complete live window between probes can still be missed.

Where a regular aft strip has a narrow row, the column allocator tests a
shared upper count based on its physical width along the strip. A conflict
with a neighbouring patch leaves the conforming count in place and records
the fallback. Narrow chord edges influence automatic span spacing.
Explicit station lists retain their spacing and include the missing geometry
events. Their aspect ratio remains sensitive to the prescribed step near a
contact.
Additional skin smoothing keeps real boundaries and seed guides fixed.
It preserves a positive scaled Jacobian for each initially valid element
and protects the minimum over the elements it moves.

On the family C stress geometry, the shell pipeline was spending time
repairing solid-region polygons that it does not mesh. Station prefetch
and serial shell cuts now request the wall graph alone. Strict validation
also checks for coincident nodes in three dimensions with a spatial index.
The former one-axis sweep compared large groups of nodes on fine blade
meshes that had similar x coordinates and lay far apart in span.
The family C retry also exposed a rounding stall during symmetric cap
trimming. Its separate fix bounds the width search by the rounded
section coordinates. [SG-047](section.md#sg-047)

## Qualification scope

All 18 tapered example 09 configurations completed the strict shell and
junction checks at the 0.08 m gallery spacing. The catalogue sweep covered
120 layout and anchor combinations with zero ribs on a constant NACA 0024
section with a 1.4 m chord and 3 m span at h = 0.12 m. All 120 completed the
strict checks. The constant-section sweep includes all registered structural
families, web counts, and orientations, with LC, LE, and PA anchoring.

Both tapered chord-normal PA cases encountered section construction failures
in the stress rerun where a web foot could not reach the skin midsurface.
Both keys built on the constant-section fixture.

The tapered 5C-F-PA-0R case passed the strict checks with 121 stations at
h = 0.12 m after the cap-trim fix and the continuation of absent boundary
lines at the fifth-web end. Its worst aft root/transition quad is 253:1
on the physical closure at z = 0.530–0.585 m. Its 95th-percentile aspect
ratio is 9.21 and its minimum scaled Jacobian is 0.842. The two
chord-normal geometry failures and this quality outlier remain in the
tapered qualification record.

The band and explicit spline probes passed strict checks. With an explicit
1.2–1.5 m bay, the spline probe still had a roughly 1,860:1 pressure-side
element. Both half-scale and double-scale four-web blades preserved the
normalized cap/closure contact and gave 29.60:1 in the automatic
pressure-side patch. Those runs scaled the chord, span, wall thicknesses,
trailing-edge ply thickness and h together.

### Aft root and transition quality

The table covers skin quads in the aft quarter chord, from the root to
maximum chord. The corner metric is the smaller of the minimum angle and
the supplement of the maximum angle. Physical closure triangles are
excluded from the table.

| Concept | h (m) | Maximum aspect | 95th-percentile aspect | Worst corner | Minimum scaled Jacobian |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4D-F-PA-10R | 0.04 | 31.92 | 9.53 | 61.69° | 0.879 |
| 4D-F-PA-10R | 0.08 | 59.98 | 12.94 | 63.88° | 0.897 |
| 4D-F-PA-10R | 0.12 | 48.79 | 20.09 | 61.41° | 0.878 |
| 4D-F-PA-10R | 0.20 | 47.62 | 22.82 | 68.59° | 0.931 |
| 5D-F-PA-10R | 0.04 | 30.06 | 3.58 | 44.63° | 0.697 |
| 5D-F-PA-10R | 0.08 | 59.98 | 8.17 | 63.59° | 0.889 |
| 5D-F-PA-10R | 0.12 | 145.17 | 11.84 | 52.25° | 0.791 |
| 5D-F-PA-10R | 0.20 | 52.77 | 23.77 | 68.34° | 0.897 |

At h = 0.12 m, the ordinary pressure-side patch immediately after contact
has a worst aspect of 29.60:1 on 4D and 8.57:1 on 5D. The 145.17:1 outlier
in the table belongs to the physical closure in the bay immediately before
the fifth-web seed. Other stress cases also retain closure or cap outliers
above 100:1. The full tapered matrix therefore remains open for shape
qualification.

## Reproduction

### Fifth-web seed and nearby constrained strips

The fifth-web pressure foot enters at z = 1.887148 m. At h = 0.12 m,
the former layout projected an absent cap boundary onto this row. The
projection was 0.807 mm from the actual foot. The two bays sharing that edge
contained a 145.17:1 closure quad immediately inboard and a 100.83:1 cap
quad immediately outboard. The cap boundary is real on the next row.

This is a separate mechanism from the 0.512 mm physical strip near z =
1.2 m. Retiring an unnecessary projected line lets the column allocator
redistribute edges around the foot. The mesher tests the arc left on
each side of the projection against 1/100 of the larger of h and the
adjacent span pitches. It can release the projection when either side
is below that clearance and the joined gap can fit two such edges.
Across a real contact, the closure boundary still needs its
correspondence on adjoining rows. Web feet and the inboard seed guides
continue to constrain the relevant skin patches.

The strict 5D mesh at h = 0.12 m uses 130 stations, one more than the
baseline. Both patches adjoining the fifth-web pressure foot pass the
local regression at the seed, with aspect ratios below 50.

| 5D root-to-maximum-chord skin quads, x/c > 0.75 | Previous layout | Current layout |
| --- | ---: | ---: |
| Maximum aspect ratio | 145.17 | 37.10 |
| 95th-percentile aspect ratio | 11.84 | 11.18 |
| Worst corner | 52.25° | 63.59° |
| Minimum scaled Jacobian | 0.791 | 0.889 |

The worst aspect outside that measured region remains 264.91 in the
pressure-side trailing-edge skin at z = 7.526–7.636 m, just outboard of
the fourth-web termination. This is a separate quality limit from the
seed. At gallery spacing, the 5D aft maximum remains 59.98 and the
95th-percentile aspect ratio changes from 8.17 to 7.83.

At h = 0.20 m, a trial that released the projection regardless of the
joined gap raised the 5D aft maximum from 52.77 to 92.63. Requiring the
joined gap to fit both edges restores 52.77 at that spacing. The
prescribed-row spline case also retains its previous 1,860:1 pressure-side
outlier after the closure-contact correspondence is kept.

On tapered 5C-F-PA-0R, the 253.13:1 closure quad at z =
0.530253–0.584963 m has a 0.232 mm chord edge between a held fifth-web
seed guide and a real pressure-side cap boundary. The initial span-grading
pass inserts the cut that reveals this near-contact. Evaluating the width
across groups of retired lines during that same pass did not change the
mesh. A prescribed trial divided that bay into five, keeping the original
rows and adding four shared rows. The closure maximum in that interval
fell to 51.42:1 with a worst corner of 66.95°. The strict trial added
535 elements across the blade. The automatic layout still needs an
additional quality check on inserted rows to recover this improvement.

The authored-law search now includes available table knots and four
intervals between successive knots. It uses exact section cuts for web
state and cap/closure contact and keeps infeasible cuts unresolved.
Band window ends are still prescribed station rows. A contact or a
short-lived feature entirely between probes can still be missed. The
physical closure-to-bond change was trialled as an additional anchor,
increasing the worst 5D aspect ratio outside the aft root/transition.
The closure-to-bond transition remains a separate layout case.

The follow-up passed all 18 gallery meshes at h = 0.08 m and all
120 constant-section catalogue combinations at h = 0.12 m with strict
checks. The gallery's other 16 concepts reproduce the previous skin
quality measurements. The three-web PA control has two more nodes and
the same measured skin quad and triangle counts. The regenerated 4D
figures match the existing images, and the five-web figures and projections
include the updated mesh. The scale, band and prescribed spline probes
also passed the strict checks.

Sixteen of the 18 tapered stress runs passed strict checks. The two
chord-normal PA geometries failed to construct a web-foot intersection.
Their constant-section counterparts passed. Every completed mesh used
quads on the ordinary skin. The tapered sweep still exceeds 100:1 in
the 4D-F-LE-0R PS trailing-edge strip (105.85), the 4D-F-LC-0R closure
(154.68), and the 5C-F-PA-0R closure (253.13). The 4C-F-PA-0R closure has
a worst aft root/transition corner of 21.65°.

The shell, topology, quality and export regression run recorded 119
passes and four skips. The section, blade and API snapshots were unchanged.

### Original reproduction

In example 09 the maximum chord is at 3 m. Between the cylindrical root and
that section, extra pitch-axis webs enter the four- and five-web blades. A cap
can occupy one end of the rounded aft face. At these cuts the section graph
keeps the skin and cap runs on that face. The named closure can disappear and
then return while the physical aft arc is still wide. On the five-web root
cut the closure covers a quarter of the circumference.

The original mesher expected the same strip indices to delimit the closure at
every station. On the regression stations it refused both examples at 1.2 m.
The subsequent tolerance workaround accepted the root indices throughout the
blade, pulling other strips and actual web feet into the closing face.

## Skin mesh

The actual web feet split each side into patches. Each patch tracks its
partition and band edges in its own normalised arc coordinate and sizes its
strips independently. Adjacent skin patches and the web use identical node
IDs along their common edge. The rib and tip fills consume these same
station rows. With no webs the skin uses a single closed row.

A patch between two live webs has a mesh region such as
`spar_cap_pressure_surface:between:shear_web_1:shear_web_2`. The
suction-side patch has its own region. In the Python mesh these region names
are in `mesh.name`. The section host in `mesh.partition` supplies the
thickness, eccentricity and layers. At a web termination the adjacent physical
bays join. Free columns can spread inside the surviving bay, with a limit on
tangential movement at the ends of the free span interval.

For an interrupted face, the section graph supplies the actual trailing-edge
vertex before the face is split. Each station determines which strips belong
to its closure. At a physical pinch, terminal closure strips may zip to the
seam. At a round station where a cap interrupts the face, the skin continues
through the patch.

## First web-bay split

The gallery uses `shell_mesh(geo, h=0.08)`. The table covers skin quads whose
inboard station is below the maximum chord. For each corner angle A, the
reported angle is the smaller of A and 180 degrees minus A. The baseline is
the working-tree tolerance workaround that produced the distorted figures.

| Concept | Worst corner before | Worst corner after | Quads below 30 degrees, before → after | Minimum scaled Jacobian after |
| --- | ---: | ---: | ---: | ---: |
| 4D-F-PA-10R | 7.58° | 61.98° | 41 → 0 | 0.874 |
| 5D-F-PA-10R | 7.58° | 65.13° | 64 → 0 | 0.907 |

The workaround also produced 13 inverted four-web skin quads and 24 inverted
five-web skin quads. Both corrected meshes have zero. Over the first 3 m,
the worst aspect ratio fell from 641 to 65 and 120 respectively. Slender
elements remain where a material strip or a newly entering web makes a
physically narrow bay.

The regression `test_interrupted_aft_face_keeps_web_bays_conforming_through_max_chord`
exercises the public entry point, angular bounds, outboard column spacing,
and both bounding web edges on each side. Both layouts fail on the original
mesher. All 18 gallery meshes passed the shell and junction checks at gallery
spacing. In every span interval, both sides exposed exactly the adjacent
pairs of webs that had elements there. The worst root-to-maximum-chord angle
on each of the other 16 examples matched its original value to 0.01 degree.

[Four-web transition](../../../examples/blade/09_blade_concepts/figures/4D-F-PA-10R/regions/transition_te.png)
· [Five-web transition](../../../examples/blade/09_blade_concepts/figures/5D-F-PA-10R/regions/transition_te.png)
· [Decision 0018](../../decisions/0018-terminations-on-persistent-mesh-lines.md)

## Rootward continuation at the aft web seed

The fourth web first touches these blades at 0.025766 m. Its suction and
pressure feet lie at local x/c of 0.954289 and 0.998841. On the five-web
blade the fifth web enters at 1.887148 m, at 0.993718 and 0.998873. The
intermediate mesher carried each foot one row beyond the seed. Both fifth-web
lines disappeared on 24 of the 25 inboard rows.

The mesher finds an entering aft web from the cyclic order of its feet
relative to the surviving webs. Each seed foot supplies its own chord fraction.
At every inboard station the mesher intersects that chord fraction with the
same side of the midsurface, in local section coordinates. The seam,
surviving feet and earlier guides delimit the available arc. If the section
cannot reach the specified x/c inside that arc, the guide uses the seed's
relative position between those bounds. In both gallery examples every
inboard row reaches the seed x/c on both sides.

![Unfolded aft skin mesh from the third web on the pressure side to the third web on the suction side](BG-127_aft_skin_guides.png)

The vertical coordinate is the signed distance along each meshed station
ring from the TE seam. Grey lines are element edges, coloured solid lines
follow physical web feet, and dashed lines trace their inboard skin guides.
The convergence near the centre shows where the physical closure narrows.

The held edge meets the actual web at the seed with a shared node. Only the
skin has elements along the inboard continuation. Where two constraints
leave a narrow strip, automatic span spacing uses the geometric mean of its
width and the nominal element size, with a target pitch floor of half the
nominal size. Explicit station lists retain their requested spacing and
receive missing web events. The physical aft closure can still use triangles
where its column count changes.

### Skin partitions between topology events

The root and the aft-web seed and termination events define spanwise bounds
for the affected skin patches. The event stations are shared rows of mesh
edges. Within each interval, the webs present there determine the SS and
PS bays. The web feet, the TE seam and the applicable cap or band edges
provide chordwise bounds for their mesh strips.

- Inboard of a seed, each continued foot line subdivides the surviving
  aft bay on its own skin.
- Between the seed and termination, the actual feet bound the adjacent
  SS and PS web bays. The web and both skin patches at each foot share nodes.
- Beyond the termination, the neighbouring bays join. Columns can
  redistribute inside the surviving bay.

The mesher adds intermediate station rows to fill these patches at the
requested spacing. Where a material band starts or ends, its span limit
also forms a row of mesh edges.

### Blade-frame views of the 3D skin partitions

The mesher places each guide point on the curved shell midsurface by
intersecting the station ring with the seed foot's section-local x/c. It
joins those points along the span to form an edge of the 3D skin mesh.
The figures show orthographic projections of the existing mesh. XZ shows
the chordwise position of each guide, and YZ shows the flapwise separation
of the suction- and pressure-side guides. Chord and twist can change a
guide's projected X position even though its section-local x/c is constant.
Element quality is measured on the three-dimensional mesh.
[Kernel coordinate convention](../../u/U8_data_contract.md)

![XZ and YZ projections of the aft skin from the root to maximum chord](BG-127_aft_skin_root_projections.png)

The longer view marks the first and last rows that bound the physical web
elements. The fourth web spans 0.025766–7.416476 m in both concepts. The fifth
web spans 1.887148–4.730913 m in the five-web concept.

![XZ and YZ projections showing both ends of each secondary aft web](BG-127_aft_skin_web_extent_projections.png)

### Verification at gallery spacing

These measurements cover skin quads in the aft quarter chord between the
root and 3 m, at h = 0.08 m. The previous column is the local event-based
mesher immediately before seed guides were extended to the root. The worst
corner is the smaller of the minimum angle and the supplement of the maximum.

| Concept | Worst corner, previous → current | 95th-percentile aspect ratio, previous → current | Maximum aspect ratio, current |
| --- | ---: | ---: | ---: |
| 4D-F-PA-10R | 67.74° → 67.74° | 14.03 → 14.03 | 59.98 |
| 5D-F-PA-10R | 63.39° → 63.39° | 11.66 → 7.53 | 74.63 |

The fourth web's inboard continuation occupies just the first 26 mm. The
largest aspect ratios occur beyond the seeds, where a physical cap or closure
bounds a narrow strip. Both examples have zero inverted quads in the measured
region. The regression `test_secondary_web_ends_bound_the_actual_aft_skin_patches`
checks guide continuity, seed x/c on every inboard row, the physical extent
of each web, corner angles and the aspect-ratio tail.

All 18 example 09 meshes passed the strict shell and junction checks. For
each span interval, the selectable SS and PS bay pairs matched the adjacent
physical webs present in that interval. On the five-web mesh both guides
from the fifth web reach all 49 inboard rows.

The follow-up review found a 1,827:1 pressure-side quad at h = 0.12 m on the
four-web example and demonstrated missed or merged events in controlled probes.
The [BG-127 follow-up plan](../../internal/blade/BG-127_quad_patch_plan.md)
covers the investigation, the conforming patch changes and the qualification
matrix.

The [local conforming transition plan](BG-127_local_transition_plan.md)
follows that work. It starts with the measured pressure-side openings on
4D and 5D and defines the boundary, ownership and shape checks for a repair.
