# D9 · Feature development log

One entry per feature: why it was built, the decision that shaped it, the R document
that derives it, the pull requests, the release, and the V check that shows it
works. The changelog says what changed for a caller; this log says how the feature
came about. GitHub Issues holds the discussion ([D10](D10_tracker.md)).

New features get the next FD id in the pull request that completes them. Entries
start at the 0.9.6 cycle; earlier work is in the
[refactor plan](../internal/REFACTOR_PLAN.md) and the changelog.

## Index

| Id | Feature | Decision | Issue | Release | State |
|---|---|---|---|---|---|
| [FD-001](#fd-001) | PCHIP span laws with a station-density check | 0014 | #95 | 0.9.6 | Done |
| [FD-002](#fd-002) | Shell skeleton, partition $t$ and thickness fields | 0014, 0015 | #96 | 0.9.6 | Done |
| [FD-003](#fd-003) | Smooth partition patches with analytic curvature | 0017 | #98 | 0.9.6 | Done |
| [FD-004](#fd-004) | Property-only sub-partitions | 0016 | #97 | 0.9.6 | Done |
| [FD-005](#fd-005) | The (t, z) partition mesher | 0015, 0018 | #96 | 0.9.6 | In progress |
| [FD-006](#fd-006) | Strict invariant gate, fuzzer and provenance | 0015 | — | 0.9.6 | Done |
| [FD-007](#fd-007) | Junction mode B: a web given by one foot and a tilt | — | — | 0.9.6 | Done |
| [FD-008](#fd-008) | The U, R, V, D manual | — | #90 | 0.9.6 | Done |
| [FD-009](#fd-009) | Partition-conformal solid mesh of a section | 0049 | #357 | — | In progress |
| [FD-010](#fd-010) | Layered solid of a blade on its shell mesh | 0049, 0050 | #357 | — | In progress |

## FD-001

**PCHIP span laws.** *Motivation.* Linear span tables put a slope discontinuity at
every station, which shows as creases in the loft and in the mesh; a consumer
wanted smooth planforms without the kernel inventing geometry between sparse
stations. *Design.* [Decision 0014](../decisions/0014-smooth-authored-span-laws.md):
shape-preserving PCHIP for authored laws, linear for tabulated inputs, and a
leave-one-out check that refuses or falls back when stations are too sparse.
*Theory.* [R3](../r/R3_span_laws.md), (R3.4)–(R3.13). *Pull requests.* #100 (opt-in),
#113 (the `auto` default). *Validation.* [V1, Section 3.3](../v/V1_analytic_checks.md);
on real blades, no overshoot ([V5](../v/V5_published_blades.md)).

## FD-002

**Shell skeleton and thickness fields.** *Motivation.* A mesher and a consumer need
to know where runs meet, at what angle, and how thickness varies across a
partition. *Design.* Decisions 0014 and 0015: tagged junctions, partition
boundaries and free edges with each run's normalised arc length $t$; thickness as
$t = f(s, z)$. *Theory.* [R8](../r/R8_loft_members.md), [R9](../r/R9_shell_mesh.md).
*Pull requests.* #101; #132 (in-plane, dihedral and roll angles along each web
junction). *Validation.* `tests/test_skeleton.py`,
`tests/test_thickness_fields.py`.

## FD-003

**Partition patches.** *Motivation.* Curvature, frames and normals at element
centroids, without finite differences. *Design.*
[Decision 0017](../decisions/0017-analytic-surface-derivatives.md): a not-a-knot
spline in $t$, PCHIP or linear in $z$, with analytic derivatives and Newton
projection. *Theory.* (R8.12)–(R8.16). *Pull requests.* #102; #133 (an orthonormal
surface frame at each mesh node from its partition patch). *Validation.*
[V1, Section 3.8](../v/V1_analytic_checks.md).

## FD-004

**Sub-partitions.** *Motivation.* Ply drops and cap steps change thickness inside a
partition; moving nodes for them would break the shared mid-surface. *Design.*
[Decision 0016](../decisions/0016-property-only-sub-partitions.md): bands that step
thickness and eccentricity only. Band span windows are mesh stations and band
edges may move along the span, so no element straddles a band (R9.17); bond
flanges, web feet and wedges are built at every web foot in metres. *Pull
requests.* #103, then the foot builders. *Validation.*
`tests/test_sub_partitions.py`, `tests/test_foot_sub_partitions.py`.

## FD-005

**Partition mesher.** *Motivation.* The ruled-strip mesher meshes strip by strip,
so webs and partitions that start or stop mid-span, and quad quality across them,
were hard to control. *Design.* [Decision 0015](../decisions/0015-partition-mesher.md),
then [decision 0018](../decisions/0018-terminations-on-persistent-mesh-lines.md):
one structured (t, z) patch per partition from the shared skeleton, terminations on
persistent mesh lines. *Theory.* [R9](../r/R9_shell_mesh.md). *Pull requests.* #104
(mesher), #105 (ribs and tip), #106 (`method="auto"`), #113 (default for `h`), #114
(curvature grading), #120 (webs that end mid-span), #125 (partitions that come and
go), #126 (stringers, last fallback layouts), #127 (junction invariant), #130
(tagged skeleton lines with shared node ids), junction refinement sized by the
joint angle (R9.16).
*Validation.* [V3](../v/V3_mesh_convergence.md): nodes on the mid-surface,
chord height within $\varepsilon$. *Next.* Count-changing bands.

## FD-006

**Invariant gate and fuzzer.** *Motivation.* A consumer must be able to trust any
mesh the kernel returns. *Design.* `check_shell_mesh` lists every broken hard
invariant; a Hypothesis fuzzer runs both meshers on random generic blades; each
mesh carries a content digest and provenance. *Theory.* (R9.14). *Pull requests.*
#107, #111. *Validation.* `tests/test_mesh_invariants.py`; the fuzzer found two
defects, fixed in #111.

## FD-007

**Junction mode B.** *Motivation.* windIO and some designs give a web by one foot
and an angle rather than two feet. *Theory.* (R8.4), (R8.5). *Pull request.* #110.
*Validation.* [V1, Section 3.8](../v/V1_analytic_checks.md).

## FD-008

**The manual.** *Motivation.* The docs site was a package map; users need a
manual that says how to use the kernel, what it computes and why to trust it.
*Design.* Four manuals after Code_Aster: U use, R reference theory, V validation,
D development (issue #90). *Pull requests.* #91, #115, #121, #123 (R), #131 (V), #134 (U) and
#136 (D). Writing R and V found and fixed 17 defects (CF-004, BG-055 to
BG-061, SD-001 to SD-004, IN-001, SG-038 to SG-041) and logged three more (BG-063 to
BG-065).

## FD-009

**Partition-conformal solid mesh of a section.** *Motivation.* A section model solves
on a 2D mesh of the section's material. Each consumer built that mesh itself on the
kernel's cut, with ties where its walls met (BG-106). The kernel already meshes the
mid-surfaces for the shell model, so it should mesh the solid too (decision
[0049](../decisions/0049-kernel-ships-the-solid-mesh.md)). *Design.*
`mesh.section_solid_mesh(cut_or_jet)` meshes the shell graph's loop as columns through
each layer stack, along the normal at each station (mitred at run ends). A cap is
present between its polygon's end faces, and a slanted face is a column of its own.
A web is a straight band whose row lines end on loop stations, so it conforms without
ties. The trailing-edge wedge pairs its two skins on the medial axis, and at a medial
trailing edge its corner splits into the bond. Cores are filled with triangles. The
elements are `Q8` with `T6` where an element degenerates, or `Q4`/`T3`. Each carries
its region, layer key, stack position and sub-layer, and each node its host run, `a`
and `n` (decision 0038). *Validation.* `tests/mesh/test_section_solid_mesh.py`: positive
Jacobians, total area within 2e-4 of the regions' (the regions are chord polylines,
the mesh follows the curves), web and core areas within 0.5 %, conformity with no
hanging nodes, and convergence. A sweep of every catalogue layout that builds, in both
trailing-edge modes, gives the same. Skin and cap regions split their shared corners
and the trailing-edge wedge differently from the region bands, so their areas match
only in total. *Still to do.* The fibre frame with tilt (0046), layer-thickness
velocities and span rates (0045, BG-105), the layered 3D solid, and the consumers'
move to it.

## FD-010

**Layered solid of a blade on its shell mesh.** *Motivation.* A 3D check of a span
chunk needs the wall's layers as solid elements that line up with the shell mesh of
the same blade (decision [0049](../decisions/0049-kernel-ships-the-solid-mesh.md),
form 2; decision [0050](../decisions/0050-solids-follow-the-generalisation-rules.md)
rule 7). *Design.* `mesh.layered_solid_mesh(geo, shell)` meshes the section at every
station of the shell mesh with the section solid mesher (FD-009), its loop columns
put on the shell's ring nodes (the same arc coordinate `a`) and its web columns on
the shell's web nodes. Every node is named by its place in the section's topology
(column and depth index, web line and column), and neighbouring stations are joined
name for name: a `Q4`/`Q8` sweeps into a `Hex8`/`Hex20`, a `T3`/`T6` into a
`Wedge6`/`Wedge15`. A core keeps one triangulation along the span, its interior nodes
placed at each station by the harmonic extension of the wall. A web that starts or
ends keeps its foot columns where it is absent, moved with the shell's held foot
line (decision 0018), and in a bay without it its elements are the core's. Each
element carries its bay, its section element (so its layer, stack position and row),
region and the frame E at the bay's middle; each node its station, and the shell node
whose column it lies on. *Validation.* `tests/mesh/test_layered_solid_mesh.py`:
positive Jacobians and volumes, each bay's volume within 2e-4 of Simpson's rule on the
region areas, every face shared by at most two elements, one topology per station,
and each shell node on its solid column (under 1e-6 m on plain columns). *Still to
do.* Joining the other topology events (a cap or layer that starts or ends is refused
with `TopologyChangeError`), drop stations and sub-partition windows, node positions
and rates from the field at `(s, a, n)`, exports, the R section and the Gmsh and
OpenCascade volume references.
