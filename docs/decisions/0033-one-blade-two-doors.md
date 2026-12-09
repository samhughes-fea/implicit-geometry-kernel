# 0033. One blade, two doors: reference blades and new designs share every step after input

*Accepted by the maintainer on 2026-12-09 (issue #233).*

**Decision.** The kernel serves two uses with one pipeline: analysing published
reference blades read from files, and authoring new blades for design and
optimisation. Eight rules hold for every feature:

1. **One canonical blade, two doors.** Readers (windIO, Selig, CSV) and authored
   inputs (CST and NACA aerofoils, span laws, layout codes) both build a plain
   `BladeGeometry`. No code past the door knows which door was used.
2. **Readers convert conventions once, on the record.** Point order, arc
   convention, chord normalisation and a base listed as points are detected,
   converted at the door and written to an import report. A reader has three
   outcomes: taken as given, converted and reported, or refused.
3. **The outer shape is kept as given; the structure is resolved on it.** The
   aerodynamic surface is never altered. The bond, the closure and the two-ply
   truncation are derived from it ([0030](0030-trailing-edge-treatment.md)).
4. **Canonical positions are metres on the surface.** Arc fractions and chord
   fractions are input formats, converted at the door
   ([0028](0028-layer-extents.md), [0031](0031-metric-layer-edges-and-partial-layers.md)).
5. **No thresholds.** A regime change is driven by a continuous measure in metres
   and located as a span crossing. Topology is fixed between crossings and changes
   in one bay at each.
6. **Smoothness matches what is consumed.** A quantity that is differentiated twice
   comes from a C2 law. Imported data is never smoothed into geometry the file
   does not contain ([0014](0014-smooth-authored-span-laws.md),
   [0017](0017-analytic-surface-derivatives.md)).
7. **Refuse with a margin, never fold.** Each feasibility limit is a signed margin
   in metres that a caller can read. Negative means a typed refusal; an optimiser
   uses the same margin as a constraint.
8. **One set of invariants, two verification ladders.** Reference blades are
   checked against published values and the exact solid; designs by the fuzzer and
   derivative checks. Both run the same mesh and section invariants, and a round
   trip from an imported blade to parameters and back ties them together.

**Why.** The two uses fail in opposite ways. A reference blade fails by silent
misreading: a file meant one thing and the kernel built another (a windIO arc
measured without a flatback's base misplaced the IEA 22 MW webs by up to 0.65 m,
#232). A design fails by a silent jump: a flag flips and the answer moves (the
`te_blunt_eps` pinch, #223). Each rule closes one of those failures, and putting
both doors in front of one blade means a fix made for one use holds for the other.

**Follows.** Rows F1 to F7 in the plan doc carry the work: the trailing-edge
chain (0030), the open fixes for cap slivers and the reference axis, the import
report and the windIO arc convention, feasibility margins as an interface, a
reference-blade acceptance suite run against the private checkout (tests skip
without it, [0010](0010-no-private-data.md)), a topology signature, and an
imported blade as a starting design. A feature that breaks a rule needs a new
decision that says why.
