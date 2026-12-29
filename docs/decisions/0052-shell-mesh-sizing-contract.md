# 0052. The shell mesh meets one sizing contract on every concept

*Asked for by the maintainer on 2026-12-22: "the meshing algorithm should be
systematically stable for all blade concepts", with "the best long term systematic,
general solution" for each open choice. Proposed in this record; accepted when its pull
request merges. Amends [0018](0018-terminations-on-persistent-mesh-lines.md); applies
[0048](0048-exact-decisions-accurate-constructions-no-masking.md) and
[0039](0039-topology-signature-along-the-span.md). Plan rows SS1 to SS6, issue #448.*

**Decision.** The partition shell mesher sizes every skin and web element against the
element size `h` by one contract, the same for every layout, with no length in metres
and no rule keyed on a layout or on a number of webs. One new tolerance class, the
merge fraction `e` (default 0.1), is the only parameter. Four rules:

1. **Line identity.** Two mesh lines closer than `e h` along the section at a station
   are one mesh line there. The line keeps both names in the skeleton, so a consumer
   still finds each feature. Lines closer than `e h` along the whole span are one line
   everywhere. Lines that converge along the span become one line from a located event
   row on.
2. **Counts follow width.** The number of columns of a bay in a row interval is the
   bay's width over `h`, rounded, and at least one. Where the count differs between
   two rows the interval holds a conforming all-quad transition. This is the
   count-changing band that 0018 left as an opt-in later step; it is now how the
   mesher works, and 0018's persistent lines remain the lines between which the
   counts are set.
3. **Every event is a row.** A web that starts or ends, a cap that meets or leaves the
   trailing-edge closure, two keys that cross and a band's end are each located by
   bisection, with the bracket kept, and are rows of the mesh before any regular row is
   placed (0039). Two events closer than `e h` along the span share one row.
4. **Span pitch is graded.** The pitches of two neighbouring rows differ by at most
   2 to 1, the rows either side of an event row included.

**What the contract guarantees.** For every skin and web quad of a feasible blade:

- each edge is at least `e h` and at most about `1.5 h` long, so the aspect ratio is at
  most about `1.5 / e`;
- the scaled Jacobian is at least the kernel's acceptable value for a quad (0.3);
- the mesh is built, or the mesher raises an error that names the rule it could not
  meet and the station.

**What it costs, and why that is not masking.** Under rule 1 a partition boundary's
mesh line can stand up to `e h` from the boundary. That is an accurate construction
with a stated error (0048): the bound is `e h`, it goes to zero with `h`, each merge is
a provenance event with its distance, and the section's own regions keep the exact
boundary. The other course, an exact line at any spacing, has no bound on element
quality: on the gallery blade it gives edges of 4 µm against `h` = 80 mm.

**Why.** Measured on main before this record (18 gallery layouts, 12 m tapered blade;
BG-128 has the table). At `h` = 120 mm every layout, the one without webs included, has
8 to 27 % of its quads with an edge under `0.1 h`. At `h` = 80 mm two layouts with four and five webs raise `PartitionMeshError`; six
layouts with two and three webs have 734 to 1,268 skin quads of aspect ratio above 100,
the worst 20,797; the other ten reach 36 to 38. Three causes account for all of it and
none depends on the number of webs: partition boundaries at one web foot kept as
separate lines 4 µm apart; a bay that narrows toward the tip keeping its inboard column
count; an event between two rows. More webs give more lines to converge and more
events, which is why those layouts failed first. A fix tuned on them would leave the
causes in place.

**Checked by.** `tests/mesh/test_shell_sizing_contract.py` measures the contract on all
gallery layouts and records the checks each fails today. The record may only shrink.
The contract holds when it is empty; the same checks then run over the catalogue's
feasible layouts, at three sizes and with prescribed stations (plan row SS6,
`tests/mesh/test_shell_sizing_catalogue.py`).

**Rule 2 as built** (plan row SS4, R9.28 and R9.29). The contract's lengths are
measured against the local edge the sizing rule asks for, `h` or the curvature edge
of the sagitta rule where that is shorter: a nose refined for curvature is not a thin
column. Each element records that edge (`element_quality["target_edge"]`). A count is
the width in local edges rounded up, raised by one where needed so a segment's counts
keep one parity along the span; a count then changes by two, with the three-to-one
quad pattern, and every edge of a segment at least one edge wide is between half the
local edge and the local edge. The pattern's worst scaled Jacobian on the gallery
blade is 0.45, above the floor, so no triangle is asked for on that account.

**Not decided here.** The transition template of rule 2 (which all-quad pattern) is
chosen in its pull request against the Jacobian floor. If no all-quad pattern meets
the floor in some configuration, that pull request raises it as a decision; a triangle
on a skin patch needs one, since the element rule keeps skin and web patches quads.

A partition that is itself narrower than `e h` over a length of span (a thin
trailing-edge face on a coarse mesh) is the hard case of rule 1: merging its two lines
leaves the partition without elements there. Plan row SS3 measures how often it
happens and settles whether such a partition is merged, with an event, or kept as one
column outside the edge bound.

**Design basis for the steps after rule 2 (22 Dec 2026).** The remaining steps follow
structured-grid practice for thin walls, the same for flat, singly curved and doubly
curved ones up to the last item:

- Topology before nodes. The blocks of the mesh (a partition between two mesh lines
  over a run of rows) are one explicit graph, checked before a node is placed, as in
  multi-block grid generators. Plan row SS4b. Built as `mesh.shell.BlockGraph` (#490):
  the mesher makes it and checks it before its first node, an error names the block
  and the row, and the mesh keeps it as `ShellMesh.blocks`.
- Counts are one problem. The column counts of all blocks are solved together
  (interval assignment), with the per-segment rule of rule 2 as the fallback. Plan row
  SS7. Built as an option (`counts="solve"`, #497) and measured on the eighteen
  gallery layouts: the problem separates by segment, its exact solution meets the
  contract with the same worst quality as the per-segment rule and up to 6 % fewer
  elements, and is not better in quality. The per-segment rule stays the default; a
  change of default is a maintainer decision.
- A density change is a clamp of one row. The three-to-one quad pattern is the default.
  A row of five-sided elements, which changes a count by one with no inside nodes, is
  an option and not a replacement (maintainer decision). Plan row SS8.
- Two real lines that converge share a node, and the strip between them ends in one
  triangle on the skin, logged (maintainer decision). This is the one skin triangle
  the element rule admits outside the trailing-edge closure. Plan row SS4c.
- Inside nodes of a block come from transfinite interpolation in arc length and span.
  A flat or singly curved block needs nothing more. Elliptic smoothing is for doubly
  curved blocks only, holds the mesh lines, and is kept only where quality does not
  drop; it is built only if measurement by curvature class shows a shortfall. Plan
  rows SS10 and SS11.

**Rule 1 along part of the span, as built (22 Dec 2026).** Two neighbouring lines
within `e` local edges of each other at a station meet at that station (R9 (R9.30)):
a held line gives way before a partition boundary, a partition boundary before a web
foot. The strip between them ends in triangles in the bay where they part, the one
kind of skin triangle outside the trailing-edge closure, and the strict check admits
it only at a node two skeleton lines share. The trailing-edge closure's extent is
read per station. Left open: a web within `e` edges of another line over its whole
height (a narrow member), where meeting would leave the web no height.

**Rule 4 as built, first part (23 Dec 2026).** A gap beside a bay shorter than half
the target edge is filled with rows at equal steps of a size function that grows by
two per bay from that bay (R9 (R9.31)); gaps with no short bay beside them keep
their equal bays, so blades without a close event keep their rows. The inverted
quads at the root of the four- and five-web layouts were not a matter of pitch: the
ring started at the closure's first node, which jumps where the aft web starts, and
now starts at the trailing-edge vertex (R9 Section 3.18). Left open: row pitch by
span curvature.

**Pentagon transitions, as built (23 Dec 2026).** Rule 2 says "in quads", and that
stays the default. `transitions="pentagon"` is an option beside it: a count changes
by one in a single five-sided element with no node inside the bay (R9 (R9.32)), so
the counts need no parity and a strip can lose one column where the quad pattern
needs room for two. The contract's bounds are the same in both modes. A change of
default is a maintainer decision on the comparison over the gallery layouts.

**A member narrower than the edge asked for (maintainer decision of 23 Dec 2026).**
A web a few millimetres tall near its end, the skin strip between its foot and the
trailing edge, and a trailing-edge face a few millimetres wide are the geometry: the
member keeps its true extent (as a web that runs into the trailing edge keeps its
true end), and no line gives way, since a web's foot does not move. The contract's
shortest-edge bound is therefore taken against the smaller of the edge the sizing
rule asks for and the member's own width there: `element_quality["target_edge"]` of
a web element is at most the web's height at the two stations of its bay, and that
of an element in a strip of one column between two lines that are both there (or in
the trailing-edge closure) is at most the strip's width. Held lines that split such a
gap into strips of one column do not change its size: the strips are judged against the
whole gap. With
this every gallery layout meets the whole contract at `h` = 120 mm, and the test's
list of recorded failures is empty.

**Rule 1 for layer edges, as built (26 Dec 2026).** A layer edge within `e h` of
another line stands on it (R9 (R9.36)), measured from the edge's own authored place, so
edges do not chain; it goes no further where two lines meet along part of the span. The
two edges of one layer keep their own width apart. The layer's authored extent is not
changed: the distance is on the mesh's skeleton line, and an element that the edge
crosses carries the layer at its covered share, which is how decision 0031 already
carries a ply whose edge has no line. An edge that crosses a web foot is a new line on
the far side, as a partition boundary is (R9 (R9.37)).
