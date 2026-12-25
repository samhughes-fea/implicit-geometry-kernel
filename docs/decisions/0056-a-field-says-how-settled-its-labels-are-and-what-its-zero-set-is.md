# 0056. A field says how settled its labels are and what its zero set is

*Asked for by the maintainer on 2026-12-23 and accepted with the plan of that day
(2026-12-25). Proposed in this record; accepted when its pull request merges. Amends
[0048](0048-exact-decisions-accurate-constructions-no-masking.md) item 3 and serves
[0042](0042-section-regions-tile-the-section.md). Plan rows LV1 to LV5.*

**Decision.** Two additions to what a field reports.

1. **Every label carries its margin.** `FieldSample` gains `margin` (N,): at each point,
   the smallest amount by which the point's label wins every combinator that chose it.
   It is positive where the label is settled and zero on a switch line between two
   labels. One rule per combinator, from the label rule it already has:

   | Combinator | Label | Margin |
   |---|---|---|
   | Leaf, `TagNode` | its own id | `+∞` |
   | `Union` | nearer child | `min(μ_w, \|φ_a − φ_b\|)` when the labels differ, `μ_w` when they agree |
   | `Intersect`, `MaxNode` | farther child, or `meta_from` | the same with max; `μ` of `meta_from` |
   | `Subtract`, `TrimNode`, `FieldOffsetNode`, `MidSurfaceNode` | base's | `μ_base` |
   | `PriorityUnionNode` | highest-priority child `k` that contains the point | `min(μ_k, −φ_k, min over higher-priority j of φ_j)`; outside every child, as `Union` |
   | `Offset`, `Shell`, `Slab`, `Rotate`, `SpanIntervalNode` | child's | `μ` of the child |

   `w` is the child whose label was taken. The margin is a value of the fields: where
   both children are 1-Lipschitz, `μ/2` bounds the distance to the switch line from
   below, and it is that distance where both are exact and their nearest points lie in
   opposite directions, as between two members side by side. Where two children share a label the rule takes the winner's margin, so it is
   a lower bound and never claims more. `field_gradient` returns `∇μ` by the same
   one-sided rules as `∇φ`, with no difference quotient. Labelling a region by the
   leaf it descends from is the classical attribution of CSG (Rossignac and Voelcker
   1989, R0 bibliography); the margin makes that attribution a continuous quantity.

2. **A distance record says what its zero set is.** `DistanceRecord` gains `zero_set`:
   `"boundary"` when `φ = 0` holds on the boundary of the solid the tree describes and
   nowhere else, `"superset"` when it may hold other points, and `"unknown"` for an
   opaque leaf that has not declared it. Primitives and rigid maps give `"boundary"`;
   a `Union` or `PriorityUnionNode` gives `"superset"` unless its children's boxes
   show them apart, because two children that touch along a face put `φ = 0` on that
   face inside the solid. A level set away from zero (an offset, a shell, a slab) is a
   boundary on a side where the field is an exact distance, so a dilation of an exact
   outside buries a shared face, and elsewhere it is a `"superset"`, since a bound can
   have false minima. An erosion of a `"superset"` field (a negative `Offset`, a `Shell`, a
   `Slab`) raises with the reason instead of returning a solid split along its internal
   faces (0048 item 5). A reader of a zero set or of `|φ|` as a length states which
   record it needs and checks it.

**Why.** Labels are discrete today: a point is in a cap or a web, with no measure of
how close it is to being in the other. Near-ties in the section's tiling are where
SG-044 and SG-045 live, the quadtree backend has no way to move a label boundary with a
parameter, and a member clipped to nothing simply disappears. Measured on main
(755210a): `Union(Box(-0.5, 0, 0.5, 0.5), Box(0.5, 0, 0.5, 0.5))` has `φ = 0` along the
whole shared face at `x = 0`, and its erosion by 0.1 has `φ = +0.1` there, two solids;
`distance_record` reports `"outside"` and `"none"`, which is right for distances but says
nothing about the zero set. `structure.wall_meta` and `structure.material` are
`PriorityUnionNode`s of regions that tile (0042), so every internal member and layer
interface is such a face. No reader of their `φ` was found on main, and none of the
4,710 erosion-type nodes built across the catalogue, a lofted blade's `wall_meta` and a
section solid mesh had a union in its base; the record stops a future one. A prototype
of the margin from the children's cached samples cost 1.3 % on the quadtree backend.

**Follows.**

- LV1: the four cases where CSG stops being a distance (a difference with a false
  extremum, an inward offset of a union, an outward offset of an intersection, a union
  of solids sharing a face) as V1 rows; `DistanceRecord.zero_set`; an R4 Limit.
- LV2: zero loops, the area method's boundary cells and the Newton projections check
  the record (a projection that stops where `|φ|` exceeds `Tolerances.solve` is an
  event); the erosion refusal, after the private reference blades and root cylinders
  are run locally.
- LV3: `FieldSample.margin` (default `+∞`, so existing nodes and callers keep working)
  and the combinator rules, against brute-force distances to the switch line; the
  catalogue's section-property time within 5 %.
- LV4: `∇μ`; `sdf.label_ties(node, points, tol)`; a tie count per region pair in the
  whole-section tiling check, which finds SG-044 and SG-045 on main with their `xfail`
  marks unchanged.
- LV5: region sensitivities of the area method by Hadamard on `{μ = 0}`, checked label
  by label against the boundary method.
- Additive throughout: `φ` and labels do not change and the golden numbers do not move.
