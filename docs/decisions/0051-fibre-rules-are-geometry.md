# 0051. Fibre rules are geometry the kernel evaluates; the angle stays the ply book's

*Decided by the maintainer on 2026-12-18 (issue #289): asked whether the kernel or plybook
should evaluate per-element fibre angles, the maintainer chose the kernel. This matches
plybook's decision 0004, choice 1. Amends the "never owns" list of
[SCOPE.md](../../SCOPE.md); builds on [0028](0028-layer-extents.md) and
[0046](0046-ply-angle-reference-field.md).*

**Decision.** A ply book hands a fibre rule with a layer's extent
(`LayerExtent(fibre=...)`), as it hands the extent's thickness law. The kernel defines
the rule types and evaluates them on the surface, and reports one angle per layer of
every element (`ShellMesh.layer_angles`): radians, counter-clockwise about the element
normal from `e1` of the element's laminate frame E, in `(-pi/2, pi/2]`.

- Two rules for now: `AlongDirection(direction, offset)`, the fibre at a fixed angle from
  a global direction projected on the surface, and `GeodesicFrom(angle, z0, n_tows)`,
  tows that leave a start station at an angle and follow geodesics of the host's patch
  (`blade.geodesic_path`).
- The kernel never chooses an angle. There is no default rule. A layer with no rule
  reports NaN, and a mesh with no rule anywhere reports no angles (`layer_angles == ()`),
  so every existing mesh and golden number is unchanged. A constant angle or a law of
  span stays with the ply book (its `PlyDefinition.angle`).
- Where a rule has no answer on an element or segment its extent covers (a geodesic tow does not
  reach it, the direction is normal to it), evaluation raises; it never guesses
  ([0048](0048-exact-decisions-accurate-constructions-no-masking.md)).

**Why.** The angle a geodesic tow or a fixed surface direction makes with E is a property
of the surface in radians, measurable without a material (the first question of
[SCOPE.md](../../SCOPE.md)), and both the shell solver and the section model need the
same answer, so it belongs here (the second question). A ply book that evaluated it would
walk the shell mesh and the section cuts separately and compute one geometric quantity
twice. The kernel stays material-free: it evaluates a rule it is handed and reports a
number beside an opaque key, as it already does for thickness.

**Follows.**
- Consumers pass the angles on as `laminate_for(keys, thicknesses, z, angles=)`, an
  optional keyword, so callers without rules keep working (plybook P9, shell-fem #117).
- One evaluator serves the mesh and the section cuts (`blade.fibre_rule_angles`): a cut
  reports the angle of each layer on each wall segment (`CutLayerAssignment.layer_angles`)
  and at points (`PointLayers.layer_angles`), about the same normal and from the same
  `e1` as the mesh.
- Tows cross from one partition of the skin into the next as on the unfolded surface
  (R8.32), so a geodesic ply is not cut at a partition edge. They do not go round a fold
  of more than 30 degrees (`GeodesicFrom.max_fold`), such as a sharp trailing edge, nor
  past a web's foot; a place behind one that no tow passes still raises.
- Decision 0044 moved E's `e1` to the projected axis tangent on a bent axis (#438), and
  the reported angles followed it: the rules measure from the same frame E as the mesh.
  A geodesic starts at its angle from `e1` at `z0`.
