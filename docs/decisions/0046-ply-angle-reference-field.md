# 0046. Ply angles are measured from one reference field: the projected axis tangent

*Proposed 2026-12-12 (plan gap G14, row CR16). Implemented on the acceptance of the
plan of 2026-12-12; the maintainer settles the decision.*

**Decision.** The direction a ply angle of zero points along is one field on the blade
surface, read from the blade field ([0041](0041-a-section-is-a-probe-of-one-blade-field.md)):
`BladeField.reference_frame(run, t, z)`.

- `e3` is the field's unit normal `x_t × x_z`, the same normal `locate` measures `n` along.
- `e1` is the reference axis tangent `d3` at the point's span position projected onto
  the tangent plane: the same `e1` as the mesh's laminate frame E on a bent axis
  ([0044](0044-span-position-is-s.md)).
- `e2 = e3 × e1`. Where `d3` is normal to the surface there is no reference and the
  call raises; it never falls back silently.
- A fibre direction is `cos θ e1 + sin θ e2` (`fibre_direction`). The angle θ is
  plybook's (a rule type on its `LayerExtent`); the kernel has **no default angle**,
  so the call takes θ as a required argument.

**Why.** Projection is local and path independent: the reference at a point does not
depend on where a parallel transport started or which way it went round a cell, and
it is the frame shell-fem already reads from E. Parallel transport of the axis
direction was the alternative (proposal G14); it gives a frame with zero geodesic
twist but different answers on the two sides of a closed cell, so it would need a cut
and a convention that the projected tangent does not. The kernel answers where a
direction points, never which ply sits there (the boundary record in tidalshell's
`docs/boundaries.md`).

**Follows.**
- Closure: on skin nodes the field frame's `e1` equals the mesh frame's `e1` to the
  mesh's normal error (`tests/blade/test_field_reference_frame.py`).
- plybook's angle-rule type (its P9, after kernel W7) evaluates through
  `fibre_direction`; the tidalshell boundary record names this hand-off.
