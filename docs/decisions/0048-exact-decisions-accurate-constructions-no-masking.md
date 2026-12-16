# 0048. Exact decisions, accurate constructions, no masking

*Accepted 2026-12-15 (maintainer, from the tensor-gaps review of 15 Dec; issue #347,
plan rows RB0 to RB8).*

**Decision.** The kernel follows the robustness model of computational geometry
(the exact geometric computation paradigm used by CGAL, JTS/GEOS and Shewchuk's
predicates), not exact arithmetic everywhere:

1. **Exact decisions.** Every combinatorial decision is made by a robust predicate:
   orientation, segment crossing, side of a line, in-circle. A predicate's sign is
   right for every input of doubles, so the topology the kernel builds (cells,
   crossings, the Delaunay fill, element orientation) never depends on round-off.
   Orientation is `geos.orientation`: the floating determinant is accepted when it
   clears Shewchuk's error bound, and the rare call that does not is recomputed in
   rational arithmetic, which is exact for every finite double. It is the one
   orientation predicate in the kernel. GEOS's own `GEOSOrientationIndex`
   (double-double) was considered and not bound: it is robust but not exact for
   every input, and a ctypes call per test costs more than the filter. No decision compares a floating expression
   with `== 0.0`.
2. **Accurate constructions with a stated error.** Computed points, curves and
   integrals are floating-point constructions. Each one's error order is stated in
   its R section and checked in V. Exactness to round-off is required only where
   the representation makes it free (the Green moments on cubic segments, R7.16).
   The GEOS precision model is an explicit entry of the tolerance set and is
   recorded in provenance, even while it is floating.
3. **Implicit fields say what they are.** Each SDF node states whether its field is
   an exact signed distance or a bound with a Lipschitz constant (R4 Limits 1 to 3),
   and the CSG rules propagate it. Code that reads `|phi|` as a length (a
   thickness, a clearance, a band) requires an exact distance or uses the bound
   as a bound. Nodes return an analytic gradient with `phi`; finite differences of
   the field are not used for gradients.
4. **Derivatives.** Analytic where the representation is explicit; otherwise a
   difference with an error estimate (Richardson), reported with the value. Design
   derivatives stay defined by [0045](0045-design-derivatives-of-the-field.md); the
   tangential part at fixed partition `t` is a parametrisation artefact, so the
   derivative that carries meaning is the normal velocity `V_n` plus the
   partition-end velocities.
5. **No masking.** Degenerate or invalid input raises with its reason, or the
   result carries a named event saying where and by how much the model departed
   from the input. Not allowed: epsilon guards that turn a degeneracy into a
   finite number (`np.maximum(x, 1e-24)` under a division), silent repairs of
   invalid polygons (`buffer(0)`, `make_valid`) and broad `except` fallbacks that
   change the result. A repair the kernel keeps is an event with the area it
   changed; a broad `except` only re-raises with context.
6. **Tests match the claim.** A quantity that is exact is tested at round-off. A
   looser tolerance is allowed only where R states the error order, and the test
   cites the equation. Objectivity is tested: scalar invariants do not change under
   a rigid motion or a reparametrisation, and typed tensors transform by their
   frame rules. The surface tensors meet the Gauss and Codazzi–Mainardi equations
   to the patch's stated order (see the RB8 note below).

**Why.** The kernel is meant to be research grade: a result must either be right
or say how wrong it can be. Floating-point predicates can return the wrong sign
near degeneracy, and the topology built from them then differs between machines
or between nearly equal inputs; guards and repairs hide that instead of reporting
it. Exact arithmetic for every construction would cost a great deal and buy
nothing the stated error orders do not already give. Exact decisions and stated
construction errors are the standard way to get both robustness and speed.

**Not adopted.** Exact (rational or arbitrary-precision) constructions throughout;
rebuilding every field as a true distance (a stated Lipschitz bound is enough);
automatic differentiation through the section builder, which is procedural
(polygon buffers and GEOS overlay) and whose tangential derivative at fixed `t` is
not meaningful.

**Follows.**
- Plan rows RB1 to RB8 in [REFACTOR_PLAN](../internal/REFACTOR_PLAN.md): robust
  orientation (RB1), robust in-circle (RB2), GEOS precision model (RB3), SDF
  exactness record (RB4), analytic SDF gradients (RB5), a CI ratchet on masking
  (RB6) and its burn-down (RB7), objectivity and Gauss–Codazzi tests (RB8).
- The ratchet (RB6) counts epsilon guards, broad `except` clauses, silent repairs
  and test tolerances looser than `1e-4` without an R citation; the counts may only
  fall, like the tolerance-literal ratchet.
- Golden numbers should not move: robust predicates change only decisions that were
  degenerate, and gradients change only solver steps. A golden number that moves is
  a degenerate case and goes in the bug log.

**Note, 16 Dec 2026 (RB8).** Built from one set of analytic derivatives of
`x(t, z)`, as `PartitionPatch` and `surface_tensors` are, the pointwise Gauss and
Codazzi–Mainardi equations hold identically: the mixed third derivatives cancel
(Brioschi's numerator reduces to `x_tt.x_zz - x_tz.x_tz`), so a pointwise residual
cannot fail and is not added. The integral check `PartitionPatch.gauss_bonnet`,
which has boundary terms, stays the consistency test of the patch derivatives. A
pointwise residual becomes meaningful only for forms held as separate data (for
example interpolated node fields), and is added if such a consumer appears.
