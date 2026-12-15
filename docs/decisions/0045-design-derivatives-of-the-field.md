# 0045. Design derivatives are derivatives of the one blade field

*Accepted 2026-12-15 (plan gap G13, row CR15): proposed 2026-12-12 and accepted with the
maintainer's plan of 2026-12-12, recorded in the 0.9.13 release.*

**Decision.** The derivative of any geometric output with respect to a named blade
parameter (`blade.available_parameters`) is taken from one object,
`BladeField.derivative(parameter)`, the field's `dX/dp`. Every image of the field
reads its derivative from it: points of runs, mesh nodes through their run
parameters ([0038](0038-mesh-nodes-carry-their-parameters.md)), and a section jet's
points and thin-wall integrals ([0041](0041-a-section-is-a-probe-of-one-blade-field.md)).

- The neighbouring blades `p ± h` are cut at the base field's own stations, without
  refinement, so the derivative is the field's own with its topology frozen.
- A parameter step that changes the topology (decision
  [0039](0039-topology-signature-along-the-span.md)) is refused, not differenced
  across the jump.
- The default step is `Tolerances.gap · max(|p|, 1)` (the tolerance model, plan TM).

**Why.** Today derivatives exist only for section properties (the Hadamard shape
derivatives of the section backends) and as a node covariance. Each consumer that
needs `dX/dp` (an optimiser, a tolerance study) would otherwise rebuild blades and
difference whatever it reads, with a different station set and a different
refinement each time: two computations that drift.

**Follows.**
- Check: chained derivatives equal central differences of rebuilt blades
  (`tests/blade/test_field_derivative.py`).
- Tolerance covariance of the mesh and of the jet follows from the same Jacobian
  (extends W6); a closed-form `dX/dp` per parameter can replace the differences later
  without changing the interface.
