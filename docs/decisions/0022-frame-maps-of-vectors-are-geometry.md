# 0022. Frame maps of force and moment vectors are geometry

**Decision.** `frames.tensors` keeps `transform_forces_B_to_S`,
`transform_forces_S_to_B`, `transform_moments_B_to_S` and
`transform_moments_S_to_B` beside the point, second-moment and thickness maps.
Rotating a vector or tensor from one of the kernel's frames to another is
geometry, whatever the vector stands for. The kernel still computes no loads: it
never makes, sums or applies a force or a moment. It only says how a component
given in one frame reads in another.

**Why.** The maps are the same 2-D rotation by the station twist that places the
section's points (CF-004 made bending moments rotate with exactly the twist the
points use). Moving the force and moment maps downstream would split one frame
convention across two repositories, and a consumer could then rotate its
moments by a different twist from the geometry's. Hard rule 13 ("no loads") is
about physics a solver owns, not about frame conventions.

**Follows.**
- New maps in `frames/` may carry any vector or tensor between kernel frames.
  They take components and a frame (twist, pitch axis) and return components;
  they never take a load case, a material or a stiffness.
- Load cases, load sums and the physics that uses these maps stay downstream
  ([0001](0001-geometry-only.md)).
