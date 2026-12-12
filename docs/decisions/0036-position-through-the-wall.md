# 0036. Position through the wall: X(s, t, n), layers are intervals of n, offsets are derived

*Accepted by the maintainer on 2026-12-12 (issue #282, PR #283).*

**Decision.** A point in a wall is

$$\mathbf{X}(s,t,n) = \mathbf{X}(s,t) + n\,\mathbf{N}(s,t),$$

with `X(s, t)` the node surface (the skin or web mid-surface,
[0004](0004-cap-on-skin-mid-surface.md)) and `N` its unit normal, outward on the skin.
Each layer of a wall is an interval `[n0, n1]` of `n`; the layers of a point tile the
wall from its inner face to its outer face. The stack is the source of truth. Every
offset the kernel reports is derived from it:

- a skin stack ends at the outer mould line, `n = +thickness / 2`;
- a web stack is centred, `n` from `-T / 2` to `+T / 2`;
- the eccentricity of a stack of total `T` on a skin gauge `thickness` is
  `(T - thickness) / 2` inward, wherever it is reported (`ShellMesh.eccentricity`,
  `ShellRun.eccentricity_m`, `LaminateOffsetRegion.eccentricity_m`).

A tangential offset (the `(normal, tangential)` eccentricity of a wedge sub-partition,
[0016](0016-property-only-sub-partitions.md)) is not a through-thickness quantity: it is
a shift in the wall coordinate (decision 0037) and is reported as one.

**Why.** The same offset is held four ways today (the mesh, the shell-graph run, the
offset region and the sub-partition vector), and BG-091 was one of them drifting from the
others. With layers as `n` intervals there is one number to store, the stack, and the
rest follow.

**Follows.**
- Closure checks in `tests/canonical/test_through_thickness.py`: on the mesh, with and
  without layer extents, the layers tile the wall, a skin stack's outer face is on the
  mould line and the eccentricity is `(T - thickness) / 2`; a web is centred; a cut's
  offset region, its run and the mesh at that station report the same number. All pass
  on 0.9.11.
- Code (after acceptance): a helper that returns each element's or segment's layer
  intervals in `n`, and the stored eccentricities documented as derived from it.
