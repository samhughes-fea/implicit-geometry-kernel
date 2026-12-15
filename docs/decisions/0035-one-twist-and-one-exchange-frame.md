# 0035. One twist and one exchange frame: the section frame is the rotation-minimising frame turned by the measured twist

*Accepted by the maintainer on 2026-12-12 (issue #282, BG-100, PR #283).*

*Note, 2026-12-15 (0.9.14, plan CR17):* the public `section_normal_at` (function and
`BladeGeometry` method) is removed; the normal section is
`blade.probe(field, s, plane="normal")` ([decision 0041](0041-a-section-is-a-probe-of-one-blade-field.md)).
The builder's normal cut stays private as the independent measure of the section twist.

**Decision.** The blade is one map from the reference axis's arc length `s` and a wall
coordinate to space,

$$\mathbf{X}(s,t) = \mathbf{r}(s) + \xi_1(s,t)\,\mathbf{d}_1(s) + \xi_2(s,t)\,\mathbf{d}_2(s), \qquad \mathbf{d}_3 = \mathbf{r}'(s),$$

and its frame and rates are defined once:

- **Frame.** `d1, d2` are the rotation-minimising frame of the axis
  ([0024](0024-sections-normal-to-a-curved-axis.md)) turned about `d3` by the twist.
  The rotation-minimising frame has no spin about `d3`, so all spin is twist.
- **Twist.** The twist is the angle of the section's chord line in the plane normal to
  the axis, measured from the rotation-minimising frame: the angle `section_normal_at`
  already recovers. The authored twist (an angle about `z`) is an input convention,
  converted to it once at the door ([0033](0033-one-blade-two-doors.md) rule 2). On a
  straight axis the two are the same number.
- **Frame rates.** The Darboux vector `k = (k1, k2, k3)` of that frame, per metre of
  arc: `d_i' = k x d_i`. `k1`, `k2` carry prebend and presweep, `k3` the pretwist.
  `ds_dz` is reported beside them for conversion.
- **Exchange frame.** Consumers exchange vectors in B ([0025](0025-B-is-right-handed.md));
  every other frame is an explicit map from B, and pseudo-vectors (curvatures, twist
  rates) change sign under the swap.

**Why.** Today there are two twists. `ReferenceAxis.frames` turns the rotation-minimising
frame by the authored twist and reports its rate as `k3`, while `section_normal_at`
measures the chord angle in the normal plane. On a bent axis they differ: by 0.5 to
1.1 deg at 17 deg slope on a 4 m test blade, and `k3` differs from the measured twist's
rate by 5 to 10 % (BG-100). A consumer that takes the frame from one and the section from the other
counts part of the twist twice or not at all. With one twist, `X` splits uniquely into
axis, frame rates and shape, and the shape rates (taper) contain no twist, prebend or
sweep.

**Follows.**
- Closure checks in `tests/canonical/test_twist_and_frames.py`: the frame is orthonormal
  and right-handed with `d3` the tangent; `k` equals the frame's own rotation rate from
  differences; the B round trip is the identity; on a straight axis the measured and
  frame twists agree. Two checks on bent axes are strict `xfail` against BG-100 until the
  code follows this record.
- Code (after acceptance): `frames()` and `k3` take the measured twist; the authored
  twist about `z` is kept as an input and reported in the import report where it differs.
- Taper rates (plan gap G33, #244) are then `d xi / ds` at fixed `t` in this frame.
