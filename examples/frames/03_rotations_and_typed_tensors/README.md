# 03 · Rotations, screws, span rates and typed tensors

Figure R12.1 of the R manual. Frames along the span are rotations in SO(3): `so3_exp`
and `so3_log` map between a rotation and its rotation vector, `interpolate_frames`
follows the geodesic between two frames, and `screw_between` gives the constant
screw from one placement to the next. `SectionJet.rates` splits each run's span rate
into the rigid motion of that screw and the section's own shape rate. Every vector
and tensor the kernel returns carries its frame and kind: `typed_field` reads it,
and `TypedTensors` / `TypedVectors` map between frames with a `FrameAtlas`.
Theory: [R12 · Frames and rates](../../../docs/r/R12_frames_rates.md),
[R1 · Frames](../../../docs/r/R1_frames.md);
[decision 0025](../../../docs/decisions/0025-B-is-right-handed.md) for B and pseudo-vectors.

![Frames on a bent axis, convergence of geodesic frames and screws, rates of a twisting prism, a tensor in two frames](figures/rotations_and_typed_tensors.png)

```bash
python examples/frames/03_rotations_and_typed_tensors/rotations_and_typed_tensors.py
```

## Checks

| # | Result | Equation | Value |
|---|---|---|---|
| 1 | `so3_log` inverts `so3_exp` away from a half turn | (R12.1)-(R12.3) | 1.3e-13; near $\pi$ the error grows as $10^{-15}/(\pi-\theta)^2$, $2\times10^{-3}$ at $\pi - 10^{-6}$ (CF-006, reported) |
| 2 | Geodesic midpoint and screw equal the axis frame and Darboux vector to $O(\mathrm{d}z^2)$ | (R12.4), (R12.7) | orders 2.00, 2.00 |
| 3 | The typed Darboux vector is a pseudo-vector in D; on a straight axis it is the twist rate | decisions 0025, 0035 | 2.8e-17; 0.052360 rad/m |
| 4 | The screw in the section frame is the jet's kappa; a twisting prism's skins move rigidly, its webs roll; a taper adds shape rate | (R12.6), (R12.8) | skins 7.6e-4 of the fastest speed, webs 0.12; taper skins 0.72 |
| 5 | Second moments as a typed tensor map B to S as the named transform and keep their principal values | (R1.19)-(R1.21) | 8.9e-16, 1.8e-15 relative |

↑ [frames examples](../README.md)
