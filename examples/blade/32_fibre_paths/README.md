# 32 · Fibre paths and the ply-angle reference

Figure R8.2 of the R manual: curves a tow can follow on a skin patch, and the frame a
ply angle is measured in. `geodesic_path` and `fixed_angle_path` integrate (R8.24) and
(R8.25) on a `PartitionPatch` and return a `FibrePath` with its geodesic curvature,
normal curvature and geodesic torsion (R8.30). `PartitionPatch.tensors` gives the
fundamental forms and curvatures (R8.19). `BladeField.reference_frame` and
`fibre_direction` are the ply-angle reference of
[decision 0046](../../../docs/decisions/0046-ply-angle-reference-field.md); the angle
itself is the ply book's. Theory: [R8 · Loft and members](../../../docs/r/R8_loft_members.md),
Section 3.12.

![Paths on a cylinder and a cone, Clairaut, steering and the Darboux frame](figures/fibre_paths.png)

```bash
python examples/blade/32_fibre_paths/fibre_paths.py
```

## Checks

| # | Result | Equation | Value |
|---|---|---|---|
| 1 | On a cylinder the geodesic is a helix and the fixed-angle path is the same curve | (R8.24), (R8.25) | $\lvert z - z_0 - s\cos\alpha\rvert$ 6.6e-7 m, $\kappa_g$ 1e-16, paths within 1.6e-8 m |
| 2 | On a cone the geodesic keeps $r\sin\alpha$ (Clairaut) and drifts; the fixed-angle path needs steering | (R8.25) | spread 3.1e-4 relative, drift -2.6 deg; steering $\kappa_g$ up to 0.073 1/m |
| 3 | $\kappa_n$ and $\tau_g$ equal Euler's formulas from the principal curvatures | (R8.30) | 7.3e-7 and 4.2e-7 1/m |
| 4 | Both surfaces are developable, the cylinder's curvature is $1/r$, Gauss-Bonnet holds | (R8.19) | $\lvert K\rvert$ 1.5e-11 1/m² on the cone's trailing-edge panel, whose edges are generators (1.2e-5 on its leading-edge panel, whose cap end crosses them by about 0.9 deg along the span, BG-207); $\lvert k\rvert - 1/r$ 7.1e-4 1/m away from the ends (2.26 against 2.01 at t = 0.98, R8 Limit 6); residual 2e-12 rad |
| 5 | `fibre_direction` is cos(a) e1 + sin(a) e2 of `reference_frame`, unit, in the tangent plane | decision 0046 | 1.1e-16 |

↑ [blade examples](../README.md)
