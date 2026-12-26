# 30 · Design derivatives and uncertainty

Figure R13.1 of the R manual: derivatives of the blade field in its named inputs, their
error estimates, the covariance they carry, and the same derivative on the shell mesh
([decision 0045](../../../docs/decisions/0045-design-derivatives-of-the-field.md)).
`field.derivative(p)` rebuilds the blade at $p \pm h$ with the field's own stations, so
the topology is frozen; `richardson=True` adds $p \pm 2h$ and an error estimate. The
theory is [R13 · Sensitivities](../../../docs/r/R13_sensitivities.md); the mesh side is
R9.22 (node Jacobian) and R9.25 (Karhunen-Loeve fields).

![Richardson estimates over the step, the node velocity of the shell mesh, and the Karhunen-Loeve modes](figures/design_derivatives.png)

```bash
python examples/blade/30_design_derivatives/design_derivatives.py
```

The blade uses linear span laws, so the field is linear in the station values and the
Richardson estimates are in their asymptotic range. With the default
`span_interp="auto"`, `with_parameter` keeps each law's kind over a step (bug log BG-117, fixed).

## Checks

| # | Result | Equation | Value |
|---|---|---|---|
| 1 | `field.derivative(p).jet(s)` equals a central difference of blades rebuilt with `with_parameter` and cut at the field's stations | (R13.3), (R13.4) | area and $I_{xx}$ in `chord[1]` agree to $10^{-9}$ |
| 2 | Richardson estimates fall by four per halving in the asymptotic range | (R13.7) | $V_n$ of the suction cap in `twist[1]`: ratios 3.95, 4.08; $I_{xx}$ in `chord[1]`: 4.00, 4.00; jet area: not four (noise range, Section 3.6) |
| 3 | `jet_covariance` is $J \Sigma J^T$ | (R13.9) | relative difference $2\times10^{-17}$ |
| 4 | `node_position_jacobian` is the first-order part of `morph_mesh` | (R9.22) | residual 0.42 mm at 2 deg, 0.11 mm at 1 deg: order 2.00 |
| 5 | `shell_karhunen_loeve` keeps 95 % of the variance | (R9.25) | 15 modes, 95.1 % |

↑ [blade examples](../README.md)
