# 03 · Section property convergence

Figure V2.1 of the V manual: on the nine walls of a `2D-F` section the quadtree
area and second moments converge to the shoelace values of the hybrid backend as
$h^2$, and a refine band narrower than a wall misses that wall when only cell
corners are probed. The study is written up in
[V2 · Integration convergence](../../../docs/v/V2_integration_convergence.md); the
formulas are derived in
[R7 · Section properties by quadtree and shoelace integration](../../../docs/r/R7_section_properties.md).

![Quadtree area and second moment against shoelace as the leaf shrinks, and the effect of the probe setting](figures/section_convergence.png)

```bash
python examples/integration/03_section_convergence/section_convergence.py
```

## Checks

| # | Result | Equation | Asserted |
|---|---|---|---|
| 1 | Quadtree against hybrid on every wall as $h$ falls from 8 to 0.5 mm; observed order over the three finest leaves | (R7.13), (R7.14) | order in (1.5, 3); worst error below $2\times10^{-4}$ at 0.5 mm |
| 2 | The default quadtree spec, leaf $0.0015c$, against hybrid | (R7.14) | area below $2.5\times10^{-3}$, $I_{xx}$, $I_{yy}$ below $10^{-2}$ |
| 3 | Corner-only probes with a band of $4h$ stall once $4h$ is no wider than the 8 mm skin; full probes converge | R7, Section 3.7 | stalled error above $10^{-3}$, full below $10^{-4}$ |
