# 23 · Trailing-edge shapes

Figure R6.2 of the R manual: the trailing edges a blade sweeps through, from a root
cylinder to a sharp aerofoil, with `trailing_edge="medial"` (decision 0030). Each
section names its shape (cylindrical, blunt or truncated) and its regime (closure or
bond), and its shell graph is checked against the exact solid. The derivations are in
[R6 · Mid-surfaces, cells and the thin-wall idealisation](../../../docs/r/R6_midsurfaces_cells.md),
Section 3.9.

![Six trailing edges with their closure, bond and truncation cut](figures/trailing_edge_shapes.png)

```bash
python examples/blade/23_trailing_edge_shapes/trailing_edge_shapes.py
```

## Checks

| # | Result | Equation | Largest error |
|---|---|---|---|
| 1 | Shape and regime of a root cylinder, a round trailing edge, a flatback, a 2 % and a 0.4 % face and a sharp aerofoil | (R6.23) | exact |
| 2 | Area and both second moments of the medial shell graph against the exact solid, skins 4 to 20 mm; the pinch beside it (up to +0.53 % edgewise on the 0.4 % face) | (R6.18)–(R6.22) | 0.09 % (the sharp aerofoil's sliver) |
| 3 | The sliver behind the truncation point against $t_{\min}^2/(4\tan\alpha)$; the shell against the solid without it | (R6.24) | 0.9 %; $8\times10^{-6}$ |
