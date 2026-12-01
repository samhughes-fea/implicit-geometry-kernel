# 22 · Reference planforms

Figure V5.1 of the V manual: the loft of each public windIO reference blade (NREL
5 MW, IEA 3.4, 10, 15 and 22 MW) against the planform its file states. The blades
are loaded as in [08 reference blades](../08_reference_blades/), from the private
[reference-blades](https://github.com/samhughes-fea/reference-blades) catalogue; only
these summary figures and numbers are committed. The study is written up in
[V5 · Reference blades](../../../docs/v/V5_reference_blades.md).

![Lofted chord and twist of five reference blades through the knots of their windIO files](figures/reference_planforms.png)

```bash
REFERENCE_BLADES_DIR=../reference-blades python examples/blade/22_reference_planforms/reference_planforms.py
```

Without the catalogue the script prints a notice and exits 0, so CI stays green; the
checks run wherever the catalogue is checked out. About 2.5 minutes.

## Checks

| # | Result | Asserted | Largest error |
|---|---|---|---|
| 1 | The cut's chord and twist at every chord and twist knot of the file | $10^{-9}$ relative, $10^{-9}$ deg | $3\times10^{-11}$, $5\times10^{-10}$ deg |
| 2 | The placed outline's extent along the twisted chord line equals the chord | $10^{-9}$ of chord | $3\times10^{-16}$ |
| 3 | The largest lofted chord is the largest knot, at its span position: no overshoot (R3.11) | $10^{-12}$ relative | none |
| 4 | Blade length equals the span of the reference axis | printed | 61.5, 63.0, 96.755, 117.0, 137.8 m |
