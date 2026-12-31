# 22 · Published planforms

The loft of each published windIO blade (NREL
5 MW, IEA 3.4, 10, 15 and 22 MW) against the planform its file states. The blades
are read by `BladeGeometry.from_windio` (decision 0027), from a private data checkout, so
neither the figure nor the errors it prints are committed
([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)). The study is written up in
[V5 · Published blades](../../../docs/v/V5_published_blades.md).

```bash
PRIVATE_DATA_DIR=/path/to/checkout python examples/blade/22_published_planforms/published_planforms.py
```

Without the catalogue the script prints a notice and exits 0, so CI stays green; the
checks run wherever the catalogue is checked out. About 2.5 minutes.

It draws `figures/published_planforms.png` (git-ignored): the lofted chord and twist through
the knots of the files.

## Checks

| # | Result | Asserted |
|---|---|---|
| 1 | The cut's chord and twist at every chord and twist knot of the file | $10^{-9}$ relative, $10^{-9}$ deg |
| 2 | The placed outline's extent along the twisted chord line equals the chord | $10^{-9}$ of chord |
| 3 | The largest lofted chord is the largest knot, at its span position: no overshoot (R3.11) | $10^{-12}$ relative |
| 4 | Blade length equals the span of the reference axis | printed |
