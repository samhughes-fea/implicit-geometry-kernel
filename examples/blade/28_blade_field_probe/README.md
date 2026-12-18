# 28 · The blade field and its probe

Figure R11.1 of the R manual: the blade as one field between stations
([decision 0041](../../../docs/decisions/0041-a-section-is-a-probe-of-one-blade-field.md)).
`BladeField(geo)` adds stations until every bay is within `Tolerances.fidelity` of the
builder; `probe(field, s)` reads the section at arc length `s` as a `SectionJet`, with
its runs, cells, thin-wall integrals and exact solid regions. The theory is
[R11 · Blade field and section probe](../../../docs/r/R11_blade_field.md); the calls are
in the [blade field guide](../../../docs/u/U7_packages/blade_field.md).

![A probed section, the bays of the refined field and the thin-wall error](figures/blade_field_probe.png)

```bash
python examples/blade/28_blade_field_probe/blade_field_probe.py
```

## Checks

| # | Result | Equation | Value |
|---|---|---|---|
| 1 | Refinement reaches the fidelity without hitting the station cap | (R11.4) | 3 defining stations, 7 added, largest midpoint gap 0.67 mm against 1 mm |
| 2 | A probe at a defining station is the builder; between stations it carries the bay's gap | (R11.1) | `gap_bound_m` 0 at $s$ = 2 m; 0.041 mm at $s$ = 1.37 m |
| 3 | Thin-wall integrals against the exact regions, skins 2, 4 and 8 mm | (R11.12), (R11.13) | skin only and with spar caps and webs: under $2\times10^{-4}$ (BG-116 fixed); on the mid-surface (`eccentric=False`) the capped section is linear in $t$, $I_{xx}$ +11 % at 4 mm |

↑ [blade examples](../README.md)
