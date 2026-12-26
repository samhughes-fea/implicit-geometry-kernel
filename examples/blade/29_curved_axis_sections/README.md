# 29 · Sections normal to a curved axis

Figure R11.2 of the R manual: a prebent blade probed on the plane of constant $z$,
`probe(field, s)`, and on the plane normal to its reference axis,
`probe(field, s, plane="normal")`
([decision 0024](../../../docs/decisions/0024-sections-normal-to-a-curved-axis.md),
[decision 0044](../../../docs/decisions/0044-span-position-is-s.md)). The span position
is the arc length $s$ along the axis. On the $z$ plane the prebend shows up as section
motion; on the normal plane it does not, and the section is the $z$ section shortened
by the axis slope. The theory is
[R11 · Blade field and section probe](../../../docs/r/R11_blade_field.md), Sections
3.7 to 3.11.

![The axis and both planes, the walls on each plane, and the area ratio along the span](figures/curved_axis_sections.png)

```bash
python examples/blade/29_curved_axis_sections/curved_axis_sections.py
```

## Checks

| # | Result | Equation | Largest error |
|---|---|---|---|
| 1 | $ds/dz = 1/\cos(\text{slope})$ and $z(s)$ inverts $s(z)$ (`reference_axis`) | decision 0044 | $3\times10^{-5}$ (finite difference); round-off |
| 2 | Every point of a normal probe lies in its plane; the plane's normal is the frame's $\mathbf{d}_3$ | (R11.8)–(R11.10) | $4\times10^{-16}$ m |
| 3 | Normal wall area $=$ $z$ wall area $\times\cos(\text{slope})$ at eight span positions | (R11.13) | under $10^{-4}$ |
| 4 | On a straight axis both probes are the same section | (R11.8) | 0 |

↑ [blade examples](../README.md)
