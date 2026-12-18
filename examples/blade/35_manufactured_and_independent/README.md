# 35 · Manufactured solutions and an independent integrator

The worked form of [V7 · Manufactured solutions, properties and independent tools](../../../docs/v/V7_manufactured_and_independent.md).
A **self-similar blade** (one aerofoil, a straight axis, no twist, every wall gauge
proportional to the chord, the chord linear in z) has a field known in closed form:
the section at z is the root section scaled by k(z) = c(z)/c(0) about the pitch axis.
The field, its jets and its derivatives must reproduce that to round-off, far below
the field's 1 mm fidelity tolerance, so any interpolation that is not exact for a
linear family would show. Then every solid region of three layouts is integrated
again here, from its rings, by Green's theorem in plain NumPy: code that shares
nothing with the kernel's integrators.

![Scaled sections, manufactured-solution errors against z, region integrals against a NumPy integrator, and the regions](figures/manufactured_and_independent.png)

```bash
python examples/blade/35_manufactured_and_independent/manufactured_and_independent.py
```

## Checks

| # | Result | Source | Value |
|---|---|---|---|
| 1 | Every run point is k X(t, 0); its span rate is k'/k X | `BladeField.point`, `SectionJet.rates` | 2.2e-16 m, 1.4e-16 over 15 sections |
| 2 | Area scales as k², centroid as k, second moments as k⁴ | `SectionJet.integrals` | relative 4.3e-15 at most |
| 3 | Moving the tip station along x is a rigid shear, dX/d `offset_x[1]` = z/L, area and moments unchanged | `field.derivative` | field 1.3e-12, jet (central difference at 1e-4) 2.9e-10: round-off over the step |
| 4 | Each region's area, centroid and second moments match a NumPy Green integrator of its rings (exterior minus holes); slivers under 1 mm² by area only | `SectionJet.regions` | area 9e-13 relative, centroid 1.1e-13 m, moments 3e-15 of the section's, for `2D-F-LC-0R`, `3D-F-LE-10R`, `5D-F-LE-0R`, twisted and not |

V7 also runs OpenCascade on the same regions and on the layered solid
(`tests/validation/`, the `cad` extra); this example needs no extra.

↑ [blade examples](../README.md)
