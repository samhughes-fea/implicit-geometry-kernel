# V7 · Manufactured solutions, properties and independent tools

V1 checks each result against a closed form on the cases R derives. This document
adds three kinds of evidence for research use (API review G6): blades whose field is
known exactly, invariants that must hold for any valid blade, and the same quantity
computed by a tool that shares no code with the kernel.

## 1. Manufactured solutions

A **self-similar blade** has a field known in closed form: one aerofoil, the pitch
axis at one chord fraction, a straight axis, no twist, and every wall gauge
proportional to the chord, which is linear in $z$. The section at $z$ is the root
section scaled by $k(z) = c(z)/c(0)$ about the pitch axis, so

$$X(t, z) = k(z)\,X(t, 0), \qquad \partial_z X = \frac{k'(z)}{k(z)}\,X,$$

thin-wall area scales as $k^2$, the centroid as $k$, second moments as $k^4$, and
moving the tip station by $d$ along $x$ moves every point by $d\,z/L$.

| Product | Checked | Measured | Asserted |
|---|---|---|---|
| `BladeField.point` | $X(t,z) = k\,X(t,0)$ | $1.4\times10^{-16}$ m | $10^{-14}$ m |
| `SectionJet.rates()` | $\partial_z X$ above | $1.4\times10^{-16}$ | $10^{-14}$ |
| `SectionJet.integrals()` | area $k^2$, centroid $k$, $I$ $k^4$ | $10^{-15}$ relative | $10^{-13}$ |
| `FieldDerivative` (`offset_x[1]`, `offset_y[1]`) | $dX/dp = z/L$ on every point; area and moments unchanged | $10^{-13}$ (points), $1.7\times10^{-10}$ (jet: round-off over the $10^{-4}$ step) | $10^{-12}$, $10^{-9}$ |
| `BladeField.locate` | returns run, $t$, $z$, $n$ of $X + nN$ | $t$ $2\times10^{-11}$, $z$ $3\times10^{-13}$, $n$ $3\times10^{-17}$ | $10^{-9}$ (Newton), $10^{-12}$, $10^{-15}$ |

Any interpolation that is not exact for a linear family fails these, which the
fidelity tolerance (1 mm) of the field would hide.
Test: `tests/blade/test_manufactured_solutions.py`. Worked example: [blade/35](../../examples/blade/35_manufactured_and_independent/), which adds the regions against a NumPy integrator.

## 2. Properties of any valid blade

Hypothesis draws generic blades (five catalogue layouts, NACA root and tip
aerofoils, chord, taper, length, twist, pitch axis) and checks, at a field station
and between two:

- the solid regions tile: their union's area equals the sum of their areas;
- at a field station the probe's regions add to the builder's;
- every jet run's unit tangent points along increasing $t$;
- the ply-angle reference frame is orthonormal and right-handed ($10^{-12}$);
- `locate` returns the run, $t$, $z$ and offset of a built point;
- the geometry digest is the same for the same inputs and for a rebuilt blade.

The pull-request run is four derandomized blades; the long run (40 blades, with
the shell-mesh fuzzers) runs on a fixed seed in the `fuzz` workflow on `main` and
weekly. Test: `tests/test_blade_properties.py`.

## 3. Independent tools

**OpenCascade.** Each solid region of a section (`SectionCut.solid_regions`) is
built as an OpenCascade face from the same rings and integrated with `BRepGProp`.
Area, centroid and second moments about the centroid agree with the jet's regions
(`SectionJet.regions`) to round-off, for three layouts, twisted and untwisted. The
check found [BG-104](../d/D7_bug_log/blade.md#bg-104): zero-width spikes in the
region rings, which GEOS reads right and OpenCascade did not. Test:
`tests/validation/test_occ_section_regions.py` (needs the `cad` extra; runs in the
`fuzz` workflow).

The layered solid (`mesh.layered_solid_mesh`) is checked the same way in three
dimensions. Between two stations the solid of a region is, to its elements'
fidelity, the ruled solid through the region's two polygons. OpenCascade lofts that
solid from the kernel's region rings (`BRepOffsetAPI_ThruSections`, ruled) and
integrates its volume with `BRepGProp`; `LayeredSolidMesh.region_volumes` sums the
elements' own quadrature. On a tapered, twisted NACA 2418 blade with a box spar
(quadratic elements, 50 mm) every skin, cap, web and core region agrees to between
2e-6 and 2e-4 of its volume, with a pinched and with a medial trailing edge; the
trailing-edge bond, under a thousandth of the section, agrees to 0.3 %. The
difference is the regions' chord polylines against the mesh's curved edges
([R7](../r/R7_section_properties.md), equation R7.4), not the integrators. Test:
`tests/validation/test_occ_layered_solid.py` (same extra and workflow).

**Section tools on public blades.** PreComp, BECAS and VABS give stiffness, which
needs materials the kernel does not have. Their geometric parts (area and inertia
with unit modulus) on the public reference blades are the next comparison; it needs
the published blade files, so it runs with the V5 cases on the maintainer's machine.
