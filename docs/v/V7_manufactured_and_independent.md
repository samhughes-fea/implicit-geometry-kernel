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

**Gmsh.** `mesh.gmsh.section_solid_mesh` and `mesh.gmsh.span_solid_mesh` (extra `[mesh]`,
[decision 0032](../decisions/0032-solid-geometry-for-benchmarks.md)) mesh the same solid
regions with OpenCascade and Gmsh. They share the regions with the kernel's own solid
meshers and nothing else, so they check what region areas cannot: that the elements of
two regions are joined. The measure for that is the Saint-Venant torsion constant of the
section taken as one material, $J = \int (x^2 + y^2)\,dA - \int |\nabla\omega|^2\,dA$,
with the warping function $\omega$ solved on the mesh. A slit or an overlap changes it.
On the walls alone the section is a thin multi-cell tube and $J$ is most sensitive.

The blade is the tapered, twisted NACA 2418 blade above at $z = 2$ m (chord 1.07 m,
skin 3 mm, caps 8 mm, webs 2 mm), layouts `2D-F-LC-0R` and `3D-F-LC-0R`, both trailing
edges. The kernel's mesh is quadratic with 20 mm elements and one row per layer; Gmsh's
is quadratic with 2 mm edges in the walls. Kernel over Gmsh, less 1:

| Quantity | Walls and cores | Walls only |
|---|---|---|
| Area | $6.5\times10^{-5}$ | $6\times10^{-6}$ |
| $I_{xx}$, $I_{yy}$ | $1.4\times10^{-4}$, $1.0\times10^{-4}$ | $1.0\times10^{-4}$, $3\times10^{-5}$ |
| Torsion constant | $1.6\times10^{-4}$ | $2.1\times10^{-3}$ |
| Elements, kernel and Gmsh | 630 and 12,500 to 14,600 | 200 to 230 and 9,600 to 11,500 |
| Least scaled corner Jacobian, kernel and Gmsh | 0.24 and 0.001 to 0.07 | the same |

Each cell is the worst of the four blades. The differences in area and second moments are
the kernel's curved edges against the regions' chords (R7.4). The walls-only torsion
constant is the kernel's coarse mesh: with four rows per layer and 10.7 mm elements the
difference is $9\times10^{-4}$, and Gmsh's own value moves by $1\times10^{-4}$ from 2 mm
to 0.5 mm edges.

Over a bay of 0.25 m, `layered_solid_mesh` (50 mm, quadratic) agrees with Gmsh's
tetrahedra to $5.8\times10^{-5}$ in volume and to $1.8\times10^{-4}$ in every region but
the trailing-edge bond (0.24 %, as in the section). Unlike the OpenCascade check, this
covers every region, whatever the vertex counts of its polygons at the two stations.

The section comparison was also run once over the 80 catalogue layouts with `LC` and
`LE` webs and no ribs (medial trailing edge, 4 mm Gmsh edges in the walls). Area is within
$7\times10^{-5}$, second moments within $1.4\times10^{-4}$ and torsion within
$2\times10^{-4}$ on all of them, and every region but the bond within $10^{-3}$, except for
one web on two layouts. The benchmark found three defects in `section_solid_mesh`:

- [BG-155](../d/D7_bug_log/blade.md#bg-155), fixed: a slit between a web and the end of a
  cap thicker than the element size, which took 0.9 % off the torsion constant of a
  section with 20 mm caps. The difference is now $1.6\times10^{-4}$.
- [BG-156](../d/D7_bug_log/blade.md#bg-156), fixed: two folded triangles at a pinched
  trailing edge below 6 mm elements.
- [BG-157](../d/D7_bug_log/blade.md#bg-157), open: the end of a web counted as cap on
  `4C-F-LE-0R` and `4D-F-LE-0R`.

`span_solid_mesh` needs the regions to meet in the same way at every station and raises
where they do not. Of the 40 `LC` layouts with either trailing edge, 65 of the 80 cases
mesh between 2.0 and 2.25 m. The others are the layouts without spar caps with a medial
trailing edge, where a 0.5 mm² sliver of skin beside the bond is a part of its own at one
station only, and `4C-F-LC-0R` and `5C-CN-LC-0R`, where a cap edge passes a web between
the two.

Test: `tests/validation/test_gmsh_solid_meshes.py` (`fuzz` workflow). The table is
`python scripts/bench_solid_mesh.py --span`.

**WISDEM.** The windIO reader is compared with WISDEM 4.3.0's on a made-up blade: chord, twist, pitch axis,
reference axis, each layer's thickness, the span it covers and its two edges round the section. This is code
to code: neither is a measurement. The blade has the cases where readers go wrong (tapers to zero, a web
that starts late, a blunt trailing edge, a panel open at one row only, a panel whose edges meet between two
rows). WISDEM's values are stored with the script that wrote them (`tests/data/windio_made_up`), so WISDEM is
not needed to run the check.

- *Where.* At the rows of the file's own tables. Between them windIO gives no rule, and WISDEM's PCHIP and
  the kernel's straight lines differ by design.
- *Tolerances.* $10^{-11}$ on values that both codes copy from a table. $2\times10^{-3}$ of the arc on a
  layer's edges: the kernel keeps them on the skin's mid-line, and the outline's nearest point to it can be
  a little off where the skin is thick and the outline turns.
- *Left out.* The webs' positions. WISDEM works them out from the web's plane and leaves the twist out,
  where windIO gives that plane in the root's frame, so the two differ and the kernel follows the file.
  Webs placed by their planes (`anchor_source="planes"`) are checked against closed forms instead ([V1, Section
  3.3](V1_analytic_checks.md#33-r3--planform-and-span-laws)).
- *No second reader.* Span positions given twice: WISDEM refuses them, so the test compares the kernel
  with the file. Both readers refuse a missing value.

The comparison found [BG-284](../d/D7_bug_log/blade.md#bg-284) and
[BG-286](../d/D7_bug_log/blade.md#bg-286), fixed, and [BG-289](../d/D7_bug_log/blade.md#bg-289), open: at the tip
a strip that has grown past the cap lacks the part beyond it, which a strict expected failure holds. Test:
`tests/validation/test_windio_against_wisdem.py`.

**Section tools on public blades.** PreComp, BECAS and VABS give stiffness, which
needs materials the kernel does not have. Their geometric parts (area and inertia
with unit modulus) on the public reference blades are the next comparison; it needs
the published blade files, so it runs with the V5 cases on the maintainer's machine.
