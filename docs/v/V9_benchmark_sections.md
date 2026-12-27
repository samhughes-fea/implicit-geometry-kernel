# V9 · Published benchmark sections

## 1. Purpose

V1 checks the kernel on sections chosen so that the answer is known in closed
form, and V5 on published blades against their own files. This document checks
it on the small canonical sections that papers on cross-sectional analysis use as
benchmarks: their geometry is published, so the kernel can build them from the
paper alone, and the geometric part of their published results is a reference
the kernel shares no code with. It is one step of the local verification and
validation of plan row LT2 (#482).

An isotropic, homogeneous section's axial and bending stiffnesses are its area
and second moments times one modulus: $EA = E\,A$, $EI_x = E\,I_{xx}$,
$EI_y = E\,I_{yy}$, and for a single closed cell $GJ = G\,J$ with $J$ geometric.
Dividing a published value by the paper's $E$ or $G$ gives a geometric reference.
A result that depends on a layup is not geometry
([SCOPE](../u/U0_introduction/scope.md)); it validates the section model built on
the kernel, not the kernel.

## 2. Cases

The case files (source, geometry, material and the published values, copied from
the papers) are in the data checkout, not in this repository
([decision 0010](../decisions/0010-no-private-data.md)).

| Case | Source | Geometry | Published reference | Used here |
|---|---|---|---|---|
| Isotropic NACA 0012 | Wang et al. (2014), Renewable Energy 64, Tables 6 to 8 | Chord 0.12 m, 0.675 mm wall; without webs, and with two 3 mm webs at 0.2c and 0.5c | ANSYS 3D finite elements; PreComp and CBCSA for context | $EA$, $EI_x$, $EI_y$; $GJ$ of the single cell |
| Thin-walled box | Werthen et al. (2024), Wind Energ. Sci. 9, Section 3.1 and Fig. 4a | 1000 by 500 mm on the mid-line, 4.416 mm walls; contour 3000 mm | Closed form of the rectangular tube; the published contour length | Area, $I_{xx}$, $I_{yy}$, contour |
| NACA 2412 with two webs | Werthen et al. (2024), Section 3.1 and Fig. 4b | Chord 1 m, webs at 30 % and 50 % of chord, 4.416 mm walls; contour 2250 mm | The published contour length | Cells, web places, contour |
| Two-cell rotor blade | Chandra and Chopra (1992), as quoted by Wang et al. (2014) | NACA 0012, chord 76.2 mm; web position not published in the source held | Measured $EI_x$ and $GJ$ of a composite layup | Not used: no geometric reference, and the geometry is incomplete |

Werthen et al. tabulate stiffness only for their composite cases (BECAS against
three thin-wall theories), so their results are the section model's benchmark;
here they give geometry and contour lengths.

## 3. Checks

All three cases are built through the public products a caller uses: a prismatic
`BladeGeometry` of one section, cut by `section_at` and probed by `probe` on its
`BladeField`. `SectionJet.regions()` gives the exact solid of each wall (R11.13),
`SectionJet.integrals()` the thin-wall integrals (R11.12, R7.24), and
`thin_wall_integrals` on the skin's closed mid-line the Bredt constant (R7.18).

### 3.1 Isotropic NACA 0012 (Wang et al. 2014)

| Product | Reference | Asserted | Reason for the bound |
|---|---|---|---|
| Wall regions: area, $I_{xx}$, $I_{yy}$, without and with webs | ANSYS $EA/E$, $EI_x/E$, $EI_y/E$ | $10^{-3}$ relative | The values are printed to five figures and the model's mesh is not given |
| Thin-wall integrals of the jet, same three | Same | $5\times10^{-3}$ | Thin-wall error: $O(t/h)$ in area where the trailing edge is as thin as the wall, $O((t/c)^2)$ in second moments (V8, Section 2) |
| Thin-wall integrals of the cut, no webs | The jet's | $10^{-12}$ | Without webs the cut's walls are the jet's strips; with webs the cut does not trim them (R7.24) |
| Bredt constant $4A_m^2/\oint ds/t$ of the skin mid-line | ANSYS $GJ/G$, $G = E/(2(1+\nu))$ | 3 % | Bredt-Batho theory; the paper's own thin-wall codes (PreComp, CBCSA) miss the same value by 3.1 % (its Table 7). Listed in V8 |

ANSYS is the reference because it models the wall's solid. The paper's two
thin-wall codes integrate the wall along the outer mould line and are 1.8 % ($EA$)
and 4.9 % ($EI_y$) above ANSYS without webs (its Table 7).

Two inputs the paper leaves open are fixed by the test, and both matter at the
asserted bound:

- **The trailing edge.** Table 6 gives "NACA0012". The test uses the published
  four-digit formula, whose trailing edge is open; a closed variant thins the aft
  wall and moves the area by more than $10^{-3}$.
- **The web plane.** The webs are "located at 0.2c and 0.5c" without saying which
  plane of the 3 mm web that is. The test reads the positions as the webs' leading
  faces. Read as mid-planes, both webs move 1.5 mm forward and the edgewise second
  moment changes by the parallel-axis term, of order 1 %, which the published
  values do not support. The case file records the ambiguity.

The two-web section has three cells; its torsion constant needs the multi-cell
shear-flow solution, which belongs to the section model.

### 3.2 Thin-walled box (Werthen et al. 2024)

| Product | Reference | Asserted |
|---|---|---|
| Mid-line dimensions read from Fig. 4a | The contour length of the text, $2(b + h) = 3000$ mm | $10^{-12}$ |
| `SectionGeometry` wall properties of the rectangle through `AirfoilSDF` | Closed form: $A = BH - b_i h_i$, $I_{xx} = (BH^3 - b_i h_i^3)/12$, $I_{yy} = (HB^3 - h_i b_i^3)/12$, with $B, H$ the outer and $b_i, h_i$ the inner sizes | $10^{-12}$ |
| The same rectangle as an `Airfoil` through `BladeGeometry`: walls inside the outline, contour length, regions against the closed form | Same | Expected to fail: an `Airfoil` cannot hold a flat leading face (V8) |

The second row is exact because the section is polygonal. The third found
[BG-160](../d/D7_bug_log/blade.md#bg-160): an `Airfoil` from points fitted one spline
through each surface and stopped it at a corner only at the trailing end, so the two
corners of the flat leading face bulged outward by about a tenth of the wall. The same
fault bowed out trailing-edge bases drawn as points on published root aerofoils. With
the fix the walls stay inside the rectangle, but the loft still cannot build the box
exactly: an `Airfoil` holds each surface as $y(x)$, and the leading face runs along $y$.
The test is marked `xfail` with `strict=True` for that reason; a section with a face
along $y$ is given to `SectionSpec` through `AirfoilSDF`, as the second row does.

### 3.3 NACA 2412 with two webs (Werthen et al. 2024)

| Product | Reference | Asserted | Reason for the bound |
|---|---|---|---|
| The cut | Two webs, three cells | Exact | |
| Web places | 0.3 and 0.5 of chord, as published | $10^{-9}$ of chord | |
| Total mid-line length, skin and webs | 225 elements "of 10 mm length" | 1 % | The paper gives the length only as an element count and does not say whether the contour is the outer mould line or the mid-line |

## 4. How it runs

`tests/validation/test_benchmark_sections.py` reads the case files from the data
checkout (`PRIVATE_DATA_DIR`, or a git-ignored `private_data/`) and skips every
test without one, so these checks run on a maintainer's machine, not in CI. Only
the published values and the asserted bounds are recorded here; numbers computed
from the case files are not committed.

## 5. What is not checked

- **Results that depend on a layup.** All of Werthen et al.'s tables and the
  Chandra and Chopra measurements: the section model's benchmarks.
- **Multi-cell torsion.** The kernel gives the cells and their walls; the shear-flow
  solution is downstream.
- **Mass per length.** The published masses are $\rho A$ and add nothing to the area
  check.

## References

- Wang, L., Liu, X., Guo, L., Renevier, N., Stables, M. (2014). A mathematical model
  for calculating cross-sectional properties of modern wind turbine composite
  blades. *Renewable Energy* 64, 52 to 60. doi:10.1016/j.renene.2013.10.046
- Werthen, E., Hardt, D., Balzani, C., Hühne, C. (2024). Comparison of different
  cross-sectional approaches for the structural design and optimization of
  composite wind turbine blades based on beam models. *Wind Energy Science* 9,
  1465 to 1481. doi:10.5194/wes-9-1465-2024
- Chandra, R., Chopra, I. (1992). Structural behavior of two-cell composite rotor
  blades with elastic couplings. *AIAA Journal* 30(12), 2914 to 2921.
