# V1 · Analytic checks

## 1. Purpose

Every result that the [R manual](../r/index.md) derives is evaluated here against a
closed form, an exact identity or an independent computation. This document is the
register of those checks: for each numbered result, what it is checked against, the
largest error measured, the bound that CI asserts, and where the check lives.

R documents link to the section here that checks them (Section 7 of each R
document), and each section here links back to the R document.

## 2. How the checks run

Each R document has one checks example under `examples/`. The script computes every
check, prints the measured error, asserts a bound and draws the R document's figure.
The `examples` job of [tests.yml](../../.github/workflows/tests.yml) runs every
example script on every pull request and on `main`
(`python scripts/run_examples.py`), so a failed assertion fails CI. Checks that need
many cases, or random ones, are unit tests in the `pytest` job.

The columns of the tables below are:

- **Measured.** The largest error printed by the script on `main` at 914ca3d
  (2026-12-01), or "exact" where the check is an equality.
- **Asserted.** The bound in the script's `assert`. A bound is looser than the
  measured value so that round-off on another platform does not fail CI; the
  measured value is what the code achieves.
- **Where.** The example and check number, or the test.

Errors are absolute and in metres unless stated. "Of $c$" is relative to chord;
"relative" is relative to the exact value.

## 3. Checks by R document

### 3.1 R1 · Coordinate frames and twist

[R1](../r/R1_frames.md). Examples: [frames 01](../../examples/frames/01_frames_and_twist/README.md),
[frames 02](../../examples/frames/02_frame_triad/README.md).

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R1.1)–(R1.7) | Aerofoil → S → B → aerofoil returns every point, twist −90° to 90° | $6.7\times10^{-16}$ m | $10^{-12}$ m | frames 01, check 1 |
| (R1.10) | $\mathbf{P}\mathbf{Q}(\theta)\mathbf{P}=\mathbf{Q}(-\theta)$ | exact | $10^{-15}$ | frames 02, check 1 |
| (R1.12) | Twisted cut equals the rotated untwisted cut; positive $\tau$ is nose up | $6.7\times10^{-16}$ m; $5.6\times10^{-16}$ in direction | $10^{-6}c$; $10^{-6}$ | frames 02, check 2; frames 01, check 3 |
| (R1.14) | Force transforms: round trip and magnitude | exact | test | `tests/frames/unit/test_coordinate_force_transforms.py` |
| (R1.16) | Moments from rotated points equal the transform at eight twists (CF-004) | round-off | $10^{-12}$ | `tests/frames/unit/test_moments_rotate_with_points.py` |
| (R1.15), (R1.27)–(R1.29) | Moments by the right-handed cross product in B and in $(x, y, z)$ differ by $-\mathbf{P}_3$; twist is $-\theta$ about $Z_B$, $+\theta$ about $z$ (CF-005) | round-off | $10^{-12}$ | `tests/frames/unit/test_swapped_to_B.py` |
| (R1.19)–(R1.22) | Second-moment transform against integration of the rotated outline | $1.0\times10^{-15}$ of $I_{xx}+I_{yy}$ | $10^{-10}$ | frames 01, check 2; `tests/frames/unit/test_second_moments_rotate_with_points.py` |
| (R1.19)–(R1.22) | Invariants $I_{xx}+I_{yy}$ and $I_{xx}I_{yy}-I_{xy}^2$ | $9.9\times10^{-16}$ relative | $10^{-12}$ | frames 02, check 4 |
| (R1.24) | Parallel-axis residual | $2\times10^{-16}$ of $I_{xx}+I_{yy}$ | $10^{-12}$ | frames 02, check 3 |
| (R1.30)–(R1.33) | Vectors, pseudo-vectors, tensors and Voigt columns round-trip through all 49 frame pairs; cross products and tensor action commute with every map; S agrees with (R1.4), (R1.16), (R1.19)–(R1.21); `xyz` to B agrees with (R1.27), (R1.28); the Darboux vector reads in B as $-\mathbf{P}_3\kappa_i\mathbf{d}_i$ | round-off | $10^{-12}$ | `tests/canonical/test_typed_tensors.py` |

### 3.2 R2 · Aerofoil parametrisation and families

[R2](../r/R2_aerofoils.md). Example: [blade 17](../../examples/blade/17_aerofoil_construction/README.md).

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R2.6) | Closed-TE coefficient $-(a_0+a_1+a_2+a_3) = -0.1036$; open TE $2h(1) = 0.021\,t$ | $<5\times10^{-5}$ | $5\times10^{-5}$ | blade 17, check 1 |
| (R2.7), (R2.8) | NACA 2412: maximum camber 0.02 at $x = 0.4$, `max_thickness` 0.12 | 0.02000 at 0.403; 0.12001 | $2\times10^{-5}$, $5\times10^{-3}$ in $x$; $5\times10^{-5}$ | blade 17, check 2 |
| (R2.9) | Surfaces are the mean line offset by $h$ along its normal | $1.1\times10^{-16}$ | $10^{-12}$ | blade 17, check 3 |
| (R2.16) | `Airfoil.cst` against (R2.16); TE gap; equal weights symmetric | $1.5\times10^{-5}$ of $c$; exact; exact | $2\times10^{-4}$; $10^{-12}$; $10^{-12}$ | blade 17, check 4 |
| (R2.12) | Join $r$ against Abbott and von Doenhoff's table | $3\times10^{-4}$ | $5\times10^{-4}$ | blade 17, check 5 |
| (R2.11), (R2.13) | 5-digit mean lines, $P = 1$ to 5 and three design lifts; NACA 23012 peak 0.0184 at 0.15; reflexed line; 6-series camber independent of $t$ | $10^{-15}$ | test | `tests/test_naca_mean_lines.py`; blade 17, check 5 ($2\times10^{-4}$) |
| (R2.20), (R2.21) | Scaled $t/c$; flatback gap; symmetric CST | $10^{-3}$ relative | test | `tests/test_airfoil_families.py` |
| (R2.23) | `"uniform"` reproduces the old points exactly; cosine stations; NACA 2418 outline area at 161 points against 20 001 | exact; $6.4\times10^{-5}$ against $4.5\times10^{-4}$ uniform | cosine below 0.2 of uniform | `tests/blade/test_airfoil_spacing.py` |
| R2, Section 4 | Selig and Lednicer files read back to the section written | exact | test | `tests/test_airfoil_families.py` |

### 3.3 R3 · Planform and span laws

[R3](../r/R3_span_laws.md). Example: [blade 18](../../examples/blade/18_pchip_span_laws/README.md).

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R3.4)–(R3.9) | `PchipLaw` against SciPy's `PchipInterpolator`, value and slope, 300 random knot sets | $7.5\times10^{-14}$ | $10^{-10}$ | blade 18, check 1 |
| (R3.10) | Collinear, unequally spaced knots stay on the line | $1.7\times10^{-16}$ | $10^{-15}$ | blade 18, check 2 |
| (R3.8), (R3.11) | 300 monotone knot sets with plateaus: slope ratio, decrease, bay overshoot | 2.86; $1.8\times10^{-15}$; $8.9\times10^{-16}$ | 3; $10^{-12}$; $10^{-12}$ | blade 18, check 3 |
| (R3.6) | Slope continuous at every knot | $8.6\times10^{-10}\ \mathrm{m^{-1}}$ | $10^{-7}$ | blade 18, check 4 |
| (R3.12), (R3.13) | Leave-one-out error at a smooth maximum equals $\tfrac12\kappa h^2$, 21–81 stations; 41 refused, 61 accepted | 1.5 % | 2 % | blade 18, check 5 |
| (R3.15)–(R3.18) | Morph weight $s = w$; rescale $\lambda \ge 1$; peak $t/c$; TE gap follows each rule's weight | exact; 1.000001; $2.8\times10^{-17}$; $8.7\times10^{-17}$ | $10^{-15}$; $\ge 1$; $10^{-12}$; $10^{-12}$ | blade 18, check 6 |
| Section 3.8 | `auto`, `pchip` and `linear` choices; refusals | exact | test | `tests/test_pchip_span_laws.py` |
| (R3.20) | PCHIP morph: stations exact; slope jump at a station under $10^{-3}$ (bay rules over 10 times larger); analytic $\partial_z y$ against central differences; no overshoot of neighbouring stations; two stations equal the linear blend; sparse $t/c$ refused | exact; $5.4\times10^{-5}$; $< 10^{-6}$; 0 | equality; $10^{-3}$; $10^{-6}$; $10^{-12}$ | `tests/test_pchip_airfoil_morph.py` |
| (R3.18) | A blunt TE gap survives the loft; vectorised morph equals the scalar one | exact | test | `tests/test_loft.py::test_interpolate_preserves_blunt_te_gap`, `tests/test_naca_mean_lines.py` |
| (R3.23)–(R3.25) | Equations: planes at three angles through a swept tube, turned and not, against the closed form for a circle. The bound is the $1.3\times10^{-5}$ of the outline to which rows are added, plus the sagitta of the tube's 720 sides | $6.8\times10^{-6}$ of the outline | $1.5\times10^{-5}$ | `tests/blade/test_windio_by_planes.py` |
| Section 3.11 | Equations: a cap on the tube, its middle on the plane and its width the file's. The bound is the one to which rows are added, once for the middle and at both ends for the width | $9.9\times10^{-8}$ (middle); $1.1\times10^{-7}$ (width), of the outline | $10^{-5}$; $2\times10^{-5}$ | the same file |
| Section 3.11 | Equations: both feet of each web of a made-up blade as read, between the rows too, put back in the root's frame by hand, against the plane | $6.3\times10^{-6}$ of the outline | $1.3\times10^{-5}$ | the same file |
| Section 3.11 | Equations: the caps' layers of the made-up blade, on the wall's mid-line, are the file's width less half the gauge times the angle the wall turns through | $3.5\times10^{-7}$ of the outline | $2.6\times10^{-5}$ | the same file |
| Section 3.11 | Numerics: arcs in the file counted from the other trailing edge change nothing; by default the planes change nothing | exact | equality | the same file |

### 3.4 R4 · Signed distance fields and constructive solid geometry

[R4](../r/R4_sdf_csg.md). Example: [sdf 03](../../examples/sdf/03_distance_and_csg/README.md).
The reference distance is to a boundary sampled at $4\times10^5$ points, so the
measured error of an exact field is the sampling spacing.

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R4.3)–(R4.9) | Circle, box, rounded box, oriented box, capsule, star polygon against the sampled distance; half-plane exact | $4.6\times10^{-6}$ (box); 0 (half-plane) | $10^{-5}$; $10^{-15}$ | sdf 03, check 1 |
| (R4.10) | Ellipse against the sampled distance (SD-001) | $1.2\times10^{-7}$ | $10^{-5}$ | sdf 03, check 1; `tests/sdf/test_sd_fixes.py` |
| (R4.11)–(R4.13) | Union, intersection, difference of a disk and a box: exact side; on the bound side $\lvert\phi\rvert/\lvert d\rvert \le 1$ and signs agree | $2.8\times10^{-6}$; ratio 1.000000 | $10^{-5}$; $1 + 10^{-5}$ | sdf 03, check 2 |
| (R4.14) | A min/max/offset tree is 1-Lipschitz, $2\times10^4$ random pairs | ratio 1.000000 | $1 + 10^{-12}$ | sdf 03, check 2 |
| (R4.15)–(R4.17) | Dilation, erosion and shell of an L-shaped polygon against independent level sets | $3.0\times10^{-7}$; shell exact | $10^{-5}$; $10^{-15}$ | sdf 03, check 3 |
| (R4.19)–(R4.21) | Smooth union: equals min beyond the band, $k/4$ below at $a = b$, slope continuous, 1-Lipschitz | 0; exact; $5\times10^{-5}$; 1.000000 | $10^{-15}$; $10^{-12}$; $10^{-4}$; $1+10^{-12}$ | sdf 03, check 4 |
| (R4.22), (R4.23) | Rotate-then-translate equals the oriented box; uniform scaling; anisotropic scaling 1-Lipschitz with correct sign | 0; 0; 0.9998 | $10^{-15}$; $10^{-15}$; $1+10^{-12}$ | sdf 03, check 5 |
| (R4.27), (R4.28) | One projection step lands on a circle; circle–line crossing converges quadratically | $4\times10^{-10}$; $1.1\times10^{-16}$ in 3 steps | $10^{-9}$; $10^{-12}$ | sdf 03, check 6 |
| (R4.32)–(R4.34) | Circle of 60 points: curvature against $-1/R$; distance and Hessian against $\lvert\mathbf{p}\rvert - R$; Hessian against central differences of the analytic gradient; inserted chord points leave the curve unchanged; dense curve passes and sparse fails (R4.34); circle–line meeting point | $9.2\times10^{-4}$ rel; $1.5\times10^{-7}$ m, $7.7\times10^{-4}$ rel; $3\times10^{-10}$; $10^{-12}$; pass, fail; $10^{-12}$ | $2\times10^{-3}$ rel; $10^{-5}$ m, $5\times10^{-3}$ rel; $10^{-6}$; $10^{-12}$; pass, fail; $10^{-12}$ | `tests/sdf/test_smooth_curve.py` |
| (R4.29)–(R4.31) | Offset box contains its region (SD-002); two circles 0.05 apart give two loops (SD-003); one circle one loop on $\phi = 0$ | contained; 2; $3.2\times10^{-14}$ | contained; 2; $10^{-8}$ | sdf 03, check 7; `tests/sdf/test_sd_fixes.py` |
| R4 Limit 10 | Zero-set records of 13 trees (a dilation of a face-sharing union among them): every zero on a grid has points of both signs within 0.03 | none off the boundary | none | `tests/sdf/test_zero_set_record.py` |
| R4 Limit 10 | The four cases: face-sharing union ($\phi = 0$ on the face), its erosion by 0.1 ($\phi = +0.1$ where the eroded box has $-0.4$), dilation of an empty intersection by its minimum (a zero set of one point), a swallowed difference (a ring of minima at 0.25); each record says `"superset"` | exact | $10^{-12}$ | `tests/sdf/test_zero_set_record.py` |
| (R4.35) | Label margins of 9 trees (union, intersection, three-way union, `MaxNode`, two priority unions, a difference, an offset, a trim), 1,500 random points each: the id is the same on rings at 0.3 and 0.99 of $\mu/2$; between two boxes side by side $\mu = 2\,\mathrm{dist}$ to the switch line; priority margins against hand values | no id change; $10^{-16}$ | none; $10^{-14}$ | `tests/sdf/test_label_margin.py` |
| (R4.35) | `margin_gradient` equals the sample's margin exactly and a forward difference ($h = 10^{-7}$) away from kinks, 9 trees, 2,000 points each; `label_ties` names the rival in a priority union | $<10^{-5}$ | $10^{-5}$ | `tests/sdf/test_label_margin.py` |
| (R4.36) | `label_rates`: a disc growing inside a disc ($2\pi r$, second order: $1.3\times10^{-4}$ to $8\times10^{-6}$ from 100 to 400 cells); two boxes with a moving shared face (area $\pm 1$, moments $p$, $p^2$, $1/12$); a fixed field; a tree with no declared gradient | $7\times10^{-4}$ at 800 cells for the boxes | $5\times10^{-3}$ | `tests/sdf/test_label_rates.py` |
| (R4.36) | Region rates of a section's material field against central differences of the boundary method's polygons, label by label, in cap and web thickness | $6\times10^{-4}$ m²/m of 0.35 | $10^{-3}$ | `tests/canonical/test_section_regions.py` |
| (R4.35), 0042 | The pairs of members whose labels tie in the `2D-F-LC-0R` material field (grid $10^{-3}$, tolerance $10^{-3}$) are exactly the 21 pairs of regions that share an edge in the boundary method, untwisted and at 15° | equal sets | equality | `tests/canonical/test_section_regions.py` |
| R4 Limit 10 | Readers: an erosion of the face-sharing union (offset, shell, slab) is found and refused by `require_zero_set`, the Newton solves, the zero loops and the area method; a dilation, a union of boxes apart, one exact box and a declared base pass; the zero loops report a superset and a stalled projection as events | exact | raises / events | `tests/sdf/test_zero_set_readers.py` |
| (R4.24) | Ids of union, intersection, priority union and tags | exact | test | `tests/sdf/test_field_meta.py` |
| (R4.25) | Lofted polygon field against the station polygon; Newton on the lofted field | exact | test | `tests/sdf/test_lofted_solve.py` |
| (R4.9) | Primitive values, signs and polygon winding | exact | test | `tests/section/test_primitives.py` |

### 3.5 R5 · Section layout

[R5](../r/R5_section_layout.md). Examples: [section 04](../../examples/section/04_layout_construction/README.md),
[section 01](../../examples/section/01_layout_catalogue/README.md).

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R5.1), (R5.2) | 40 cores and 120 keys equal the set built from the rules; six malformed keys refused | exact | equality | section 04, check 1 |
| (R5.3) | Step-down ladders from 5A, 5B, 5C, 5D; cap run-out keeps webs, anchoring and ribs | exact | equality | section 04, check 2 |
| (R5.4) | Default web stations for one to five webs | exact | $10^{-8}$ | section 04, check 3 |
| (R5.5), (R5.7), (R5.9) | Skin, cap and web fields along exact normals against their slab and strip formulas; web feet on $\phi_I = 0$ | $6.2\times10^{-17}$; $3.5\times10^{-18}$ | $10^{-12}$; $10^{-6}$ | section 04, check 4 |
| (R5.7), (R5.9), web on a cap | A web inside a band, at its edge and as wide as it: polygons, fields on a quadtree and the blade section's regions give one cap and one web area; a cap that goes on keeps its area when the web is thinner | $4.3\times10^{-3}$ (quadtree) | $5\times10^{-3}$; $2\times10^{-3}$ (regions); $10^{-12}$ (whole cap) | `tests/section/test_web_on_cap.py` |
| (R5.11) | Flapwise axis at the twist from the chord normal, $-10°$ to $30°$ | $3.1\times10^{-16}$ rad | $10^{-9}$ rad | section 04, check 5 |
| (R5.13)–(R5.15) | Bands of families D, C and B equal the rule | exact | $10^{-9}$ m | section 04, check 6 |
| (R5.16)–(R5.18) | LC, LE and PA web stations on a tapered planform; PA lattice | $2.2\times10^{-16}$ | $10^{-12}$ | section 04, check 7 |
| (R5.2), all walls | Webs, caps and cells of all 40 cores; cells tile the skin mid-surface | exact | equality | section 01 |
| (R5.1)–(R5.3) | Registry, step-down and run-out | exact | test | `tests/catalogue/test_registry.py`, `tests/section/test_layout_step_down_cascade.py` |

### 3.6 R6 · Mid-surfaces, cells and the thin-wall idealisation

[R6](../r/R6_midsurfaces_cells.md). Example: [section 05](../../examples/section/05_midsurfaces_cells/README.md).

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R6.1) | Depths of the four reference faces | exact | equality | section 05, check 1 |
| (R6.2) | Skin mid ring at $t/2$ from the outer mould line; no reflex vertex | $8\times10^{-17}$ | $10^{-12}$ | section 05, check 2 |
| (R6.3)–(R6.6) | $L(d)$ and $A(d)$ for $d \le d^*$; band identity for $t \le d^*$ | 0; $7\times10^{-15}$; $1.1\times10^{-12}$ | $10^{-12}$; $10^{-12}$; $10^{-10}$ | section 05, check 3 |
| (R6.7) | Trailing-edge retreat $d/\sin(\beta/2)$ | $<10^{-9}$ relative | $10^{-9}$ | section 05, check 4 |
| (R6.9), (R6.10) | Circle with the $t^3$ term exact; aerofoil thin-wall error slope | exact; slope 2.01 | $10^{-14}$; slope in (1.9, 2.1) | section 05, check 5 |
| (R6.11), (R6.12) | Cap mid at $t_s + h/2$; cap runs carry $t_s$ and $e = h/2$ | $4\times10^{-17}$ | $10^{-9}$ | section 05, check 6; `tests/test_shell_graph.py` |
| (R6.13), (R6.14) | Web feet on the mid ring; reach past the inner skin $t_s/(2\cos\gamma)$, $\gamma$ to 22° | $6\times10^{-17}$; $9.6\times10^{-4}$ relative | $10^{-9}$; $10^{-3}$ | section 05, check 7; `tests/section/test_junction_primitives_web_foot.py`, `tests/section/test_web_foot_axis_snap.py` |
| (R6.15)–(R6.17) | $V$, $E$ and $n+1$ cells for $n = 0$ to 5; cell areas sum to the ring; webs bound two cells, skin arcs one | $2\times10^{-14}$ | $10^{-12}$ | section 05, check 8; section 01 (all 40 cores) |
| (R6.18)–(R6.21) | Symmetric wedges, half-angle 3° to 25°, stacks 2 and 10 mm: meeting point $T/\sin\alpha$ ahead of the point and $D = 2T/\cos\alpha$; flatback face height; aft quarter of a circle ($D\sin 45°$, $\pi D/4$); margin monotone and one sign change as a flatback closes | $<10^{-9}$; $10^{-9}$ relative; $2\times10^{-3}$ | $10^{-9}$; $10^{-9}$; $2\times10^{-3}$ | `tests/test_trailing_edge_measures.py` |
| (R6.18)–(R6.22), medial shell graph | Root cylinder, round trailing edge, 7 % flatback, 2 % and 0.4 % faces, sharp NACA 2418, skins 4, 10 and 20 mm on a 2 m chord: area and both second moments of the thin walls against the exact solid (OML minus its inward offset) | $8.6\times10^{-4}$ relative (the sharp OML at 4 mm, which is the sliver below) | $10^{-3}$ | blade 23, check 2; `tests/blade/test_trailing_edge_v_check.py` |
| (R6.23) | The six sections above report cylindrical, blunt, truncated (four), with closure or bond; a sharp OML at $t_{\text{ply}} = 0$ reports a point | exact | equality | blade 23, check 1; `tests/blade/test_trailing_edge_v_check.py` |
| (R6.24) | Sliver behind the truncation point of a NACA 2418 at $t_{\text{ply}}$ 0.5, 1 and 2 mm against $t_{\min}^2/(4\tan\alpha)$; the shell against the solid without the sliver | 0.9 %; $8\times10^{-6}$ relative | 2 %; $10^{-4}$ | blade 23, check 3; `tests/blade/test_trailing_edge_v_check.py` |

### 3.7 R7 · Section properties

[R7](../r/R7_section_properties.md). Example: [integration 02](../../examples/integration/02_property_quadrature/README.md).
Convergence on a real section is in [V2](V2_integration_convergence.md).

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R7.1)–(R7.5) | Rectangle off the origin against closed forms; triangle against (R7.2) | $2\times10^{-16}$ | $10^{-15}$ | integration 02, check 1 |
| (R7.6) | A hole subtracts; two disjoint squares add about the origin | exact | $10^{-14}$; $10^{-13}$ | integration 02, check 2; `tests/integration/test_area_2d_quadtree.py` |
| (R7.7) | S′ moments equal the moments of the polygon moved to its centroid | $6\times10^{-17}$ | $10^{-15}$ | integration 02, check 3 |
| (R7.8) | Inscribed $N$-gon area exact; deficit ratio per doubling | exact; 16.00 | $10^{-15}$; (15.9, 16.1) | integration 02, check 4 |
| (R7.9) | Area, first, second and product moments of a leaf; $I_{xy}$ of an off-axis circle (IN-001) | exact; $1.5\times10^{-16}$ | $10^{-15}$; $10^{-3}I_{xx}$ | integration 02, checks 5 and 7; `tests/integration/test_quadtree_quadrature.py` |
| (R7.10) | Straight boundaries with one, two and three inside corners | $6\times10^{-17}$ | $10^{-15}$ | integration 02, check 6 |
| (R7.12), (R7.13) | Every cut leaf at $h$; area and $I_{xx}$ converge as $h^2$ on a circle | slope 2.02 | slope above 1.8; error below $10^{-4}$ | integration 02, check 7 |
| (R7.23) | Circle off-centre at $h$ = 0.04 to 0.005: area, $I_{xx}$ and centroid with $q$ = 2, 3, 4, orders $2q$; ellipse field that is not a distance (its own $L$); annulus (a hole); a boundary through an edge between two outside corners | $q=2$: $7\times10^{-9}$ at $h = 0.01$; $q = 4$: $10^{-14}$ | slope above $2q - 0.5$; $10^{-12}$ | `tests/integration/test_saye_cut_leaves.py` |
| (R7.14) | Hybrid against quadtree on the walls of a 2D-F section | $1.2\times10^{-3}$ relative | $5\times10^{-3}$ | integration 02, check 8; [V2](V2_integration_convergence.md) |
| (R7.15), (R7.16) | Ellipse (0.5 by 0.09 m) at 40, 80, 160 points: area and $I_{xx}$ against the closed form, fourth order; polygon curve against the shoelace sums; one cubic against a dense trapezoid | $3.1\times10^{-5}$, $2.2\times10^{-6}$, $1.4\times10^{-7}$; $10^{-16}$ | $6\times10^{-4}(40/n)^4$; $10^{-10}$ | `tests/integration/test_green_moments.py` |
| (R7.15) corners | Half disc of radius 1 at 41 arc points: two corners kept; area, centroid and $I_{xx}$ about the chord against the closed forms; polygon and an unsplit periodic spline both worse | $8\times10^{-8}$; $5\times10^{-8}$; $2\times10^{-7}$ | $10^{-6}$; $10^{-6}$; $10^{-5}$ | `tests/integration/test_green_moments.py` |
| (R7.17), (R7.18) | Rotated ellipse: principal values and angle; annulus with a hole; thin ring $I = \pi r^3 t$, $J_{\mathrm{Bredt}} = 2\pi r^3 t$ | $10^{-7}$; $10^{-7}$; $5\times10^{-6}$ | $10^{-6}$; $10^{-6}$; $10^{-5}$ | `tests/integration/test_green_moments.py` |
| (R7.19) | Ellipse: $\mathrm{d}A/\mathrm{d}b = \pi a$, $\mathrm{d}I_{xx}/\mathrm{d}b = 3\pi ab^2/4$, $\mathrm{d}I_{yy}/\mathrm{d}b = \pi a^3/4$; NACA 0018 SDF against central differences in $t/c$ | $10^{-7}$; $10^{-7}$ | $10^{-6}$; $10^{-5}$ | `tests/test_shape_sensitivity.py` |
| (R7.20) | Annular sector of a 64-gon and its offset, cut between vertices: area against the closed form, shoelace over 100 times worse; half annulus: area, centroid and $I_{yy}$; a turned path's tensor is the congruence; a ring on no source stays straight | $1.0\times10^{-6}$; $1.4\times10^{-7}$, $1.4\times10^{-7}$, $4.1\times10^{-7}$; $10^{-13}$ | $5\times10^{-6}$; $10^{-6}$; $10^{-12}$ | `tests/integration/test_offset_boundary.py` |
| (R7.21) | 2D-F section, 161 points: derivatives in skin, cap and web thickness and twist against central differences of the green backend | $2\times10^{-4}$ of the largest derivative (area, moments); 3 % (centroids); twist $2\times10^{-2}$ of label area | $2\times10^{-3}$; 5 %; $2\times10^{-2}$ | `tests/section/test_green_sensitivity.py` |
| (R7.22) | Covariance of a large linear sample against $\mathbf J\boldsymbol\Sigma_p\mathbf J^{\mathsf T}$; Jacobian columns against the one-parameter sensitivities; 2D-F section, 16 Monte Carlo sections of the green backend against the first-order model on the same draws ([V2, Section 3.6](V2_integration_convergence.md#36-tolerances-against-monte-carlo)) | $2\times10^{-3}$; $10^{-9}$ relative; 0.5 % (areas, moments), 5 % (centroids) in standard deviation | 2 %; $10^{-9}$; 10 % | `tests/section/test_section_tolerance.py` |

### 3.8 R8 · Spanwise members and the loft

[R8](../r/R8_loft_members.md). Example: [blade 19](../../examples/blade/19_loft_checks/README.md).

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R8.1), (R8.2) | Placed OML against the hand map; inverse and re-placement; area ratio $c^2$ | $4.4\times10^{-16}$ | $10^{-14}$; $10^{-13}$ | blade 19, check 1 |
| (R8.3) | A 0.4 m chord with a 1 mm skin ($k = 2.5$) equals 0.4 times the 1 m cut; `web_stations_m` kept at $k = 2.5$ (BG-058) | $3.4\times10^{-14}$ relative | $10^{-12}$; $10^{-9}$ m | blade 19, check 2 |
| (R8.4), (R8.5) | Both feet of a tilted web on its line; one-surface anchors keep their foot | $4.9\times10^{-17}$ | $10^{-12}$ | blade 19, check 3; `tests/test_web_tilt.py`, `tests/test_skeleton.py` |
| (R8.6) | LE-frozen webs at 0.3 and 0.7 m on a chord tapering 2 m to 1 m | $1.1\times10^{-16}$ | $10^{-12}$ | blade 19, check 4 |
| (R8.7) | Cap edges within the inward normal offset, including a pressure surface above the chord line (BG-059) | $2.8\times10^{-5}$ | $10^{-4}$ | blade 19, check 5 |
| (R8.8) | Rib, stringer and ply-drop ends collected | exact | equality | blade 19, check 6 |
| (R8.9)–(R8.11) | 13 runs of a 3D-F cut at 41 points; web ends on skin samples; pins at the rounded indices | exact | equality | blade 19, check 7; `tests/test_locked_loft.py` |
| (R8.12)–(R8.16) | Spline exact on a cubic; cylinder curvature; projection of a 0.03 m offset | $2.2\times10^{-16}$; $8.8\times10^{-4}$; $<10^{-4}$ | $10^{-13}$; $2\times10^{-3}$; $10^{-4}$ | blade 19, check 8; `tests/test_partition_patch.py` |
| (R8.17), (R8.18) | Edge displacement $d\cos(\pi/N)$; no vertex moved outward on NACA 0012, 4412, 4406, 6409 (BG-060) | $8\times10^{-17}$; 0 of 298 | $10^{-14}$; none | blade 19, check 9 |
| (R8.19) | Cylinder: $K = 0$, $|H| = 1/(2r_m)$; $S = \mathrm{I}^{-1}\mathrm{II}$, $K = \det S$, Euler's formula along $d_1$, $d_2$ | $5\times10^{-4}$ rel. on $H$; $K = 0$ exactly | $5\times10^{-3}$ rel. | `tests/test_surface_tensors.py` |
| (R8.20) | Cylinder offset inward by 2 mm: $\kappa/(1 - \zeta\kappa)$; area ratio $\det\mu$ against the offset area element | $5\times10^{-4}$ rel.; $10^{-16}$ | $10^{-3}$; $10^{-12}$ | `tests/test_surface_tensors.py` |
| (R8.21) | Gauss–Bonnet residual on cylinder, twisted skin, cap and web patches; Gauss-point area against run length times span on a cylinder | $10^{-12}$ rad; $1.4\times10^{-5}$ rel. | $10^{-9}$ rad; $10^{-4}$ rel. | `tests/test_surface_tensors.py` |
| (R8.22) | Oriented normals against element normals on every skin and web element; orthonormal, right-handed; rib fallback to the twisted chord ($+x$ with no geometry); smooth skin seams | all agree; $10^{-12}$; exact; $0.36^\circ$ at the leading edge (h = 0.05 m) | dot > 0.9; $10^{-12}$; $2^\circ$ | `tests/test_geometric_frames.py` |
| (R8.23) | Straight axis, linear twist: $\kappa_0 = (0, 0, 5^\circ/\mathrm{m})$; bent PCHIP axis against $|\mathbf{r}'\times\mathbf{r}''|/|\mathbf{r}'|^3$ | $10^{-9}$ rel. | $10^{-6}$ rel. | `tests/test_geometric_frames.py` |
| (R8.26), (R8.27) | Helix of radius 0.5 m and pitch $2\pi\cdot3$ m: RMF turns against the Frenet frame at minus the torsion, curvature $a/(a^2+c^2)$, arc length $z\sqrt{a^2+c^2}/c$; straight axis equals the projected frame; untwisted planar bend equals the projection; twist $\tau$ against $\arctan(\cos\theta\tan\tau)$ on a bent axis; orthonormal, right-handed; kinks of a linear axis | $10^{-8}$ rel.; $10^{-12}$ | $10^{-6}$ rel.; $10^{-12}$ | `tests/blade/test_reference_axis.py` |
| (R8.30), (R8.31) | Geodesic helices at 10°, −10° and 40° on a cylinder: $\kappa_g = 0$, $\kappa_n = \sin^2 a/R$, $\tau_g = \sin a\cos a/R$ away from the partition ends; on a taper, Euler's formula from `SurfaceTensors.normal_curvature`, and $\kappa_g$, $\sqrt{\kappa_g^2 + \kappa_n^2}$ and $\tau_g$ against differences of the sampled frame | $10^{-17}$; $3\times10^{-4}$ rel.; $10^{-16}$; $10^{-6}$; $2\times10^{-5}$ | $10^{-12}$; $10^{-2}$ rel.; $10^{-12}$; $10^{-5}$; $10^{-4}$ | `tests/test_fibre_paths.py` |
| (R8.28) | Straight axis (with and without an offset): every wall of the normal cut equals `section_at`'s less the offset; prism leaning 8°: chord, pitch and twist unchanged, surfaces scaled by $\cos\theta$, arc length $z/\cos\theta$; wall points on the plane on a PCHIP prebend; refusals on a linear kink and at the root | $10^{-15}$; $10^{-12}$; $10^{-12}$ | $10^{-12}$; $10^{-12}$; $10^{-12}$ | `tests/blade/test_normal_cut.py` |

### 3.9 R9 · Shell mesh generation

[R9](../r/R9_shell_mesh.md). Example: [blade 20](../../examples/blade/20_shell_mesh_checks/README.md).
Refinement of whole meshes is in [V3](V3_mesh_convergence.md).

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R9.1), (R9.2) | Default edge $0.05\,c$; bays for five gaps; anchors kept; largest bay | exact; $0.99\,h$ | $10^{-12}$; $h(1+10^{-9})$ | blade 20, check 1; `tests/test_sizing.py` |
| (R9.3) | A web leaving the section found by bisection | $10^{-7}$ of span | one drop either side | blade 20, check 2 |
| (R9.3) | A web that enters at 0.2 and leaves at 0.4 inside one defining interval: both events found, each bracket holding its change | $10^{-6}$ m | synthetic cut | `tests/mesh/test_shell_event_rows.py` |
| (R9.26) | A web end 3 mm inboard of a rib takes the rib's row at $h$ = 120 mm; the web's strip reaches the row; `clamp` event with the distance; rows graded 2 to 1 | exact row; distance $\le e\,h$ | 3D-F-PA gallery blade | `tests/mesh/test_shell_event_rows.py` |
| (R9.27) | A boundary within $e\,h$ of a web foot at both of its stations takes the foot's place; one that is close at one station only, a web foot, a closure boundary and a band edge keep theirs. On the 2D-F-PA gallery blade the boundaries 4 to 7 µm from a web foot share its nodes and the shortest quad edge rises from 7 µm to 0.45 mm | exact $u$; distance $\le e\,h$ | synthetic lines; gallery blade at $h$ = 120 mm | `tests/mesh/test_shell_line_identity.py` |
| (R9.4) | Chord-to-arc height over $\varepsilon$ on circles | 0.988 to 0.999 | within 2 % of 1 | blade 20, check 3 |
| (R9.5) | Circle: $\kappa R - 1$; a kink gives angle over window | $2.6\times10^{-6}$; 5 % | $10^{-3}$; 5 % | blade 20, check 4 |
| (R9.6), (R9.7) | Graded edge below the raw edge and 0.25-Lipschitz; measure density | exact; 0.2500 | $10^{-15}$; $0.25+10^{-9}$ | blade 20, check 5 |
| (R9.8), (R9.9) | $W = 1/0.15$ on a 1 m run, $n = 7$, equal steps; a held line at its fraction | exact | $10^{-12}$ | blade 20, check 6 |
| (R9.10), (R9.11), (R9.14) | Partition mesh: all skin and web quads, web feet shared, no long bay, no invariant broken | exact | equality | blade 20, check 7; `tests/test_partition_mesh.py`, `tests/test_mesh_invariants.py` |
| (R9.16) | Junction edge at 90, 30, 150 and 5 degrees (floor); every station edge at a real foot, on skin and web, within 1.25 of $r\,h\,\lvert\sin\varphi\rvert$; skin area within 0.2 %; mesh unchanged when off | exact; within bound | $10^{-12}$; $1.25\,\ell_J$ | `tests/test_junction_refinement.py` |
| (R9.17) | Span-window ends are stations; band lines held outside the window; no quad straddles a band (fixed, moving and foot bands); flange width $w/L_P$ in metres | exact; $5\times10^{-4}$ m | equality; $5\times10^{-4}$ m | `tests/test_foot_sub_partitions.py` |
| (R9.18) | Polyline mesh unchanged by default; spline mesh keeps elements and skeleton, nodes move by at most the sagitta; feet on both smooth curves; circle radial error | $1.4\times10^{-5}$ m; $1.0\times10^{-17}$ m; $2.4\times10^{-7}$ m against $2.4\times10^{-5}$ m | $10^{-4}$ m; $10^{-12}$ m; ratio $0.2$ | `tests/test_smooth_section_mesh.py` |
| (R9.19) | Morph onto the same blade; root-chord Jacobian zero at the tip and in $z$, about $1 - x_p/c$ at the root trailing edge | $10^{-15}$ m; exact | $10^{-12}$ m; equality | `tests/test_shape_sensitivity.py` |
| (R9.19) parameters | Skin node derivative with respect to a constant skin thickness: median $1/2$; one named input changed, the rest kept; rebuilt blade identical | $3\times10^{-2}$; exact; exact | 5 %; equality; equality | `tests/test_blade_parameters.py` |
| (R9.20) | Cylinder of radius $R$: target lengths $\sqrt{8\varepsilon R}$ round and $h_\mathrm{max}$ along the span; aspect bound; with $\varepsilon$ large the metric aspect is the raw aspect | $10^{-3}$; exact; $10^{-6}$ | $10^{-2}$; $10^{-12}$; $10^{-4}$ | `tests/test_metric_sizing.py` |
| (R9.21) | Equilateral triangle, square and regular 5-, 6- and 9-gons score $\hat{J} = \kappa_J = 1$; right isosceles triangle $\kappa_J = 2/\sqrt{3}$; 2 x 1 rectangle $\kappa_J = 1.25$; 60° rhombus $\hat{J} = \sin 60°$; both unchanged by size, rigid motion and first node; bowtie, dart and collapsed quads $\hat{J} \le 0$, $\kappa_J = \infty$; straight-sided 8- and 6-node elements equal their corners; a mid-side node pushed through the opposite edge $\hat{J} \le 0$ | exact | $10^{-12}$ | `tests/test_jacobian_quality.py` |
| (R9.22) | Columns against the one-input node Jacobian (R9.19); skin nodes spread by $\sigma_t/2$ for a skin-thickness tolerance $\sigma_t$; $3\times3$ blocks, cross blocks and directional spreads against the stacked $\mathbf J\boldsymbol\Sigma_p\mathbf J^{\mathsf T}$, variance shares summing to one; 8 blades drawn in skin thickness, root chord and tip twist, morphed, against the linearised nodes on the same draws | $10^{-9}$ relative; $1.5\times10^{-2}$; $10^{-12}$ relative; linearisation $1.1\times10^{-3}$ of the largest move, spreads 0.2 % | $10^{-9}$; 5 %; $10^{-12}$; 2 %, 3 % | `tests/mesh/test_node_tolerance.py` |
| (R9.23), (R9.24) | Estimated and measured centroid standoff of every skin quad of a cylinder of mid radius 0.495 m at $h = 0.2$ m against the exact $\rho - |\mathbf{c}_e|$; planar ribs and tip zero | estimate 9 % worst; measured $10^{-5}$ m (the field's spline through the ring) | 12 %; 2 % and $10^{-5}$ m | `tests/mesh/test_geometric_error.py` |
| (R9.25) | Exponential kernel on $[-1, 1]$, $\ell = 0.5$: the first six eigenvalues against the closed form from the transcendental roots; modes orthonormal in area on a 2D-F blade's skin, share kept $\ge$ `energy`; all modes rebuild the Matérn 5/2 kernel on the web nodes; 20 000 samples' covariance against $\boldsymbol\Phi\boldsymbol\Lambda\boldsymbol\Phi^{\mathsf T}$; normal-offset covariance rank one | $5.2\times10^{-4}$ at $n = 201$, $3.2\times10^{-5}$ at $n = 801$ relative; $2\times10^{-15}$; $10^{-13}$; 0.019 | $10^{-3}$, $10^{-4}$; $10^{-10}$; $10^{-10}$; 0.05 | `tests/mesh/test_random_field.py` |
| (R9.13) | Skin flux over $2V$; webs face the TE; ribs face $+z$ | 0.997 | $5\times10^{-3}$ | blade 20, check 8; [V3](V3_mesh_convergence.md) |
| (R9.12) | Rib triangles cover their ring; $V - E + F = 1$; seed spacing and clearance | exact | $10^{-9}$; $\ge r$, $\ge 0.62r$ | blade 20, check 9 |
| (R9.47) | Rates of the covered share against its one-sided differences on quads, a triangle, a pentagon and an element with a node inside the bay, for straight, slanted and crossing edges, one along a side and one through a corner; on a blade mesh, a slanted edge moved at one station at a time, an edge along a mesh line each way, a metric edge, an edge at the end of its host and the elements of a count change; the same on a section cut | $3\times10^{-9}$ 1/m of 7.9 1/m (blade mesh, central) | $10^{-3}$ 1/m | `tests/mesh/test_layer_share_rates.py` |

### 3.10 R10 · Feasibility, drops and failure modes

[R10](../r/R10_feasibility.md). Example: [section 06](../../examples/section/06_feasibility_checks/README.md).

| Result | Check | Measured | Asserted | Where |
|---|---|---|---|---|
| (R10.1) | Asked 2, 1, 0 mm; built 2.5, 4, 5 mm; thinner skins build on the floored skin's anchors (SG-040) | exact | equality | section 06, check 1 |
| (R10.2), (R10.3) | Six cavities, 0.2 to 2 mm, at $0.8c$ of NACA 0006: every outcome equals "a sample lies in the cavity" (SG-038) | exact | equality | section 06, check 2; `tests/section/test_r10_fixes.py` |
| (R10.4) | 18 columns: crossing error against the bound | $3.5\times10^{-18}$ | $\Delta y/2^{10}$ | section 06, check 3 |
| (R10.5) | One web of each drop reason, in order | exact | equality | section 06, check 4; `tests/section/test_assemble_web_layout_contract.py`, `tests/section/test_spanwise_web_anchoring.py` |
| (R10.6) | 2D-F to 1C-F, 3D-F to 2D-F; no web raises | exact | equality | section 06, check 5; `tests/section/test_layout_step_down_cascade.py` |
| (R10.7), (R10.9) | Full, trimmed and scaled pads; the trimmed pad symmetric, the next sample infeasible | exact | $10^{-12}$ | section 06, check 6 |
| (R10.8) | Sample counts equal the formula for four band widths | exact | equality | section 06, check 7 |
| (R10.10)–(R10.12) | Scale factor; a pad with a non-positive band minimum runs out | exact | $10^{-12}$ | section 06, check 8 |
| (R10.13) | Suction cap clamped to $d(x_r)/2$, pressure cap kept, extent unchanged | exact | equality | section 06, check 9 |
| (R10.14) | Gate equals $a/2$ for four depths; a fixed band tested at maximum thickness (SG-039, SG-041) | exact | $10^{-15}$ | section 06, check 10; `tests/section/test_spar_cap_runout.py` |
| R10, Section 3.11 | Flapwise web at 90° twist raises (SG-033); assembly refuses a drop | raises | raises | section 06, check 11 |

### 3.11 Exported quantities outside the R derivations

Public functions that return a geometric quantity but had no check of their own
(plan row LT2, #482). Each is checked against a closed form on the smallest input
whose answer is known. Test: `tests/validation/test_closed_forms.py`.

| Quantity | Check | Measured | Asserted |
|---|---|---|---|
| `blade.oml_area` | Ellipse of $t/c$ 0.4 on a 2 m chord: area against $\pi ab$, at 161, 321 and 641 points per surface; centroid at mid-chord | deficit $4.2\times10^{-6}$ relative at 641; ratio per doubling 3.97, 3.88 (R7.8); centroid round-off | deficit positive and below $10^{-5}$; ratio in (3.6, 4.4); centroid $10^{-6}c$ |
| `blade.chord_point` | Leading edge, pitch axis, mid-chord and trailing edge at twists 0°, 10°, −35°: distance from the pitch axis $(f - p)c$, direction the twisted chord (R1.12) | round-off | $10^{-12}$ m; $10^{-9}$ deg |
| `blade.chord_fraction_from_pitch` | $f = p + x/c$ | exact | $10^{-15}$ |
| `mesh.axis_directions` | Straight axis: $+z$ exactly; axis leaning $a$ per metre: $(a, 0, 1)/\sqrt{1+a^2}$ | exact; round-off | equality; $10^{-12}$ |
| `sdf.sdf_oriented_box`, `sdf.sdf_rounded_box` | Distances outside a face, inside, and outside a rounded corner ($\lVert p - c\rVert - r$) | exact | $10^{-15}$ |
| `structure.pchip_slopes` | Fritsch–Carlson interior weighted harmonic mean, zero at a plateau, three-point ends, two knots the secant | exact | $10^{-15}$ |
| `mesh.mesh_quality` | Parallelogram (sides 2 and 1, 60°): aspect 2, Jacobian ratio 1, angles 60° and 120°, scaled Jacobian $\sin 60°$; trapezoid (bases 2 and 1, height 1): Jacobian ratio 1/2, angles $\arctan 2$ and its supplement, scaled Jacobian $\sin(\arctan 2)$ | exact | $10^{-12}$ |

## 4. What V1 does not cover

- **Whole-section and whole-blade convergence.** V1 checks formulas on small cases.
  How properties converge on a real section is [V2](V2_integration_convergence.md);
  how meshes behave under refinement is [V3](V3_mesh_convergence.md).
- **Platform drift.** The asserted bounds are absolute. A regression smaller than
  the gap between measured and asserted would pass V1; the
  [golden numbers](V4_golden_numbers.md) pin outputs to $10^{-9}$ relative.
- **Real blades.** [V5](V5_published_blades.md).
