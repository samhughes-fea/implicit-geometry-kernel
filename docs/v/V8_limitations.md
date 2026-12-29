# V8 · Limitations

What the kernel's geometry leaves out, what each approximation costs, and how a
result shows whether it is affected. V1 to V6 say how well the kernel computes what
it models; this chapter says what it does not model and where its own numbers stop
being exact. Every entry names the R equation or bug-log entry it comes from, so a
reader can follow it to the derivation or the evidence. The live list of open
defects is the [D7 index](../d/D7_bug_index.md#open-defects); the caller's short
version is [U6](../u/U6_limitations_performance.md).

## 1. Scope: what the model is

These are choices, not defects. A result is only as general as they are.

| Choice | What it means for a result | Record |
|---|---|---|
| Geometry only | No materials, plies, stiffness, loads or solutions. Layer keys and thicknesses are places, never laminates | [decision 0001](../decisions/0001-geometry-only.md), [SCOPE](../../SCOPE.md) |
| Shell walls on one mid-surface | Every wall is its mid-surface plus a gauge; a cap stack sits on the skin mid-surface and its offset is an eccentricity for the consumer's constitutive law, not geometry | [decision 0004](../decisions/0004-cap-on-skin-mid-surface.md), (R6.12) |
| Stations and span interpolation | The builder is exact at stations; between them the blade is the field (R11.2), (R11.3), linear or PCHIP in $z$ at fixed run parameter | [decision 0041](../decisions/0041-a-section-is-a-probe-of-one-blade-field.md), R11 |
| Thin walls by similarity | Walls below the manufacturing floors are lifted by one scale factor $k$ per section | (R8.3), (R10.1) |
| A trailing edge from one of three treatments | Pinch, medial or truncated, by rule; the default changes in 0.9.15 | [decision 0030](../decisions/0030-trailing-edge-treatment.md) |
| Frozen topology for derivatives | Design derivatives exist only where the runs and regions do not change | (R13.1), [decision 0045](../decisions/0045-design-derivatives-of-the-field.md) |

## 2. Approximations and their size

Each line is an approximation the kernel makes on purpose, with its order or a
measured size and the exact alternative where one exists.

| Approximation | Size | Where | Exact alternative |
|---|---|---|---|
| Thin-wall section integrals (mid-lines times thickness) | $O((t/c)^2)$ relative in second moments | (R6.10), (R11.12) | Polygon properties (R7); `SectionJet.regions()` (R11.13) |
| Bredt constant of one closed cell (`ThinWallIntegrals.bredt`) | Shear flow taken as uniform through the wall; asserted within 3 % of a published 3D finite-element torsional stiffness (isotropic NACA 0012, [V9](V9_benchmark_sections.md), Section 3.1) | (R7.18) | The Saint-Venant warping solution of the solid section, downstream |
| Polygon properties of curved boundaries | $O(h^2)$ in the vertex spacing; spline + Green $O(h^4)$ | (R7.1), R7, Section 3.10 | The `green` backend on smooth curves (R7.20) |
| Field between stations | Midpoint gap $\le \varepsilon$ = 1 mm by default; leading-order maximum only for a linear field | (R11.4), (R11.5) | Tighter `fidelity`; a probe at a station is the builder |
| Normal-plane regions | Projected along the axis tangent: exact for a blade swept along its axis | (R11.13) | Read positions from `runs` and `mid_surface()`, which lie on the field |
| Normal-plane rates | Centred difference of plane solves; round-off term $\sim 10^{-5}L/s$ | (R12.9) | $z$-plane rates are analytic (R11.7) |
| Rates at a station | One-sided (towards the tip); a linear field's rates step there | (R11.7) | Probe either side, or use PCHIP |
| Run parameter $t$ | Normalised chord length of the builder's polyline; slides with the run's ends and is not smooth in design parameters | R11 Definition 2, (R13.3) | Read normal parts ($v_n$, $V_n$) and end velocities |
| Design derivatives | Central differences: $O(h^2)$ plus a noise term $\eta/h$; Richardson $O(h^4)$ with an error estimate | (R13.4)–(R13.7) | Closed-form or forward-mode derivatives (not yet) |
| Jet-integral derivatives | Noise floor of order $10^{-7}$ m²/rad at the default step on a 1 m chord | R13, Section 3.6 | Hadamard derivatives of R7 (R7.19) on the exact boundary |
| Covariance | First order in the parameter spread | (R9.22), (R13.9) | Sampling the parameters |
| Flat shell elements | Standoff from the mid-surface about $(\ell^2|\kappa|)/8$ per direction | (R9.23); measured exactly by (R9.24) | The curved second-order mesh (decision 0021) |
| Wall distance from the field | Exact for a uniform gauge inside the focal distance; first order in the gauge's slope | (R11.20) | – |
| Aerofoil between stations | Linear or smoothstep morph: $C^0$ in $z$ at a station | R3, Limit 2 | `airfoil_morph="pchip"` where the $t/c$ check passes |
| windIO wall gauges | One skin gauge round the whole loop (the file's skin layers added, reinforcements and cores left out); each cap side its own layers added; one web gauge for every web, the thickest web's layers added, so a thinner web is overstated where a file's webs differ ([BG-181](../d/D7_bug_log/blade.md#bg-181)); where a file has a cap on one side only, the other side gets a floor-thick cap ([BG-183](../d/D7_bug_log/blade.md#bg-183), open) | [V10](V10_published_blade_definitions.md), Section 2 | Per-web gauges (`BladeGeometry` takes a per-web sequence); layer stacks from `layer_extents_from_windio` |
| Aerofoil surfaces as $y(x)$ | An `Airfoil` holds each surface as a function of $x$, so a face along $y$ away from the trailing edge (a box's flat leading face) is lost to a sliver; corners elsewhere are kept ([BG-160](../d/D7_bug_log/blade.md#bg-160)); a side that turns back in $x$ at a blunt leading edge keeps its own curve, and its $y(x)$ is the outermost crossing ([BG-184](../d/D7_bug_log/blade.md#bg-184)) | R2, [V9](V9_benchmark_sections.md) Section 3.2, #565 | `SectionSpec` with `AirfoilSDF`, which keeps the polygon |

## 3. Thresholds that change geometry

These constants decide between two geometries. A result near one of them can jump
when an input moves a little. None emits a structured event yet (API review G4,
"thresholds and clamps"); until then a caller compares its inputs with this table.

| Threshold | Value | Decides | Where |
|---|---|---|---|
| Manufacturing floors `MIN_REALISTIC_SKIN_WALL_THICKNESS_M`, `MIN_REALISTIC_WEB_WALL_THICKNESS_M`, `MIN_REALISTIC_SPAR_WALL_THICKNESS_M` | 2.5, 4.0, 5.0 mm | When walls are lifted by the scale $k$ | (R8.3), (R10.1) |
| Cap void `MIN_CAP_VOID_ABS_M`, `MIN_CAP_VOID_FRAC` | 1 mm, 0.15 | When the cap feasibility clamp thins a cap to keep a cavity | R10 |
| Sagitta budget `EPS_OVER_C` | $0.0015\,c$ | Chordwise edge and span stations of the mesh | (R9.4), (R9.15) |
| Edge floor `H_MIN_OVER_T` | $0.125\,t$ | Smallest mesh edge against the wall gauge | R9 |
| Trailing-edge opening `te_blunt_eps` | $2t + 0.005\,c$ (`TE_OPEN_OVER_T`, `TE_OPEN_OVER_C`) | Blunt versus point trailing edge in the cut's topology; to be deprecated with plan row TE5 | BG-082, decision 0030 |
| Field fidelity `Tolerances.fidelity` | 1 mm | Where the field adds stations | (R11.5) |
| Event width `Tolerances.gap` | $10^{-4}$ | How closely a topology event is bracketed; the default design-derivative step | (R11.6), (R13.4) |

## 4. Open modelling gaps

Logged as BG-082 to BG-089 on 7 December 2026, and BG-307 on 29 December. They are gaps in what the kernel
represents rather than errors in what it builds; each line says what a result
misses. The entries' own text is the evidence.

| Gap | What a result misses | Effect |
|---|---|---|
| [BG-082](../d/D7_bug_log/blade.md#bg-082) Trailing edge between the root cylinder and the aerofoil | A clean change of trailing-edge type through the root transition | Figures smeared at a few stations; partition topology can differ between neighbouring stations, so meshes and fields there carry events that the true blade does not. Decision 0030's treatments replace the threshold it describes |
| [BG-083](../d/D7_bug_log/blade.md#bg-083) Cap thickness held per span | Variation of a layer's thickness across the cap, $h(t, z)$, from windIO 2D tables | A layer's thickness is one table along the span; a table of two dimensions is refused (NumPy's "object too deep"), so a cap thicker in its middle has to be given as several layers |
| [BG-084](../d/D7_bug_log/blade.md#bg-084) Transition bands meshed with triangles | Structured quads through cap runouts, web ends and the root blend | Valid but less accurate shell elements there, and ambiguous station ownership of properties |
| [BG-085](../d/D7_bug_log/blade.md#bg-085) No bond flange at web feet by default | Bond flanges, wedges and web-foot regions in the standard build | Web-skin joints are sharp kinks unless the caller adds `foot_sub_partitions`; adhesive regions have no label of their own |
| [BG-086](../d/D7_bug_log/blade.md#bg-086) Structure rotation, reference against parametric blades | Explicit windIO anchor positions without a second twist rotation | Suspected misplacement of webs and caps on reference blades; not yet confirmed by a closed-form check |
| [BG-087](../d/D7_bug_log/blade.md#bg-087) Cross-section frame | Consistent frames in cross-section figures | Seen in figures; likely the same cause as BG-086 |
| [BG-088](../d/D7_bug_log/blade.md#bg-088) Web twist without the core | Cores that follow their webs' twist | Core regions out of line with the webs on some sections |
| [BG-089](../d/D7_bug_log/blade.md#bg-089) Close-up span bounds | Figure axes only | None on results |
| [BG-307](../d/D7_bug_log/blade.md#bg-307) Aerofoils blended at the same chord fraction | windIO's pairing of points at the same share of the surface length | The outline between two aerofoils of a windIO file is not quite the file's, mostly between the root cylinder and the first aerofoil: up to 6 % in area and 9 % in the wall's flapwise second moment from a circle to a NACA 0040 |

The geometry gaps listed under BG-085 in the bug log (root blend laws, cap edge
taper, core chamfers, staggered ply drops, trailing-edge adhesive) are of the same
kind: steps where real layups taper. They matter for local stresses near the steps
more than for section properties or global stiffness.

## 5. What to report with a result

So a reader can judge a number against this chapter, report with it:

1. The kernel version and the blade's inputs (or their digest, `ShellMesh.geometry_digest`).
2. For a section: `jet.provenance` (its `gap_bound_m`, `fidelity`, `unmatched`) and the
   plane, and whether `jet.topology.one_sided`.
3. For a mesh: $h$, the stations, and `geometric_error` (R9.23, or R9.24 measured).
4. For a derivative: the step, and with `richardson=True` its error estimate;
   point derivatives by their normal part.
5. Which thin-wall or exact properties were used (R11.12 or R11.13, R7 backend).
6. Any input within reach of a threshold of Section 3.
