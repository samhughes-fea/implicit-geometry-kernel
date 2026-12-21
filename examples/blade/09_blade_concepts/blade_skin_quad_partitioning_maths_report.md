# Mathematical Fields for Structure-Driven Quad Partitioning and Conformal Mapping of a Turbine Blade Skin

Scope: a doubly curved blade skin (NURBS or bilinear-quad mesh) partitioned into a semi-regular quad layout. The partition comes from the topological events of the internal structure (webs, spar caps, tapers, ply drops, inserts). Four-sided disk patches with distinct marked corners admit rectangular charts. A closure wedge with a collapsed side requires a transition layout.

The references provide background reading. Section 6 records measurements on the Example 09 meshes and states the boundary conditions used in each experiment.

---

## 1. Pipeline and where each field enters

| Stage | Task | Main fields |
|---|---|---|
| S1 Geometry input | Evaluate the skin and internal surfaces, normals and metric | NURBS/B-splines, differential geometry |
| S2 Projection | Project the web and cap curves onto the skin, then trim | Computational geometry, curve–surface intersection, optimisation |
| S3 Graph building | Build the embedded graph on the skin from feature identities, intersections and one-sided incidence | Graph theory, topology, robust geometry |
| S4 Layout validation | Check patch corners, singularity budget and topology | Gauss–Bonnet, Poincaré–Hopf, cross-field index theory |
| S5 Layout repair | Extend dead ends, resolve T-junctions and place cones | Combinatorial and mixed-integer optimisation, cross-fields |
| S6 Patch mapping | Map each patch conformally to an L×1 rectangle and compute its modulus | Complex analysis, elliptic PDE, FEM |
| S7 Distortion control | Fix the aspect ratio and bound the distortion | Quasiconformal theory, extremal length, variational methods |
| S8 Global consistency | Make edge subdivisions conform and seams match | Integer programming, homology |
| S9 Downstream use | Shell FEA, fibre orientation, layup | Shell theory, laminate theory, parallel transport |

For BG-127, apply the shared-edge equations in S8 to each proposed layout before the patch solves in S6. Feed the modulus estimates back into the choice among feasible counts.

---

## 2. Fields in detail

Each field is rated by priority: **Essential**, **Likely**, or **Situational**.

### 2.1 Differential geometry of surfaces (Essential: S1, S2, S6, S9)
- **Tools:** the parameterisation r(s,t) and its Jacobian J; the first fundamental form E, F, G (the matrix J^T J); the second fundamental form L, M, N; Gaussian curvature K and mean curvature H; principal directions; geodesics; parallel transport; the Laplace–Beltrami operator.
- **Where it helps:**
  - The metric turns parameter-space quantities into true lengths, angles and areas. Every conformality measure is defined against this metric.
  - The curvature identifies where developability fails, which governs layup wrinkling risk and how far a flat-pattern map must distort.
  - Principal directions are natural seeds for a cross-field.
  - Parallel transport along spanwise geodesics gives a consistent fibre reference frame across patches.
- **Reference:** do Carmo, *Differential Geometry of Curves and Surfaces*.

### 2.2 CAD geometry: NURBS/B-splines (Essential: S1, S2)
- **Tools:** basis evaluation and derivatives, knot insertion, trimming curves, surface–surface intersection, closest-point projection.
- **Where it helps:**
  - The internal webs are surfaces, so their footprint on the skin is a surface–surface intersection curve, not a simple projection.
  - Exact derivatives give the metric without finite differencing.
  - Trimming represents the patches inside CAD.
- **Reference:** Piegl & Tiller, *The NURBS Book*; Patrikalakis & Maekawa, *Shape Interrogation for CAD/CAM*.

### 2.3 Computational geometry (Essential: S2, S3)
- **Tools:** curve–surface and surface–surface intersection (marching, subdivision, interval methods), robust predicates, snapping tolerances, planar arrangements, polyline simplification.
- **Where it helps:**
  - It builds the projected-curve arrangement on the skin.
  - It handles degenerate events: tangent webs, near-coincident caps, sliver patches, and multiple intersection branches on twisted sections.
- **Reference:** de Berg et al., *Computational Geometry: Algorithms and Applications*.

### 2.4 Graph theory and mesh data structures (Essential: S3, S5, S8)
- **Tools:** half-edge or DCEL structures, planar graphs and their duals, node-degree classification, spanning trees, cut graphs, the patch-adjacency (dual) graph, chord or "sheet" propagation in quad layouts.
- **Where it helps:**
  - Topological events appear as node degrees and face corner counts: degree 1 for a dead end, degree 3 for a T or Y junction, degree 4 for a crossing.
  - Edge-subdivision constraints propagate along quad "chords", which are chains of opposite edges.
  - Cut graphs reduce the skin to a disk.
- **Reference:** Botsch et al., *Polygon Mesh Processing*; Campen, "Partitioning surfaces into quadrilateral patches" (survey, 2017).

### 2.5 Topology of surfaces (Essential: S4, S8)
- **Tools:** Euler characteristic χ = V − E + F, genus and boundary counts, simple connectivity, cut graphs, covering spaces, homology (H1 generators), and Gauss–Bonnet in its discrete and polygon forms.
- **Where it helps:**
  - **Patch validity.** Check the cyclic boundary, distinct ordered corners, nonzero sides and disk topology before introducing rectangular coordinates. An all-quad disk must have an even number of boundary edges.
  - **Global budget.** On a manifold pure-quad mesh with ordinary boundary loops, Σinterior(4 − degree) + Σboundary(3 − degree) = 4χ. This constrains the signed sum. Apply it to each actual skin domain after accounting for cuts and closure. Attached webs and mixed triangle/quad transitions require their own incidence accounting.
  - The H1 generators define where seams are needed, such as the chordwise closure at the trailing edge.
- **Reference:** Armstrong, *Basic Topology*; Gu & Yau, *Computational Conformal Geometry*.

### 2.6 Cross-field and singularity theory (Likely: S4, S5)
- **Tools:** 4-RoSy fields, the index of a singularity (k/4 rotation units), Poincaré–Hopf with boundary index terms on open surfaces, cone curvature ΔK = 2π − kπ/2, smooth field design with constraints, and field-guided parameterisation.
- **Where it helps:**
  - Structural junctions supply candidate locations for extraordinary vertices. Their valence follows from the incident sectors of the completed layout. A terminating web can also continue as a skin guide with regular valence.
  - It aligns the layout with the span, chord and fibre directions.
- **Reference:** Vaxman et al., "Directional field synthesis, design, and processing" (Eurographics STAR, 2016); Ray et al., "N-symmetry direction field design" (2008); Bommes et al., "Mixed-integer quadrangulation" (2009).

### 2.7 Complex analysis and Riemann surface theory (Essential: S6; Situational for global maps)
- **Tools:**
  - The Riemann mapping theorem, conformal maps and the Cauchy–Riemann equations.
  - The conformal modulus of a quadrilateral: a simply connected Jordan domain with four distinct boundary points in cyclic order has a rectangular conformal chart. Fix the corner correspondence and label the span side L and chord side 1.
  - Harmonic conjugates. For annuli, the annulus modulus.
  - Abelian differentials and period matrices, used only for higher-genus or global seamless maps.
- **Where it helps:**
  - The modulus L is an intrinsic aspect ratio of each patch. It supplies a target for the spanwise-to-chordwise element-count ratio when seeking near-isotropic cells.
  - The map gives orthogonal coordinates on the patch, which you can use as mesh lines.
  - The annulus modulus handles a patch around an insert or hole.
- **Reference:** Ahlfors, *Complex Analysis*; Henrici, *Applied and Computational Complex Analysis* Vol. 3 (numerical conformal mapping and quadrilateral moduli).

### 2.8 Elliptic PDE and Hodge theory (Essential: S6; Situational: global)
- **Tools:**
  - The Laplace–Beltrami equation with mixed Dirichlet–Neumann conditions.
  - Use the energy E = ∫ |∇ₛu|² dA. Set u = 0 and 1 on the inboard and outboard boundaries, with zero normal flux on the two remaining sides. For the L×1 convention, E_span = 1/L. Interchanging the side pairs gives E_chord = L.
  - Corner singularities and regularity. Harmonic 1-forms and Hodge decomposition, for global fields on a cylinder.
- **Where it helps:**
  - It is the actual computation of the patch map: two scalar solves, or one solve plus a conjugate.
  - Corner regularity theory explains slow convergence at reflex or very sharp corners and tells you where to refine.
  - Hodge theory gives a global harmonic chordwise coordinate around the closed skin.
- **Reference:** Evans, *Partial Differential Equations*; Grisvard, *Elliptic Problems in Nonsmooth Domains*.

### 2.9 Numerical analysis and FEM (Essential: S6, S7)
- **Tools:** Q1/P1 finite elements on curved surfaces, the cotangent Laplacian, Gauss quadrature on bilinear quads, a posteriori error estimates, adaptive refinement, convergence studies.
- **Where it helps:**
  - It discretises the harmonic solves directly on the existing bilinear-quad skin mesh.
  - Verification can use analytic rectangle and annulus moduli plus mesh-convergence studies, which keeps numerical verification separate from any experimental validation.
- **Reference:** Dziuk & Elliott, "Finite element methods for surface PDEs" (Acta Numerica, 2013); Wardetzky et al., "Discrete Laplace operators: no free lunch" (2007).

### 2.10 Numerical linear algebra (Essential: S6, S7, S8)
- **Tools:** sparse symmetric positive-definite solvers (Cholesky, CG with AMG or incomplete-Cholesky preconditioning), constrained least squares (KKT systems, Lagrange multipliers), eigenproblems.
- **Where it helps:**
  - It solves one sparse system per patch. It also handles LSCM-type least-squares maps and the constrained solves that pin corners or enforce seam matching.
  - Spectral conformal parameterisation uses an eigenproblem.
- **Reference:** Saad, *Iterative Methods for Sparse Linear Systems*; Davis, *Direct Methods for Sparse Linear Systems*.

### 2.11 Discrete differential geometry (Likely: S4, S6, S7)
- **Tools:**
  - Discrete curvature from angle defects.
  - Discrete exterior calculus (DEC).
  - Discrete conformal equivalence through edge-length scaling (e.g. CETM) and circle patterns.
  - Discrete holomorphic quadratic differentials.
  - Discrete Gauss–Bonnet.
- **Where it helps:**
  - It gives structure-preserving versions of the continuous tools above, so topological identities hold exactly at the discrete level. Index sums and angle-defect totals become exact.
  - Cone-metric methods flatten with prescribed cones at the structural junctions.
- **Reference:** Crane, *Discrete Differential Geometry: An Applied Introduction* (lecture notes); Springborn, Schröder & Pinkall, "Conformal equivalence of triangle meshes" (2008).

### 2.12 Quasiconformal mapping and Teichmüller theory (Likely: S7)
- **Tools:**
  - The Beltrami coefficient μ and the dilatation K = (1 + |μ|)/(1 − |μ|).
  - With modulus L and target rectangle ratio ρ = N_span/N_chord, the least possible maximum dilatation is max(L/ρ, ρ/L) when only the four corner correspondences are prescribed. It is attained by stretching in conformal rectangle coordinates. Prescribed edge nodes and interior geometry constraints can increase the distortion.
  - Quadratic differentials, which define the extremal map's trajectories.
- **Where it helps:**
  - **Distortion control:** you can map to a target aspect ratio or a matched element count while knowing the lowest distortion possible.
  - **Quality metric:** a per-element |μ| measures how far the mesh departs from conformal, and it can be related to element skew.
- **Reference:** Ahlfors, *Lectures on Quasiconformal Mappings*; Lui, Lam & Yau, "Teichmüller mapping (T-map) and its applications" (2014).

### 2.13 Calculus of variations and continuous optimisation (Likely: S6, S7)
- **Tools:**
  - Dirichlet and conformal energies, and LSCM (the Cauchy–Riemann residual).
  - ARAP and symmetric Dirichlet energies.
  - Area-distortion penalties, constrained nonlinear least squares (Gauss–Newton, Levenberg–Marquardt), barrier methods for fold-free maps.
- **Where it helps:**
  - It trades conformality against area preservation. This matters where element size must stay uniform, for example in spar caps.
  - Evaluate local orientation and global intersections on the assembled mesh. An orientation barrier can maintain positive local Jacobians from a feasible start under suitable step control. Shared-edge compatibility and global injectivity need separate checks.
- **Reference:** Lévy et al., "Least squares conformal maps" (2002); Smith & Schaefer, "Bijective parameterization with free boundaries" (2015).

### 2.14 Mixed-integer and combinatorial optimisation (Likely: S5, S8)
- **Tools:**
  - Give each shared edge one subdivision count. In a regular tensor-product block the sums along opposite logical sides must agree, including sides made of several feature segments. All incident patches use the same edge nodes in the appropriate order.
  - Integer transition functions across seams (translations and 90° rotations).
  - Cut-graph selection and cone placement as combinatorial search.
  - For the conforming shell, extend a guide or construct a shared transition block at a T-junction.
- **Where it helps:**
  - It produces a conforming quad mesh across all patches with target element sizes.
  - It makes the seams at the trailing-edge closure seamless.
- **Reference:** Bommes et al., "Integer-grid maps for reliable quad meshing" (2013); Campen et al., "Quantized global parametrization" (2015).

### 2.15 Möbius and inversive geometry (Situational: S6, S7)
- **Tools:** cross-ratios, Möbius transformations, circle patterns.
- **Where it helps:**
  - Four boundary points in a known half-plane chart determine the modulus through their cross-ratio. Four corner coordinates in XYZ alone do not determine a curved patch’s modulus.
  - It provides conformality measures that do not depend on element orientation.
- **Reference:** Needham, *Visual Complex Analysis*; Stephenson, *Introduction to Circle Packing*.

### 2.16 Metric geometry and cone metrics (Situational: S5, S7)
- **Tools:** flat metrics with cone singularities, extremal length as a metric quantity, conformal capacity.
- **Where it helps:**
  - It is the global picture of the quad layout. A quad layout is a flat metric with cones at the irregular vertices.
  - It permits comparison of candidate cone placements at structural junctions after the incident sectors and boundary conditions are known.
- **Reference:** Troyanov, "Prescribing curvature on compact surfaces with conical singularities" (1991).

### 2.17 Continuum mechanics, shell and laminate theory (Essential downstream: S9)
- **Tools:**
  - Kirchhoff–Love and Reissner–Mindlin shell kinematics.
  - Classical laminate theory (the A, B and D matrices).
  - Element distortion and warp limits.
  - Fibre-path and draping kinematics (pin-jointed net models).
  - Web–skin tie or conforming-node connections.
- **Where it helps:**
  - It turns geometric quality into analysis quality, because warp, skew and aspect ratio affect locking and accuracy.
  - It gives a consistent material orientation per patch and checks whether the layup can be draped.
- **Reference:** Reddy, *Mechanics of Laminated Composite Plates and Shells*; Bathe, *Finite Element Procedures*.

### 2.18 Supporting fields (Situational)
- **Interval arithmetic and robust computation:** guaranteed intersection topology in near-tangent events.
- **Approximation theory:** fitting the projected curves and patch boundaries back to B-splines for CAD export.
- **Statistics and uncertainty:** sensitivity of the layout to tolerances in the internal-structure positions, for example how often a small web shift flips an event type.
- **Software verification:** analytic benchmarks (rectangle, annulus and L-shaped moduli) and convergence orders.

---

## 3. Mapping topological events to the fields they need

| Event | Detection | Resolution | Fields |
|---|---|---|---|
| X crossing | Two identified traces cross on the same skin | Split both traces at their common vertex and preserve their cyclic order | 2.3, 2.4 |
| T-junction | One trace ends on another | Continue a guide or resolve the incident blocks with one shared node sequence | 2.4, 2.14 |
| Y bifurcation or merge | Three incident branches with one-sided continuation | Assign the sectors from feature identity and validate the resulting valences | 2.5, 2.6 |
| Web birth or termination | Last absent and first live cut, or last live and first absent cut | Anchor each SS/PS end at its own event. An inboard guide uses its seed x/c in each section frame, bounded by the surviving web bay | 2.3, 2.4 |
| Web reaching a root or tip | Named foot ends on a physical boundary | Share the endpoint and record the incident boundary sectors | 2.4 |
| Cap taper or drop | A boundary disappears or two identified edges meet | Preserve the authored extent and test incident face perimeters | 2.4, 2.14 |
| Closed internal loop | A cycle wholly inside a face | Provide compatible cuts or use an annular chart | 2.5, 2.7 |
| TE closure change | The two aft skin limits, cap contacts, finite face or bond change incidence | Keep each skin identity through blunt and cylindrical sections. Join boundaries where the physical section graph shares a junction | 2.3, 2.4 |
| Tangency or ambiguous projection | One-sided incidence or trace order changes, or multiple candidates survive | Retain the event bracket and side identity. Certify an intersection or leave it unresolved | 2.3, 2.18 |

---

## 4. Priority and study order

1. Construct the embedded graph and identify which boundaries constrain each outlier (§§2.3–2.5).
2. Test counts on the connected neighbourhood with its exterior, physical junctions and event corners fixed. Resolve collapsed sides before seeking a tensor-product layout (§§2.4, 2.14).
3. Rank feasible count choices on four-sided patches by modulus, target pitch and size grading. Verify quality on all touched patches (§§2.7–2.13).
4. Trial a new transition template where the count equations fail. Use cross-fields and cone metrics if several viable layouts need comparison (§§2.6, 2.16).

## 5. Suggested verification benchmarks
- A planar rectangle a×b: the modulus is a/b exactly.
- A planar annulus with radii r1 < r2: the modulus is ln(r2/r1)/(2π).
- An L-shaped quad with a reflex corner: tests the corner singularity and the convergence rate.
- A cylinder strip: its isometry to a planar rectangle gives an exact reference on a curved surface.
- A sphere or torus patch: tests behaviour under non-zero Gaussian curvature against high-resolution reference solutions.
- Synthetic blades with known event sets: check that the singularity budget balances and that event classification is correct.

## 6. BG-127 investigation on the Example 09 meshes

### Embedded graph and geometry evidence

The audit reconstructs the graph of an **existing meshed window**. It walks oriented skin edges by shared node ID, cuts at station rows, tagged skeleton edges and changes of mesh owner, and extracts a boundary cycle for each connected face. Each edge records its incident faces, any attached web or transverse member, and its physical or held trace at the inboard and outboard ends. Nodes carry XYZ, host and section arc. A web seed binds to its two identified feet. The audit retains one-sided event brackets and flags observations between rows. This construction can expose a missing geometry constraint even when the finished mesh is conforming. A pre-meshing graph will also need traces through the interior of such bays. [Investigation script](investigate_patch_graph.py)

**The 5D root wedge straddles a change in the section graph.** At 80 mm spacing the fourth-web seed at 0.025766 m has two distinct foot nodes. The 5.74° closure triangle extends from that row to 0.065683 m. Eight cap and adjacency observations share a bracket of 0.062131319–0.062132414 m inside this bay. Across that 1.10 µm span interval one end of the physical closure moves **4.800 mm** in the section plane. The other moves 0.00034 mm. On the inboard cut the terminal pressure run entering the closure operation is a cap. On the outboard cut a short skin run reaches the seam. The section builder uses the seam for a terminal cap and clips a terminal skin to the aft-face limit. [Closure construction](../../../src/implicit_geometry_kernel/blade/trailing_edge.py)

At the wedge mid-cut (0.045725 m), the centre of the triangle's section segment is **0.00185 mm from the pressure cap and 3.124 mm from the named closure**. The element gets its closure ownership from an end row. A physical trace inferred solely from that element's label would assign the wrong mid-bay boundary. The 4D root shows the same endpoint change. A second 5D pressure-side change near 1.903690 m moves the closure end 4.800 mm inside the fifth-web seed bay. These are measurements between bounded cuts. Establishing the intended continuous path requires checking how the run changes as the cap and skin meet.

### Shared-edge feasibility

The exterior edges of each two-bay window and any edges shared with non-skin members retain their existing nodes. Each eligible interior edge can gain an integer number of subdivisions. A regular block enforces equality on both opposite side pairs. A collapsed wedge or a proposed transition face enforces even perimeter as a necessary condition for an all-quad interior. Splitting an internal edge flips the parity of its two incident faces. The count solve minimises the sum of added subdivisions. It preserves existing corner locations.

| Concept and target size | Root window selected by 0.026 m | Transition window selected by 1.89 m |
|---|---|---|
| 3D PA, 80 mm | All 22 faces satisfy the fixed counts | All 22 satisfy the fixed counts |
| 4D PA, 80 mm | One odd closure face among 28. Fixed exterior precludes an all-quad fill | All 28 satisfy the fixed counts |
| 5D PA, 80 mm | Two odd closure faces among 32. Parity can be satisfied with internal splits, but retaining all current four-sided blocks makes the count solve infeasible | One odd face. The two-bay exterior needs to change or the cavity must grow |
| 5D PA, 120 mm | One odd face | Three odd faces |

In the 5D 80 mm root window, changing cap interfaces alone leaves both odd faces blocked. Seven neighbouring or odd four-sided faces were individually tried as transition faces. Exactly one choice satisfied the resulting equations. It was the **two-quad closure face** in the first bay, bounded by the suction cap edge and the held fifth-web guide (face 154 in this mesh). It required four shared-edge splits. This is a count certificate for a candidate change of layout. Positive-Jacobian elements and acceptable corner angles still require an embedded template. In particular, the existing wedge's two faceted boundary directions make a 5.74° corner. Subdividing those same rays preserves that angular restriction.

### Modulus ranking on eligible blocks

For each regular strip, split the existing quads on a consistent diagonal, refine those facets and solve two P1 surface Laplace problems. On this fixed triangulated geometry the conforming trial energies give **1/E_span,h ≤ L ≤ E_chord,h**. Use the interval to bound the ranking score max(L/ρ, ρ/L). The interval quantifies discretisation error on the selected facets. Changing the skin approximation can change the modulus.

The local trial takes two adjacent regular blocks, holds their four corners per block and common span edge, and distributes the original total number of chord columns between them. Both section rows use the same split. For each pair, the audit ranks all positive integer splits by the larger of the two blocks' upper scores. It compares the existing allocation and preferred allocation with the same equal-arc placement on the two measured section polylines. Changing those section subdivisions requires agreement with the bays on the other side of each row before integration.

On the **4D suction skin and closure**, z = 1.954668–2.030385 m, the two modulus intervals at four subdivisions per element edge were [0.23209, 0.23233] and [0.84654, 0.84921]. The preferred allocation was distinct from all nine alternatives within the energy bounds.

| Local measure | 8 skin + 3 closure columns | 9 skin + 2 closure columns |
|---|---:|---:|
| Worst block stretch score, upper estimate | 2.548 | 2.091 |
| Maximum quad aspect ratio | 2.741 | 2.211 |
| Minimum scaled Jacobian | 0.96579 | 0.96600 |
| Maximum corner skew | 15.020° | 14.975° |

The ranking persisted at eight and sixteen subdivisions and with the opposite initial diagonal. The planar rectangle reproduced both analytic energies. For a quarter-cylinder of radius 2 and span 3, both solves agreed with the exact **faceted** modulus at 2, 4 and 8 chord intervals. At 8 intervals the estimate was 0.95647, approaching the smooth value 0.95493. The 5D collapsed wedge is excluded from this ranking.

### Reproduction and next experiment

From the kernel root, run the following commands. The JSON contains the graph, event bindings, count certificates, per-pair rankings and the physical section probes. Element and face IDs refer to a particular build. Use the feature identity, side and span interval for comparisons across spacings.

```powershell
python examples/blade/09_blade_concepts/investigate_patch_graph.py bg127-graph-80.json --keys 3D-F-PA-10R 4D-F-PA-10R 5D-F-PA-10R --h 0.08 --z 0.026 1.89
python examples/blade/09_blade_concepts/investigate_patch_graph.py bg127-graph-120.json --keys 5D-F-PA-10R --h 0.12 --z 0.026 1.89
```

Section 7 tests the pressure-side cap/closure switch against two catalogue fixtures and records the consequences for the coupled count solve.

## 7. Concept-matrix qualification

BG-127 applies to every concept and to parameterised layouts. Identify a change by its incident skin, cap, web, closure or bond traces and their one-sided geometry. A concept token, web index, gallery station coordinate or face ID can reproduce a defect. None supplies a partitioning rule.

### Coverage

The audit now selects the root, tip, bays touching each event bracket or unresolved interval, and a quiet control window when available. It uses each realised mesh's station rows. An observation within the probe tolerance of a row retains that uncertainty. A physical change strictly inside a bay can be probed on both sides. Several windows may cover the same mesh face. Compact reports include corner skew, scaled Jacobian and aspect ratio by element shape. Use `--no-summary` to inspect the full patch graph and count trials.

| Fixture | Cases | Mesh spacing | Two-bay windows | Windows incompatible with the fixed counts |
|---|---:|---:|---:|---:|
| Varying Example 09 gallery, including ribbed layouts | 18 | 80 mm | 376 | 63 |
| Registered system types on the constant NACA 0024 section | 120 | 120 mm | 360 | 0 |

Each strict baseline mesh built. The constant-section quality audit also retained all mandatory rows and quadrilaterals on ordinary skin for all 120 tokens. The 63 gallery windows include intentional closure transitions. An odd face perimeter rules out an all-quad fill with its current subdivisions. Classify the physical event and inspect the actual shape metrics before treating it as a defect. The constant-section sweep varies family, web count, web orientation and anchoring. A web that drops out on that fixture must be exercised on a loft where it seeds or terminates. The gallery supplies such changes along the span.

```powershell
python examples/blade/09_blade_concepts/investigate_patch_graph.py gallery-events.json --fixture gallery --h 0.08
python examples/blade/09_blade_concepts/investigate_patch_graph.py catalogue-events.json --fixture constant --h 0.12
python examples/blade/09_blade_concepts/qualify_shell_patches.py catalogue-quality.json --fixture constant --h 0.12 --workers 4
```

### Geometry rule tested on the matrix

The mid-surface builder extends a bonded cap to the end of its skin panel when the remaining unbonded arc is shorter than the cap thickness. The 4D and 5D root brackets cross that criterion at the same **4.8 mm** cap thickness. The measured unbonded pressure-side arc increases from **4.799663 to 4.800131 mm** across the bracket. The bonded vertices retain indices 0 to 2 on the four-vertex panel. This changes which run meets the closure even though the footprint itself moves less than a micrometre. [Cap footprint construction](../../../src/implicit_geometry_kernel/blade/shell_graph_build.py)

Two isolated trials used feature incidence alone. The first kept the measured unbonded arc at shared SS/PS endpoints of the oriented section loop. It retained the existing cap treatment at same-side panel joins. At the common root bracket the pressure-side closure end then moved **0.00047 mm**. At the additional 5D transition bracket it moved **0.00089 mm**. The second trial also released held, unhinted partition-boundary lines inside the affected aft strips, keeping real boundaries and the explicit band and web-foot hints.

| Root-to-maximum-chord aft quads, 80 mm | Baseline maximum aspect | Preserve unbonded seam gap | Also release held partition lines |
|---|---:|---:|---:|
| 3D PA control | 38.01 | 38.01 | — |
| 4D PA | 59.98 | 6877.68 | 3437.96 |
| 5D PA | 59.98 | 3321.91 | 1506.26 |

The first trial generated a roughly 12 µm chord edge in both failing concepts. It was swept across approximately 80 mm in 4D and 40 mm in 5D. Releasing the held lines reduced that aspect ratio but also reduced minimum scaled Jacobian in the aft quad set from 0.897 to 0.132 in 4D and from 0.848 to 0.476 in 5D. The first trial's full constant-section qualification records matched baseline for all 120 tokens, excluding timing. The varying-loft measurements reject both changes for production.

### Next coupled trial

At each change in incidence, trace the distinct physical endpoints across the bracket and classify every nearby line as a real interface or an optional continuation. Compare the smallest physical cross-patch edge with the span edge required by the current strip. When retaining both creates a sliver, take the incident patch and its neighbours into the count solve, preserving physical traces, shared exterior nodes and element ownership. Test a transition template that can end a column or vary span pitch locally. Rank feasible four-sided blocks using modulus. A candidate must meet the existing geometric and quality checks across the touched and adjoining patches and preserve the measured quality of the stable concepts. Repeat at a second spacing and with prescribed rows before accepting a production change.
