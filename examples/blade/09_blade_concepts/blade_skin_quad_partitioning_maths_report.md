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

## 8. Local span pitch at a cap and closure

**Decision.** Reject the tested three-to-one transition. On 4D it shortened the span swept by the 12 µm edge, but inverted cells on the adjoining closure and cap. On 5D a section inside the fifth-web seed bay exposed a change in closure geometry that the two end cuts missed.

### Cavity and measurements

The trial selects a closure quad with aspect above 100 and a span edge shared with a cap in a bay touching a topology constraint or observation. This threshold screens for the thin-strip mechanism studied in §7. Each candidate is tested independently. The audit checks the two incident span-edge neighbours and requires three distinct skin quads. It splits the central strip into three and fills each side with four quads. The three parents and eleven children have the same oriented perimeter. The eight added nodes lie on named section runs. Each pair of incident run charts must agree at each new shared node.

The two interior cuts divide the integral of inverse strip width into thirds, assuming width varies linearly between the ends. The template evaluates the actual section geometry at each proposed cut. Width and span can increase or decrease in either direction. The cavity inherits the original owners and shell thicknesses. The script reports any original corner that lies off the proposed run, any missing run, and any incompatible neighbour. [Local pitch trial](trial_closure_pitch.py)

The table compares the seam-preserving mesh of §7 with the embedded trial over the **same three parents, span interval and exterior nodes**. Skew is equiangle skew (zero is ideal). Volume is the suite's faceted area times shell gauge. The neighbour ratio compares shell volumes of edge-adjacent elements, including those outside the cavity. The audit keeps a second ring when measuring the first ring so its outer edges participate. A volume change here measures a difference between discretisations of the same patch.

| Concept, target and event | Maximum aspect before → after | Maximum skew | Minimum scaled Jacobian | Maximum neighbour volume ratio | Summed cavity volume change |
|---|---:|---:|---:|---:|---:|
| 4D PA, 80 mm, root web seed | 6877.68 → 1156.43 | 0.224 → 0.997 | 0.938 → −0.056 | 21.62 → 944.92 | +16.94% |
| 4D PA, 120 mm, root web seed | 5114.30 → 872.83 | 0.230 → 0.999 | 0.935 → −0.097 | 18.49 → 794.53 | +21.70% |
| 5D PA, 80 mm, next aft web seed | 1540.47 → 27074.24 | 0.296 → 0.992 | 0.883 → −0.549 | 38.15 → 747.46 | +0.27% |
| 5D PA, 120 mm, next aft web seed | 769.72 → 4346.17 | 0.296 → 0.991 | 0.883 → −0.792 | 446.34 → 12866.84 | +1.20% |

At 80 mm on 4D, the central quad alone improved from aspect 6877.68 to 81.52. The maximum neighbour volume ratio on the untouched first ring increased from 86.79 to 534.16. On 5D, the small net cavity volume change at 80 mm concealed a 39.25% increase on the pressure-cap parent and a 28.40% decrease on the neighbouring closure parent. Each parent and each external neighbour has its own entry in the JSON.

### Where the chart breaks down

On the 5D seam trial the named closure run was 22.039 mm long at the web seed, 0.203 mm long at the first added cut and 65.573 mm long at the outboard row. At the first cut the two mapped strip edges were **0.363 µm** apart. Linear interpolation of their end widths predicted **68.873 µm**. The original section rule gives a still stronger result. At that same interior cut the named closure is absent, even though both mesh rows contain it.

The prescribed 5D production mesh shows a separate ownership handoff. A cell labelled as closure has both inboard corners on the closure at 2.100185 m. Its outboard corners at 2.181818 m lie on the pressure skin, 20.791 and 27.699 mm from the named closure. One also lies on the pressure cap. Holding all four corners and mapping the cell through a single closure run cannot represent that handoff.

The graph audit now also samples eighths of realised closure bays incident to known constraints and brackets witnessed changes in feature identity. A finite probe stencil can still miss a shorter interruption. A production transition needs the one-sided closure endpoints, the incident SS/PS runs and the continuing cap or skin at each change. That graph determines where a strip ends, where it resumes and which neighbouring face can absorb a count change. Rank regular blocks by modulus after these incidences agree.

The enhanced audit built strict automatic meshes for all 18 varying gallery concepts at 80 mm and all 120 constant-section catalogue cases at 120 mm. Against the earlier gallery inventory, the added probes found two additional named-closure exposure changes, both on 5D. The constant sections had no exposure changes. No automatic production case met the cap-adjacent closure aspect screen of 100. The geometry check still detected the interrupted ownership. The paired 3D, 4D and 5D study used both spacings, automatic and 41 prescribed rows, and both section rules (24 builds). The 3D control had no candidate in any configuration.

### Replaying the interruption as section rows

On the original 5D geometry the audit bracketed loss of the named closure at **1.88727308–1.88727423 m** and recovery at **1.89381793–1.89381908 m**. The loss is just 0.126 mm beyond the web seed. The two closure elements on the automatic mesh had maximum aspect 2.09 and minimum scaled Jacobian 0.729 while spanning this interruption. The same bay contains the 58.44° corner on the aft suction cap that misses the 60° gallery regression criterion. Include that cap in the next cavity.

![The named closure disappears about 0.13 mm beyond the fifth-web seed and resumes 6.67 mm beyond it. Both original mesh rows have a closure.](../../../docs/d/D7_bug_log/BG-127_closure_exposure.png)

The curve measures the named run at 101 equally spaced cuts and at both ends of the two event brackets. To test whole-section refinement, build the 80 mm automatic mesh, pass its realised stations back to `shell_mesh` as prescribed rows, and repeat after inserting the outboard endpoint of each bracket. Both prescribed meshes passed strict checks. Comparing the two prescribed builds controls for the change in spacing mode.

| Same original bay, 1.887148–1.924779 m | Maximum aspect before → after | Maximum skew | Minimum scaled Jacobian | Maximum neighbour volume ratio | Summed shell volume change |
|---|---:|---:|---:|---:|---:|
| All skin, including caps and closure | 24.22 → 585.33 | 0.437 → 0.594 | 0.764 → 0.595 | 6.70 → 373.48 | +0.026% |
| Named closure | 1.80 → 170.27 | 0.437 → 0.371 | 0.810 → 0.815 | 2.38 → 373.48 | −27.66% |
| Webs | 3.17 → 522.94 | 0.312 → 0.444 | 0.882 → 0.766 | 4.14 → 306.24 | +0.061% |

Placing rows at the observed changes propagated the 0.126 mm pitch to the webs. Retain the two events in the graph and trial an ownership handoff local to the incident shell faces. Its exterior should end on continuous skin or cap traces, and the web mesh should keep its existing edge sequence wherever the event does not touch it.

### Reproduction

Run the pitch trial from the kernel root. Repeat with `--h 0.12` and with `--stations 41` at each spacing. For the seam experiment, apply the supplied geometry delta in a separate checkout and run the identical commands there. The script builds a strict baseline mesh and evaluates candidate replacements in memory. The JSON includes any blocked chart and both volume measures. [Seam experiment input](preserve_seam_gap.patch)

```powershell
python examples/blade/09_blade_concepts/trial_closure_pitch.py baseline.json --h 0.08 --keys 3D-F-PA-10R 4D-F-PA-10R 5D-F-PA-10R
# In the separate experimental checkout
git apply examples/blade/09_blade_concepts/preserve_seam_gap.patch
python examples/blade/09_blade_concepts/trial_closure_pitch.py seam.json --h 0.08 --keys 3D-F-PA-10R 4D-F-PA-10R 5D-F-PA-10R
```

## 9. Map the local closure handoff

The local trial uses one section coordinate between the two feet of the aftmost web present throughout the selected window. Each end row keeps its original node sequence. At a closure loss or recovery the trial samples the section graph on both sides of the observed bracket. Where the closure disappears at finite width, its graph has an edge across the section at the event. Where a feature continues through the bracket, the trial joins mutually nearest endpoints within the travel estimated from their one-sided slopes. Each trace sample records the original run name and its arc limits. The signed-arc plots use the physical TE seam as zero.

The gallery's 80 mm automatic mesh provides reference brackets for the other three spacing and row combinations. Each mesh also undergoes its own event audit. This allows a coarser mesh to be tested at an interruption witnessed on the finer mesh. The observations come from finite section probes and the plotted event location carries the bisection uncertainty.

### Counts and placement

1. Cut out the skin between the two web feet. Follow every original exterior edge by node ID. Test the event bay and adjoining span bays, keeping the web connections and any other attached member as constraints. Compare the physical interfaces with the exterior and report any missing boundary vertex.
2. Build the faces from incident runs on both sides of each bracket. Retain bends where the sampled physical trace departs by more than the kernel's 1 mm fidelity tolerance from the line between its ends at the same span. Solve for one integer count per shared edge. Every quad-filled face needs even perimeter. Regular blocks also need equal counts on opposite sides. Release those opposite-side equations on a minimum number of transition faces when necessary. For an odd cavity, test one residual triangle on each candidate closure face after testing the all-quad exteriors.
3. Estimate the intrinsic span/chord modulus on sampled four-sided faces with the existing reciprocal Dirichlet energies. At the minimum feasible total number of shared intervals, minimise the worst upper bound on count-ratio distortion across the retained regular faces. A pair of energy bounds applies to the sampled faceted surface. Prescribed boundary nodes can impose additional distortion.
4. Place the shared-edge nodes by physical arc. Fill regular blocks with a mapped grid and other even faces by triangulating the boundary, pairing compatible triangles and constructing quads with interior nodes. For the second placement solve the boundary-constrained surface Laplace equations on refined facets and invert the two coordinates at the same logical nodes. Both placements use the same cells and exterior coordinates. A regular face can have zero interior degrees of freedom.

### Reading the checks

The trial assembles each candidate with the original exterior mesh. It checks oriented edge IDs, edge multiplicity, corner orientation in the section chart, facet orientation in 3D and intersections of candidate facets with the surrounding assembly. Physical ownership probes compare facet samples with the actual section runs. These are sampled ownership and piecewise planar intersection checks. The lifted element interiors can leave a curved interface between probes. Station rows, element ownership outside the cavity and the production shell generator retain their original definitions.

The quality table groups the cavity by physical host and cell arity, and its edge neighbours by mesh patch and arity. It reports corner skew in degrees, dimensionless skew, aspect ratio, scaled Jacobian, maximum edge-neighbour shell-volume ratio and patch volume change. The ratio uses the complete assembly. Volume means element area times the host gauge. When ownership changes, the table can contain a patch on only one side of the comparison. The JSON records blocked cavities, count choices, both placements and rejection reasons. [Per-patch table](event_map_trial/patch_quality.csv) · [Event trials](event_map_trial/event_trials.json) · [Matrix coverage](event_map_trial/qualification.csv)

Run from the kernel root. The gallery uses 80 and 120 mm, each with automatic and 41 prescribed stations. The constant-section catalogue uses 120 mm and automatic stations.

```powershell
python examples/blade/09_blade_concepts/trial_event_maps.py examples/blade/09_blade_concepts/event_map_trial --workers 4
```

### 5D interruption at 80 mm

The first automatic bay covers z = 1.887148–1.924779 m. The named closure still spans 13.405 mm from the seam toward SS immediately before loss. It spans 13.332 mm on recovery. In between, the two cap runs meet at the seam. At the ends of the bay the actual pressure and suction web-foot nodes bound five skin elements. Counting their oriented exterior gives 11 edges. The one-bay trial therefore evaluated a layout with a single closure triangle. [Original mesh, local layout and harmonic placement](event_map_trial/5D-F-PA-10R_interruption_48.png)

| 5D interruption cavity | Quads | Minimum quad scaled Jacobian | Maximum quad corner skew (°) | Maximum quad aspect | Maximum quad neighbour volume ratio |
|---|---:|---:|---:|---:|---:|
| Original | 4 | 0.8484 | 31.56 | 17.58 | 9.37 |
| Shared-edge layout | 47 | −0.0074 | 90.00 | 342.09 | 561.98 |
| Harmonic placement, identical counts | 47 | −0.0398 | 90.00 | 342.09 | 561.98 |

The counted exterior stayed fixed. The regular closure block adjacent to the loss had no interior node available to move. Repositioning the free nodes on the other faces left the limiting aspect ratio unchanged and reduced the minimum scaled Jacobian. The harmonic candidate's total shell volume increased by 0.53%. Patch-by-patch volumes and the edge-neighbour ratios expose changes hidden in that total. The sampled facet and intersection checks reject the candidate.

### Root wedge and matrix decision

On the 5D 80 mm automatic mesh, the two-bay root cavity admitted a 40-quad fill after releasing opposite-side count equality on one transition face. Its harmonic placement lowered the minimum quad scaled Jacobian from 0.931 to −0.028 and increased maximum aspect from 20.58 to 67.05. The check found three reversed facets and two intersecting element pairs. The fixed-exterior count certificate establishes combinatorial feasibility only. [Root wedge comparison](event_map_trial/5D-F-PA-10R_acute_wedge_1.png)

All 72 varying-loft meshes and 120 constant-section controls passed the baseline strict shell and junction checks. The gallery selector identified 20 event windows across 4D and 5D, counting each spacing and station configuration separately. Thirteen had no feasible tested cavity. Seven produced embedded candidates, and all seven failed the physical or quality checks. None of the 120 constant-section controls triggered this local construction. In the prescribed 5D root windows, two face maps folded during the harmonic solve. Their control positions are retained in the diagnostic comparison and the candidate is rejected.

BG-127 remains open. In the 5D interruption bay both placements produced two intersecting pairs despite having zero folded cells in the section chart. The next trial should include the incident web face where a physical ownership boundary reaches a web foot between existing nodes. Give that edge one local split shared by the cap, skin and web, fix the next unaffected web boundary, and repeat the parity and physical quality checks. The experiment has only exercised cavities bounded by a common live web and a finite set of adjacent span bays.

## 10. Split a shared web-foot edge

Run the contact experiment from the kernel root.

```powershell
python examples/blade/09_blade_concepts/trial_event_maps.py examples/blade/09_blade_concepts/web_contact_trial --split-contact --workers 6
```

The gallery trial uses the 80 mm automatic topology grid as the reference for all four mesh configurations of a concept. Each configuration supplies its own edge IDs, station rows and closure angles. The constant-section controls use their own grids. For each selected interruption and acute closure window, compare the physical owner immediately aft of each foot of the bounding web on the two one-sided section cuts. Match a change to a strictly interior point on a mesh edge using its section coordinates. Look up the edge's three incident elements by node ID. Reuse the same new node on both skin sheets and the web. The smallest accepted neighbourhood for construction must contain the event window, the contact and both adjoining faces. Multiple simultaneous contacts, missing perimeter cuts, or incompatible incident faces are recorded as blocked attempts. These observations cover changes of owner at the aft bounding web inside the selected TE windows. Tangencies that preserve owner identity and contacts at other webs require separate selectors.

Solve shared counts on the aft faces and rank the feasible regular blocks by modulus. The forward skin face and web face each have five boundary edges after the split. A quadrangulated disk with any number of interior vertices has an even boundary edge count, since four times the number of quads equals twice the number of interior edges plus the number of boundary edges. For diagnosis, fill each five-edge face with one triangle and one quad, choosing the diagonal with the better worst physical scaled Jacobian among the two orientation-preserving choices at the new node. Keep all remaining perimeter edges fixed. Verify the oriented boundary of each face and the triple incidence of both new shared edges.

### 5D at the pressure web foot

In the automatic 80 mm mesh, the cap loses 4.827 mm of arc at the web foot across a 1.15 µm observation bracket. This is a finite-width change of owner. The minimal tested cavity containing both the interruption and the contact spans 1.887148–2.000042 m. It contains 16 aft skin elements and two adjoining quads. The original aft perimeter has 16 edges, rising to 17 with the split. The candidate therefore also uses one residual closure triangle. The previous fixed-edge experiment used a smaller one-bay cavity. All baseline comparisons below use the original elements in the enlarged three-bay cavity. [Original mesh and both trial placements](web_contact_trial/5D-F-PA-10R_0.08_auto_interruption_48.png)

| Three-bay cavity, including both attached faces | Original | Shared split, arc placement | Shared split, harmonic placement |
|---|---:|---:|---:|
| Intersecting 3D element pairs | 0 | 7 | 7 |
| Folded cells in the aft chart, candidate | — | 0 | 1 |
| Minimum quad scaled Jacobian | 0.8484 | −0.9997 | −0.9997 |
| Maximum quad corner skew (°) | 31.56 | 89.99 | 90.00 |
| Maximum quad aspect ratio | 17.58 | 8,411 | 24,175 |
| Maximum edge-neighbour shell-volume ratio at a quad | 9.37 | 31,630,793 | 30,639,319 |
| Total shell volume change (%) | — | −0.082 | −0.019 |

All seven intersection pairs are between aft skin elements. The fore skin and web returned zero reversed facets and zero off-owner samples after splitting. Their remaining quads nevertheless lost quality. Minimum scaled Jacobian on the incident web quad fell from 0.977 to 0.879 and on the forward skin quad from 0.987 to 0.782. On the aft skin the harmonic candidate had six reversed facets. Its pressure-cap quad supplied the negative limiting Jacobian. Total volume sums together the triangles and quads on all three sheets. The per-patch table also separates neighbours and shows the local volume ratios. [Patch quality](web_contact_trial/patch_quality.csv) · [Element coordinates and event brackets](web_contact_trial/event_trials.json)

The 3D facet checks locate all seven pressure-cap intersections between z = 1.8871479 and 1.8872737 m, about 90 mm inboard of the shared contact. The limiting quad has three free corners and one corner on the measured boundary. Its shortest harmonic edge is 2.65 nm and both endpoints are interior nodes inserted by the transition fill. Those nodes are already nearly coincident in the arc placement. A single contact split removes the junction obstruction but cannot regularise this fill. The next isolated comparison should keep the measured cap and closure boundaries and change the connectivity on this pressure-cap face. Test a subdivision across the short span interval before pairing triangles. Measure the minimum physical edge and corner Jacobian after constructing the cells and again after harmonic placement.

### Qualification across blade concepts

All 192 strict baseline builds passed. The 18 gallery concepts used 80 and 120 mm sizes with automatic and 41 prescribed stations. The 120 constant-section controls used 120 mm with automatic stations. The selector returned 20 configuration-specific windows on 4D and 5D. It found a between-node contact in 19 windows and assembled 19 trials across 8 meshes. All 19 produced a nonpositive minimum quad scaled Jacobian and were rejected. The automatic 5D 80 mm root wedge was the one window without an embedded single-split layout. Windows from different event labels and station settings can cover the same physical contact. The 120 constant-section controls triggered no trial. [Complete matrix](web_contact_trial/qualification.csv)

| Concept | Side and bounding web | Contact z (m) | Embedded windows | Harmonic candidates with 3D intersections |
|---|---|---:|---:|---:|
| 4D-F-PA-10R | PS, shear_web_3 | 0.727152 | 7 | 7 |
| 5D-F-PA-10R | PS, shear_web_3 | 0.727152 | 5 | 3 |
| 5D-F-PA-10R | PS, shear_web_4 | 1.977519 | 6 | 6 |
| 5D-F-PA-10R | SS, shear_web_4 | 2.040238 | 1 | 1 |

In 11 embedded windows at least one harmonic face solve failed. The comparison retains the arc placement on each failed face and records the failure in the block data. 2 candidates had zero reported 3D crossings and still failed other checks. The 4D 80 mm automatic inboard control at z = 0.727152 m introduced one intersection and lowered minimum quad scaled Jacobian from 0.912 to −0.035. [4D control](web_contact_trial/4D-F-PA-10R_0.08_auto_acute_wedge_10.png)

The result applies to one shared split with the next web and forward-skin boundaries fixed. Testing the pressure-cap subdivision identified above can proceed on the automatic 5D interruption while the existing gallery and catalogue builds provide controls.

## 11. Subdivide the continuing pressure cap at closure loss

Use the first bracket of a witnessed closure interruption. Follow the actual shared edge of the ending closure and the continuing pressure cap to its event vertex. Retain the cap perimeter, the one-sided ownership boundaries, the web-foot contact and its three incident sheets. This construction requires a single unambiguous incident corner. A closure that continues through the corner does not trigger it.

A cut to an existing end-row or foot vertex introduces no hanging node. If one perimeter path between its endpoints contains `k` intervals and the cut has `d` intervals, that half has `k + d` boundary intervals. Both halves must be even. Compare a direct route with routes that first travel across the section at the loss span. Traverse the internal cut in opposite directions on the two halves and share its node IDs. Within each half, test boundary-only convex quads, fans and paired-triangle fills. Also test one additional boundary diagonal with convex quads or a fan on each side. Rank the tested layouts by their worst physical scaled Jacobian after excluding nonpositive chart corners and physical edges at or below the coincidence tolerance. This finite search gives no impossibility certificate when it finds no layout.

Embed the best available layout into the same three-sheet assembly used in section 10. Recompute physical intersections against the retained mesh, facet orientation, sampled physical ownership, angles, aspect and neighbour volume ratios. Then repeat with the cut pinned during separate harmonic solves on the two halves. A harmonic fold blocks that placement. The figures show the pressure cap in signed section arc, with a second view enlarged around closure loss. The JSON identifies any inherited harmonic fallback on the other faces.

Reproduce the four matching configurations from the kernel root with the kernel installed.

```powershell
$env:PYTHONPATH = (Resolve-Path examples).Path
python examples/blade/09_blade_concepts/trial_cap_subdivision.py examples/blade/09_blade_concepts/cap_subdivision_trial --workers 4
```

### Measured effect of the subdivision

The earlier 192-case matrix supplied four matching interruptions, all on 5D-F-PA-10R. Each strict mesh was rebuilt and the previous count allocation, contact edge, intersection count and limiting cavity Jacobian reproduced before changing its pressure cap. The automatic 80 mm cavity begins at z = 1.8871479 m. Closure loss is at z = 1.8872737 m, about 90 mm inboard of the pressure web-foot contact. The selected cut turns across the section at the event, then returns to an existing vertex on the inboard row. Its three intervals close two even subpatch perimeters. The nine resulting cap quads replace the previous 31. [Magnified event map](cap_subdivision_trial/5D-F-PA-10R_0.08_auto_48.png)

| Automatic 80 mm | Original mesh | Previous harmonic layout | Subdivision before smoothing | Subdivision after smoothing |
|---|---:|---:|---:|---:|
| Crossing pairs involving the cavity | 0 | 7 | 0 | 0 |
| Shortest physical cap edge (µm) | 2,409 | 0.00265 | 64.1 | 64.1 |
| Minimum cap scaled Jacobian | 0.880 | −0.9997 | 0.06055 | 0.06055 |
| Minimum cap corner angle (°) | 65.51 | 0.00467 | 4.25 | 4.25 |
| Maximum cap corner skew (°) | 26.53 | 90.00 | 85.75 | 85.75 |
| Maximum cap aspect | 17.58 | 24,175 | 54.91 | 54.91 |
| Maximum cap neighbour shell-volume ratio | 9.37 | 30,639,319 | 639.77 | 639.77 |
| Reversed cap facets | 0 | 6 | 0 | 0 |
| Off-owner cap facet samples | 8 | 4 | 0 | 0 |

After subdivision, the shortest cap edge equals the shortest fixed perimeter interval. Smoothing with that cut fixed leaves the cap extrema unchanged at the reported precision. The subdivision follows the pressure-cap owner through the interruption. Its volume is 41.37% below the original mesh's cap-labelled volume. The total cavity volume changes by −0.52% after smoothing. Those volumes cover different regions and the original cap has eight off-owner samples. The most elongated cavity quad is now on the closure, at aspect 342.09. [Face and cavity measurements](cap_subdivision_trial/patch_quality.csv)

| Pitch and station setting | Cap quads | Cavity crossings, previous harmonic → subdivided | Min cap Jacobian | Max cap aspect | Min cavity quad Jacobian | Reversed aft-skin facets | Cavity volume change (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 80 mm automatic | 9 | 7 → 0 | 0.06055 | 54.91 | 0.06055 | 0 | −0.52 |
| 80 mm, 41 prescribed | 7 | 9 → 0 | 0.000110 | 182.62 | −0.5673 | 11 | +13.66 |
| 120 mm automatic | 8 | 8 → 0 | 0.04442 | 92.49 | −0.1087 | 4 | +2.24 |
| 120 mm, 41 prescribed | 7 | 9 → 0 | 0.000110 | 182.62 | −0.5673 | 11 | +13.99 |

Every selected pressure cap passed the sampled owner, facet-orientation and crossing checks, both before and after smoothing. The last three configurations have inverted suction-cap quads. The prescribed-row cavities also have inverted closure quads and four off-owner samples each. On both, two neighbouring face solves folded and retained the previous arc placement. Each pressure-cap solve completed. All four layouts retain one triangle on each of the forward skin and the incident web. The acute angles, volume jumps and those odd incident perimeters keep BG-127 open. The next coupled test is recorded in the D manual. [Decision and per-patch data](cap_subdivision_trial/subdivision.json) · [D manual](../../../docs/d/D7_bug_log/BG-127_local_transition_plan.md#pressure-cap-subdivision-at-closure-loss)
