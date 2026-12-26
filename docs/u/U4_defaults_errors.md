# U4 · Numerical defaults and errors

## 1. Numerical defaults

The values the kernel uses when the caller does not give one. Each is a module
constant or a keyword default; the R document that derives its role is in the last
column. Lengths in metres, $c$ the local chord.

### Sections

| Quantity | Default | Where to change it | Derived in |
|---|---|---|---|
| Skin, web and cap thickness floors | 2.5 mm, 4 mm, 5 mm | thicknesses below a floor are raised to it | (R10.1) |
| Cap void beside a run-out | $\max(1\text{ mm},\ 0.15\,d)$, $d$ the cavity depth | `gap_min` | (R10.7) |
| Camber clip sampling budget | 1 µm, at least 33 samples | `CAMBER_CLIP_DEV_BUDGET_M` | (R10.8) |
| Flapwise web: least angle to the chord | 1° | raises below it (SG-033) | R10, Section 3.11 |
| Polygon offset | mitre joins, mitre limit 5, 16 segments per quarter circle | — | (R6.2) |
| Properties backend | `"hybrid"`: shoelace on wall polygons, quadtree for inserts; `"green"` integrates the same walls on their true curves | `SectionOptions(props_backend=...)`, `IGK_PROPS_BACKEND` | (R7.14), (R7.20) |
| Green backend corner angle | 75° | `green_section_properties(corner_deg=...)` | R7, Section 3.12 |
| Quadtree smallest leaf | $0.0015\,c$ | `quadtree_spec_for_airfoil(min_cell_size=...)` | (R7.12) |
| Quadtree refine band | $0.012\,c$, scale 1.5 | `refine_band`, `refine_band_scale` | (R7.12), [V2](../v/V2_integration_convergence.md) |
| Quadtree depth and budget | 7 levels, 150 000 leaves | `max_depth`, `max_cells` | R7, Limit 4 |

### Loft

| Quantity | Default | Where to change it | Derived in |
|---|---|---|---|
| Points per station aerofoil | 161 | `BladeGeometry(n_airfoil_points=...)` | [R2](../r/R2_aerofoils.md) |
| Chordwise sampling of `Airfoil.to_sdf`, `contour_points` and the shape operators | `"cosine"` (since 0.9.9; `"uniform"` before) | `spacing="uniform"` or `"cosine"` | (R2.23) |
| Span interpolation | `"auto"`: PCHIP where the leave-one-out check passes, linear otherwise | `span_interp` | (R3.12) |
| Leave-one-out tolerance | 0.5 % of the quantity's range | `span_rtol` | (R3.13) |
| Undersampled PCHIP law | raise `UnderSampledSpanLaw` | `span_sampling="flag"` lists it in `validate()` | R3, Section 3.8 |
| Aerofoil morph | `"auto"` | `airfoil_morph` | (R3.14) |
| Twist sense | `"nose_up"` | `twist_sense` | [R1](../r/R1_frames.md) |
| Wall reference surface | `"mid"` | `wall_reference` | [R6](../r/R6_midsurfaces_cells.md) |
| Cap edge reference | `"midplane"` | `cap_edge_reference` | (R8.7) |
| Caps and skin | stacked (separate cap walls) | `merge_cap_and_skin=True` | [decision 0004](../decisions/0004-cap-on-skin-mid-surface.md) |
| `pitch_axis` (`BladeGeometry`; `pivot_fraction` removed in 0.9.8) | none: required | | (R8.1) |

### Shell mesh

| Quantity | Default | Where to change it | Derived in |
|---|---|---|---|
| Mesher | the partition mesher (the only one since 0.9.9) | — | [U3 guide](U3_how_to/choose_a_mesher.md) |
| Target edge | none: `h` is required | `shell_mesh(h=...)` | (R9.1) |
| Sagitta tolerance $\varepsilon$ | $0.0015\,c$ | `EPS_OVER_C` | (R9.4) |
| Curvature window | $0.02\,c$ | — | (R9.5) |
| Edge grading | 0.25 per metre of arc | — | (R9.6) |
| Span bay limit | 1.25 mean chordwise edges | — | (R9.10) |
| Least edges round a skin loop | 8 (partition mesher) | — | R9, Section 3.6 |
| Least nodes in a rib or tip cell | 5 | — | (R9.12) |
| Health thresholds | fold 45°, edge over target 1.5, sheet gap $10^{-6}$ | `HealthThresholds` | [V3](../v/V3_mesh_convergence.md) |

### Environment variables

Every environment variable the kernel reads starts with `IGK_`. The old
`SECTION_GEOMETRY_` names (the package's earlier name) are still read in 0.9.15
with a `DeprecationWarning` and ignored from 0.9.18.

| Variable | Default | Effect |
|---|---|---|
| `IGK_PROFILE` | `0` | `1` turns on the section timing counters (`profiling`) |
| `IGK_PROPS_BACKEND` | `hybrid` | default property backend when `SectionOptions` gives none |
| `IGK_QT_DEPTH` | `7` | quadtree depth when the backend sizes its own tree |
| `IGK_QT_MAX_CELLS` | `150000` | quadtree cell cap |
| `IGK_QT_BAND_SCALE` | `1.5` | quadtree refinement band, as a multiple of the default |
| `IGK_REDISTANCE` | `0` | `1` re-distances the sampled SDF grid before integration |
### Randomness and compiled kernels

Every run with the same inputs and the same dependency set gives the same numbers.

- **Seeds.** The kernel draws random numbers in one place: the jitter of the
  unstructured Delaunay fill's seed points (`mesh/fill/delaunay.py`), from
  `np.random.default_rng(20261117)`, a fixed seed. Nothing reads NumPy's global random
  state or the `random` module; `tests/reproducibility/test_seeds.py` refuses a
  generator without a fixed integer seed.
- **Numba cache.** The compiled signed-distance and Delaunay kernels use
  `cache=True`, so the compile (several seconds) happens once per machine. A run that
  loads the cache gives the same numbers, bit for bit, as the run that compiled it
  (`tests/reproducibility/test_numba_cache.py`). Set `NUMBA_CACHE_DIR` to move the cache.

## 2. Errors

All of the kernel's own exceptions derive from `ValueError`, so `except ValueError`
catches every refusal; the specific class says why.

| Exception | Raised when | What to do | Module |
|---|---|---|---|
| `InfeasibleSectionGeometry` | The section cannot be built at these thicknesses: a cap deeper than its cavity, a skin that closes the section, a web with no inner skin to land on | Thinner walls, another layout, or let the step-down cascade drop webs ([R10](../r/R10_feasibility.md)) | `contract.errors` |
| `UnderSampledSpanLaw` | A PCHIP span law's stations are too sparse to trust (R3.13); the message names the quantity and the station | Add stations near that span, pass `span_interp="linear"`, or `span_sampling="flag"` | `structure.laws` |
| `StructureError` | Wall contributions do not describe a valid structure (overlapping partitions, bad priorities) | Fix the contributions it names | `structure.assembler` |
| `PartitionMeshError` | The partition mesher cannot mesh this blade: an open skin loop, or mesh lines that change order along the span (R9, Limit 1) | no fallback since 0.9.9 (the ruled mesher is gone); report the blade | `mesh.shell.partition_mesh` |
| `ShellMeshInvariantError` | `shell_mesh(..., strict=True)` or `assert_shell_mesh` found a broken invariant (R9.14); `.problems` lists them | Report it: a valid input should never break an invariant | `mesh.shell.invariants` |
| `ValueError` | An argument is out of range or inconsistent: fewer than two stations, repeated `z`, both `web_positions` and `web_offsets`, web fractions outside (0, 1), a flapwise web at 90° twist, an unknown layout key | The message names the argument | throughout |
| `DeprecationWarning` | A name or argument that will be removed in the next release ([U5](U5_stability.md)) | Follow the message; [migrating](U5_stability/migrating.md) has the table | throughout |

None of these exception classes is in the top-level namespace; import them from the
module in the last column, for example
`from implicit_geometry_kernel.structure.laws import UnderSampledSpanLaw`.
