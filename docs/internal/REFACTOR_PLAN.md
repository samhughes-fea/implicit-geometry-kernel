# Refactor and exactness plan

**Audience: internal.** Maintainer notes; not part of the library manual.

This file is the working plan for restructuring the kernel and closing its exactness
gaps. It is written so that anyone (a person or an automated workflow) can pick the work
up from the **Status** section without other context. Update the status table in the
same PR that finishes a step.

## Status (resume here)

The architecture programme is **closed**. Steps 1–8 are done; step 9 was declined.
Standing work is product/API/docs cleanup, demo ports onto the public entry points,
and parked consumer items — not a new numbered step.

The repository follows the shared development standard (from 0.9.6; since
standard 0.2.1 it is linked from the guidelines repository, not copied); the
kernel was its pilot. Changelog headings now use `## [Unreleased]` /
`## [0.9.N] - YYYY-MM-DD`.

### 0.9.x plan (after 0.9.0)

The next programme: consumers pin the kernel and the kernel ships the analysis
shell mesh. Releases stay on 0.9.x (0.9.1, 0.9.2, ...); the maintainer will not
cut 1.0.0 while the public API is still being worked out. Kernel PRs:

| Id | What | State |
|----|------|-------|
| K1 | 0.9.0 release notes, `docs/u/U5_stability/migrating.md`, 0.2 compat check | Done (#52, 0.9.1) |
| K2 | Private-data tests (`-m reference`), stable cap names at family-C stations, `pyyaml` in `[dev]` | Done (#52, 0.9.1) |
| K3 | No consumer names in the public repo; report renamed `SHELL_FE_REPLACEMENT_GAPS.md` | Done (#52, 0.9.1) |
| K4 | Pinned `ruff`/`mypy`, weekly `tool-drift` workflow | Done (#52, 0.9.1) |
| K6 | Tip closure on every blade: closes the skin shell at z/L = 1 with the polygon mesher, skin partition; `nR` counts interior ribs only | Done (#54, 0.9.2) |
| K7 | Mesh product: skin/web quads, polygonal ribs and tip, arrays with partition and thickness, no Gmsh | Done (#55, 0.9.2) |
| K8 | Leading-edge and spanwise refinement controls | Done (#56, 0.9.2) |
| K9 | windIO read on the blade's own sections: arcs by OML arc length at every z (corner to corner), per-side cap windows, two-foot webs, web span windows (BG-036) whose ends are mesh stations, tip closure on single-cell tips; station airfoils that reproduce their points (blunt corner, round end, base listed as points) | Done (#58) |
| K5 | Trimmed top-level API (deprecate first), internal docs to `docs/internal/`; still 0.9.x | **Done** — `docs/internal/`, flat mesh shims removed, rare topology helpers demoted from top-level `__all__` with root `__getattr__` warnings (0.9.x). Stay 0.9.x, no 1.0 |
| 0.9.3 | Release prep: CI green on the split `mesh/` packages (lint, mypy, fan-budget test, example runner), doc links after the `docs/internal/` move, `__version__` 0.9.3. Consumers then pin `v0.9.3` instead of the `K9` tag | Done (#78, tagged v0.9.3) |
| 0.9.4 | Hardening: CI, docs site, module split, repository rules | Merged (#79); the `v0.9.4` tag sits on the 0.9.3 commit, so its code is 0.9.3 |
| Release fixes | `release.yml`: per-tag job concurrency, every commit in a push checked, hand run finishes a release whose tag exists (#89) | In review |
| 0.9.5 | Release of #79 and #81 (docs site polish, GitHub releases, CodeQL, typing, slow-test split); flat mesh shims removed in 0.9.6 | Merged (#81, 8f11101); tag v0.9.5 made by running the `release` workflow on 8f11101, then consumers move to it |
| 0.9.6 | SG-033 flapwise twist limit, SG-034 key-point LE/TE under twist, SG-018 re-check, SG-035 web feet built on the skin (no snaps), SG-037 OML offset, flat mesh shims removed (#146), plus everything merged since 0.9.5 (partition mesher defaults, PCHIP, sub-partitions, skeleton, curved mesh, decision 0020) | Released by the release PR (`chore(release): prepare 0.9.6`); tag `v0.9.6` made by `release.yml` on merge. Consumers then move their kernel pins from commit SHAs to `v0.9.6` |
| 0.9.7 | Hygiene audit of 2026-12-03: private-name test hashed (#154), naming conventions and decision 0022 (#158), dead private code and helper shims removed (#159), ruled-strip mesher, `pivot_fraction`, `pitch_fraction` and root strip exports deprecated for removal in 0.9.8 (#160), plus the tensor-maths programme (#148 to #157) | Released by the release PR (`chore(release): prepare 0.9.7`); tag `v0.9.7` made by `release.yml` on merge. Next: 0.9.8 removes everything deprecated for it |
| 0.9.8 | Removals announced in 0.9.7: PR 1 `pivot_fraction`, `pitch_fraction`, the SG-041 0.5c fallback, `TransverseMember("tip_closure")`, root topology and strip imports, `node_frame` default orient to `"mesh"`. BG-066 fixed (a web's span window is part of the section). Then rename the remaining `pivot_fraction` names (NAMING.md) with warnings until 0.9.9 | Released by the release PR (`chore(release): prepare 0.9.8`); tag `v0.9.8` made by `release.yml` on merge. PR 1 merged (#163); BG-066 fixed (#173); the remaining `pivot_fraction` names renamed to `pitch_axis`, warning until 0.9.9 (#183). The ruled-strip mesher's removal (#171, closed, branch kept) moved to 0.9.9 by the maintainer (2026-12-03) so a consumer that needs partial-span webs can move to the partition mesher first; reopen it once that consumer has moved |
| 0.9.9 | Removals and default flips announced in 0.9.7 and 0.9.8: the ruled-strip mesher with `n_span`/`h_over_c`/`region_h`/`refine` sizing (`h` required) and `mesh.gmsh.mesh_shell`/`write_shell_msh` (clears D3); the old pitch-axis names (`pivot_fraction`, `pitch_fraction_of_chord_from_le`, `PIVOT_FRACTION_DEFAULT`); `reference_axis_frames` default `frame="rmf"`; aerofoil `spacing="cosine"` default | Released by the release PR (`chore(release): prepare 0.9.9`); tag `v0.9.9` made by `release.yml` on merge. Ruled-strip mesher removed (#208); old pitch-axis names removed and the `rmf`/`cosine` defaults flipped (#212). Also carries layer extents, mesh side, station nodes and element axes (#197), windIO layers as extents (#199), metric layer edges, host widths and partial layers (decision 0031, #217), the trailing-edge measures, shell graph and mesh, opt in (#209, #210, #211), node-position covariance (#207), chord points (#195) and the curvature contract (#205) |
| 0.9.10 / 0.9.12 | Retire the strip loft (graphify and deprecation review of 2026-12-09, maintainer decision 9 Dec, #236): `mesh.write_mid_surfaces` writes the shell mesh; `BladeGeometry.write_mid_surfaces` and the strip-only names (map_loft, locked_loft, station network, zoned topologies, template-sampled rib and tip polygons) warn in 0.9.10 and go in 0.9.12 with their tests and examples 11 and 12 (08, 09, 19 and structure 04 move to the shell mesh). The removal also takes `blade/topology/network.py`'s import of `extract`, half of the `blade`/`extract` cycle | 0.9.10 deprecations merged (#237); review cleanups R2 to R4 (unused public helpers warn for 0.9.12, dead quadtree helpers deleted, one removed-names test) merged (#249). 0.9.10 released by the release PR (`chore(release): prepare 0.9.10`, tag `v0.9.10` made by `release.yml` on merge), also carrying windIO web layer extents (#251), section-cut layer keys (#253) and the layer-extent eccentricity fix (#255). 0.9.11 released with the windIO reader fixes (`cap_id`, `skin_id`, #261; thin walls keep their gauge, #263), and the removal moved to 0.9.12. Removed for 0.9.12 (maintainer decision 12 Dec): the strip-loft names, `blade/topology/map_loft.py`, the #248 helpers, examples 11 and 12; examples 09 and structure 04 draw the shell mesh; example 19 drops its locked-resampling check (#303). 0.9.12 released by the release PR (`chore(release): prepare 0.9.12`, tag `v0.9.12` made by `release.yml` on merge), also carrying the field and probe rows TM, CR7s and CR7 to CR16 (#297, #298, #300, #302, #305) ahead of their planned 0.9.13 to 0.9.16 grouping |
| 0.9.13 / 0.9.14 | Next releases, planned 15 Dec. 0.9.13: release PR (`chore(release): prepare 0.9.13`) for everything merged since 0.9.12 (SG-045 #309, CR6 #310, #312, the #314 deprecations, #316); it moves the #314 removal target from 0.9.16 to 0.9.14 (rule 4 of the field block) and ties the `trailing_edge="medial"` default to TE5 instead of a fixed release; consumers then pin `v0.9.13`. Before 0.9.14: ASM, 1d-fem and plybook stop calling `cut_layer_assignment` (tests, examples, docs; skip guards removed). 0.9.14: CR17 removals with the consumer CI jobs green, then its release PR | 0.9.13 released by the release PR (`chore(release): prepare 0.9.13`, tag `v0.9.13` made by `release.yml` on merge), numbering chosen by the maintainer on 15 Dec; the #314 removals now say 0.9.14 and the `trailing_edge="medial"` default 0.9.15. Consumers moved off `cut_layer_assignment` (plybook, 1d-fem merged; the section model and the boundary record in review). Consumers pinned to `v0.9.13` (all five). CR9 sensitivities (#322) and the CR17 removals (#324) merged; 0.9.14 released by the release PR (`chore(release): prepare 0.9.14`, tag `v0.9.14` made by `release.yml` on merge); consumers then pin `v0.9.14`. Next: TE5 and the `trailing_edge="medial"` default in 0.9.15 |
| 0.9.15 | Trailing-edge default and the API freeze deprecations: TE5 (shapes, the V check of every regime, examples), `trailing_edge="medial"` as the default, the AF3 renames and AF4 helper deprecations (old names gone in 0.9.16), and everything else merged since 0.9.14 (provenance and the `.igk` archive, the reproducibility rows, the robustness and tensor rows RB1 to RB13, the section and layered solid meshes SR1 to SR7). Consumers then pin `v0.9.15` and move off the deprecated and deep import paths | Released by the release PR (`chore(release): prepare 0.9.15`, tag `v0.9.15` made by `release.yml` on merge). TE5 merged (#413); the default flipped with BG-111 to BG-114 fixed (#418; BG-115 open); layered solid merged (#416). `requirements/releases/0.9.15.txt` written. Consumer pins and import moves follow |
| 0.9.16 | Fibre rules on layer extents and per-element layer angles (decision 0051, W7, #421), the solid mesh rows SR1 and SR7 to SR12 (#417, #424, #426), every example in CI (#423, #425, #427), the BG-122 fix (#433). The 0.9.15 deprecations stay one more release (maintainer decision 18 Dec) | Released by the release PR (`chore(release): prepare 0.9.16`, tag `v0.9.16` made by `release.yml` on merge). `requirements/releases/0.9.16.txt` written. Removals of the AF3 names, AF4 helpers, `SECTION_GEOMETRY_*` and `classify_trailing_edge` moved to 0.9.17, then to 0.9.18 (see 0.9.17); shell-fem then pins `v0.9.16` for R6 |
| 0.9.17 | The laminate frame E of the shell mesh from the axis tangent (decision 0044, #440, labelled `breaking`), every span event a row of the shell mesh (decision 0052 rule 3, #450), the layered-solid rows of SR7 since 0.9.16 (#357), the fixes BG-115 to BG-120, BG-125 and CF-006. The 0.9.15 deprecations stay one more release (maintainer decision 22 Dec) | Released by the release PR (`chore(release): prepare 0.9.17`, tag `v0.9.17` made by `release.yml` on merge). `requirements/releases/0.9.17.txt` written. Removals of the AF3 names, AF4 helpers, `SECTION_GEOMETRY_*` and `classify_trailing_edge` now in 0.9.18; shell-fem and plybook then pin `v0.9.17` for the bent-axis material axis (shell-fem #185) |
| 0.9.18 | The announced removals (the AF3 old names, the AF4 internal-tier helpers, the `SECTION_GEOMETRY_*` environment variables, `classify_trailing_edge`), the shape-derivative rows LV0 to LV6a (decisions 0055, 0056), the shell sizing contract met on every catalogue layout (SS3 to SS10), the solid mesher's prisms under five-node shell elements (SR13) and its phase 0 sweep, the Gmsh solid benchmark (L10, #560), fibre angles on section cuts (#554), spar caps read from windIO with cap bonds and the section solid mesh on published blades (#598), a shell element carrying every partition it covers (#604), and the fixes since 0.9.17 | Released by the release PR (`chore(release): prepare 0.9.18`, tag `v0.9.18` made by `release.yml` on merge). `requirements/releases/0.9.18.txt` written |
| 0.9.19 | The removal of the five old names of the thin-wall integrals (announced in 0.9.18); shell mesh rows and edge sizes graded along the span (#625); the blunt-nose fold fix and trailing-edge skin materials (#608); BG-220 (#614), BG-229 (#621), BG-239 (#627); regions the same on every GEOS (BG-225, BG-230, #617); the windIO widths beside a blunt trailing edge and layer ends (BG-226, BG-227, #618); three coverage shards (#609) | Released by the release PR (`chore(release): prepare 0.9.19`, tag `v0.9.19` made by `release.yml` on merge). `requirements/releases/0.9.19.txt` written |
| Manual | Docs as U, R, V, D manuals (issue #90): PR 1 restructure, R0 notation and bibliography, R1 frames; then R2–R3, R4–R6, R7–R10, V, U, D. Plan: issue #90 | PR 1 merged (#91); PR 2 (R2 aerofoils, R3 span laws) merged (#115); PR 3 (R4 SDF and CSG, R5 section layout, R6 mid-surfaces and cells) merged; PR 4 (R7 properties, R8 loft and members, R9 shell mesh, R10 feasibility) merged (#123); IN-001, BG-058 to BG-061 and SG-038 to SG-041 logged from it, fixed in a separate PR (#124); PR 5 (V1 to V6) merged (#131), BG-063 to BG-065 logged from it and fixed in a separate PR (ruled mesher on the mid ring, exact sheet test, TE ridge not a fold); PR 6 (U0, U1, U4 defaults and errors, U6, choose a shell mesher) merged (#134); PR 7 (D1 traced call, D3 testing, D7 bug index, D9 feature log, D10 tracker) merged (#136). CF-004 fixed in #93. BG-055 to BG-057 logged from R2–R3, fixed in #118. SD-001 to SD-004 logged from R4, fixed in a separate PR (#122) |
| Manual: field and jet | Theory and contracts for the blade field, section jet and shell mesh (API review of 15 Dec, F step 4, G4, G5, Limitations; issue #330): R11 blade field and probe, R12 frames and rates on SO(3)/SE(3), R13 sensitivities and uncertainty with derivative error control, a posteriori error estimates, U8 on the jet and mesh arrays with a U7 field guide, Parameters/Returns for the stable tier with a docstring linter, a Limitations chapter | R11 merged (#335); R12, R13 and derivative error control merged (#351); mesh geometric error, U8 with the U7 field guide, and V8 Limitations merged (#365); stable-tier docstring check in review (#375), 11 baseline lines left, all on the long frame names removed in 0.9.16 |
| Docs coverage | Docs site covers every module and public name (#327): D11 module map written from the source with a staleness test (PR 1); U7 guides for `mesh`, `plotting`, `geos`, `contract`, `tolerance`, missing docstrings, stale names on live pages (PR 2); findings list of feature gaps and deprecate/delete candidates for the maintainer | PR 1 and 2 merged (#328). Findings: A deletions in the follow-up PR (A5 `properties_report` kept: `SectionPropertiesReport` has callers); C1 windIO default and D public doors next |
| Worked examples | Review of 18 Dec: every example runs in CI, numbered examples import public names only, catalogue and README hygiene, then new examples for the field and jet (R11), curved-axis cuts, design derivatives (R13), topology along the span, fibre paths, layer extents, typed tensors (R12), provenance and the archive, shell-mesh outputs and V7. PR 1: empty the `run_examples.py` skip list; PR 2: public-import check; PR 3: hygiene; PR 4 on: new examples | PR 1 (skip list empty: the insert-residual demo removed, `quadtree_union_mesh.py` two layouts by default) #423 in review. PR 2 (`tests/test_example_imports.py`; 86 marked internal names in R and V checks, ceiling only falls) and PR 3 (`tests/test_examples_catalogue.py`, catalogue rows, figures for blade 06 and 07, embeds) ready after #423. PR 4: blade/28 field and probe (BG-116 logged), blade/29 curved-axis sections, blade/30 design derivatives (BG-117 logged), blade/31 topology along the span (BG-118, BG-119 logged), blade/32 fibre paths, structure/05 layer extents, frames/03 rotations and typed tensors (CF-006 logged), blade/33 provenance and archive (BG-120 logged), blade/34 shell mesh outputs, blade/35 manufactured solutions and an independent integrator (V7) |
| Research record (API review G1/G2/G4) | Kernel API review of 15 Dec, research-grade gaps (decision 0047). PR 1: one `Provenance` record (versions, git, dependencies with GEOS, tolerance set, `SECTION_GEOMETRY_*` settings, inputs digest, events) on `ShellMesh`, `SectionJet` and `SectionGeometryResult` and in every file writer; `ruled` mesher fallback fixed (BG-103); environment settings and fallbacks emit events (#340, #343). PR 2: `implicit_geometry_kernel.archive`, a versioned `.igk` zip (JSON manifest + `.npy`) with `save` / `load`, blade recipe (windIO blades by their document), field stations, mesh as built, jets as data, round-trip tests, U8 schema section. PR 3: events at the cap feasibility clamp, the windIO pitch-axis clip and the trailing-edge closure threshold, with a per-rule cap; more sites (near-circle test, fixed bands, bare tolerance literals) as follow-ups | PR 1 merged (#343); PR 2 merged (#354); PR 3 merged (#370) |
| L1 | Decisions 0014 (smooth authored laws, PCHIP with a station-density check, t = f(s, z)), 0015 (partition mesher), 0016 (property-only sub-partitions), 0017 (analytic surface derivatives); issues #95, #96, #97, #98 | Done (#99) |
| L2 | `PchipLaw` and `span_interp="pchip"` (opt-in), leave-one-out station-density check that refuses or flags under-sampled inputs (#95) | Done (#100) |
| L3 | `ThicknessField(t, z)` per partition, per-node thickness on `ShellMesh` (#95) | Done (#101) |
| L2b | The aerofoil itself smooth along the span: `airfoil_morph="pchip"` (opt-in), PCHIP through all stations at each chord sample, C1 in z, stations exact, no overshoot; station t/c and TE gaps under the leave-one-out check (R3.20). Closes #95 with L2, L3, L7 | Done (#144) |
| L4 | Tagged `Skeleton` view of the shell graph, normalised t per partition (#96) | Done (#101). Skeleton on the mesh: `ShellMesh.skeleton` (`SkeletonLine`: key, kind, member, node id per station, held flag) from the partition mesher, `skeleton.csv`, and `check_skeleton` in the strict gate and fuzzer (#130). Joint angles along each junction: `blade.joint_angles` (in-plane phi, 3D dihedral from patch tangents, web roll) and `joint_issues` (#132). Per-node surface frame `mesh.shell.fields.node_frame` (#133). Geometry digest in `provenance()` and provenance in every export (#135). The adopted items of the 2026-11-22 review are all done. Junction sizing from phi: done with junction refinement (L6) |
| L5 | Generic `SubPartition` in `structure/`; caps re-expressed with goldens unchanged; then flanges, web foot, wedge (#97) | Done (#103, #143): `SubPartition` bands (t window, optional z window, thickness number, law or field, eccentricity vector), overlap check, `ShellGraph.cap_sub_partitions()`, `assign_sub_partitions` on the shell mesh with a straddle flag. Mesh lines at band edges in t (L6, #104). Done (#143): span-window ends are mesh stations and band lines are held outside their window, so no element straddles a band; `t_range` ends may be span laws (a band of constant width in metres); `blade.foot_sub_partitions` builds bond flanges, web feet and wedges (acute side) at every web foot, sized in metres (R9.17). Still to do: nothing for 0016 itself; promoted ply-drop and LE-protection builders only if a consumer asks |
| L4b | Smooth section curves (C2 spline through given points, or CST) with the station-density check; analytic patch derivatives x_t, x_z, x_tt, x_tz, x_zz, normal, principal curvatures, signed-distance gradient and Hessian (#98) | Done (#102, this PR): `PartitionPatch` x(t, z) with analytic x_t, x_z, x_tt, x_tz, x_zz, normal, principal curvatures, kind tags and Newton closest point (#102). Smooth section curves: `sdf.SmoothCurve` (C2 spline through given points by chord length, chord-inserted points ignored, split at corners) with the leave-one-out check (R4.34); signed-distance gradient and Hessian for curves and patches (`distance_hessian`, `SmoothCurve.distance`, `PartitionPatch.distance`, R4.33); opt-in `section_curve="spline"` on the partition mesher puts station nodes on the smooth curves and solves each web foot onto both curves by Newton on the two distance fields (`intersect_fields`, R9.18), with `check_junctions` measured on the same curves. CST as a section-curve form is not needed: CST aerofoils already come in as dense points (`Airfoil.cst`). Next: smooth curves along the span (bays are still ruled) only if a consumer asks |
| L6 | `shell_mesh(method="partition")` beside the ruled-strip mesher, compared in CI; terminations as transition bands; junction nodes by Newton on both stacked distance fields, with an on-both-surfaces invariant (#96, #98) | Part done (#104, #105): `partition_mesh` / `shell_mesh(method="partition")` for constant topology and a closed loop, skin and webs, nodes shared by skeleton identity, mesh lines at web feet and band edges, compared with the ruled-strip mesh in tests; rib and tip-closure triangle fills on the station nodes (#105); `method="auto"` falls back to the ruled-strip mesher where the partition mesher refuses (#106). Skin node spacing follows section curvature (sagitta rule, graded) and span stations follow the skin edge (#114). Reversed loop partitions (three-web layouts) and loft trailing edge for web normals (#117). Webs that end mid-span, with the cap edge moving to the next web, on constant loop mesh lines (#120). Terminations on persistent mesh lines decided (ADR 0018); skin partitions that appear, vanish or renumber, and cap edges crossing web feet (#125): 230 of 234 feasible catalogue layouts on two test blades mesh. Held lines carried station by station, stringers meshed as surface `stringer`, BG-062 fixed (#126): all 234 mesh. Junction invariant `check_junctions` (every station foot on both mid-lines, run by `strict=True` and the fuzzer) (#127); every node row is a cut, so feet already lie on both to about 1e-15 m and there are no nodes between stations to solve for. Junction refinement (`junction_refine`, R9.16): the chordwise edge at every real web foot capped at r h max(sin phi, 0.25) from the foot's joint angle and graded away, on the skin either side and on the web; off by default (#139). Still to do: optional count-changing coarsening per 0018 |
| L6b | Nodal and element curvature (k1, k2, theta) and kind tags on `ShellMesh`; kind by construction with exact zeros, computed curvature checked against the tag (#98) | Done (#102, #105): element curvature and kind (`element_curvature`); nodal values per partition (`node_curvature`), evaluated at each node's own (t, z) |
| L7 | Flagged release: PCHIP default for authored blades, partition mesher default, goldens re-baselined (#95, #96) | Done (#113, maintainer's approval 2026-11-24): `span_interp="auto"` (PCHIP per law where the leave-one-out check passes, linear otherwise; `from_section` linear) and `shell_mesh(method="auto")` (partition mesher when sized by `h` alone, ruled-strip fallback) are the defaults; golden numbers unchanged, so no re-baseline was needed. Ruled-strip mesher kept for one more release |
| L8 | Alongside items from the 2026-11-22 review: mesh provenance (`ShellMesh.digest`, `provenance`), shell-mesh benchmark and binary VTU, junction mode B (one foot plus angle), strict invariant gate and property fuzzer | Done (#107, #109, #110, #111): provenance; binary VTU and `scripts/bench_shell_mesh.py`; junction mode B (`web_tilt_anchor`); strict gate (`check_shell_mesh`, `shell_mesh(strict=True)`) and Hypothesis fuzzer |
| L9 | Gmsh benchmark wrapper (decision 0019): `mesh.gmsh` supported, not deprecated; next, mesh the partition mesher's own partitions and station rings with Gmsh and add a Gmsh row to `scripts/bench_shell_mesh.py`, so the comparison is like for like (the wrapper still meshes the older template strips) | Done: decision 0019, deprecation warnings dropped, scope docs updated; `mesh.gmsh.mesh_partitions` meshes the partition mesher's partitions (station rings split at the skeleton lines, one smooth loft per partition piece between rib stations, rib and tip faces) and `scripts/bench_shell_mesh.py` has a `gmsh` row |
| L10 | Solid geometry for benchmarks (decision 0032, issue #228): `SectionCut.solid_regions()` (constructive polygons in the blade frame, keyed by partition and sub-partition), `mesh.gmsh.section_solid_mesh(cut, h)`, then blade or span-range solid volumes only if a 3D check is needed; consumers move their solid section builders to `solid_regions()` | Benchmark done: `SectionCut.solid_regions()` (CR6), keyed by partition with layer keys; `mesh.gmsh.section_solid_mesh` and `mesh.gmsh.span_solid_mesh` (regions joined along the span, tetrahedra), `scripts/bench_solid_mesh.py`, V7 Section 3 and `tests/validation/test_gmsh_solid_meshes.py`; it found BG-155 to BG-157. Left: sub-partition keys (foot bands, joints), consumers' own builders |
| P1 | Shell-mesh speed (API review of 15 Dec, section E; issue #334), golden numbers and mesh digests unchanged: P1a GEOS WKB rings by `np.frombuffer` and vectorised point-to-polyline distances; P1b cap feasibility clamp reads the inner surface without a grid SDF per cap; P1c shell graph reuses the section's own polygons; P1d Numba cache for every compiled kernel; P1e station cuts built in parallel (opt in) | Done: P1a (#339); P1b and P1c (#352); P1d (every Numba kernel `cache=True`, guarded by a test; U1 and U6 say how to keep the cache in CI) and P1e (`shell_mesh(workers=)`) (#368). Bench blade at h=0.04: about 15.2 s to 9.7 s serial, 6.4 s with `workers=4` |

#### Direction roadmap (W, 2026-12-03)

Maintainer decision (3 Dec): execute the roadmap of the direction review
(https://claude.ai/artifact/ERxKAuyMXhCLmDWioTP8BM). Three waves, all on 0.9.x.
The BG-066 fix, the ruled-mesher removal and the `pitch_axis` renames stay with the
hygiene work (0.9.8 row above).

| Id | What | State |
|----|------|-------|
| W1 | One owning station per shell element: thickness, eccentricity and stack from the bay root, `ShellMesh.owner_z`, strict-gate check (BG-067, consumer gap G23) | Done (#174) |
| W2 | API snapshot over every public subpackage; optional parameters may be added without failing it | Done (#179) |
| W3 | Docs: identity line in README and SCOPE, the dependency picture as a hub (the materials package does not import the kernel), tracker refresh | Done (#179) |
| W4 | Element Jacobian quality: scaled Jacobian and condition number at corners and Gauss points, linear and curved elements, in the strict gate and the Gmsh benchmark | Done (#177; rows D1-D3) |
| W5 | Curved-axis blades: sections normal to a space-curve reference axis (new decision), rotation-minimising frames, SO(3) log/exp interpolation of station frames | Decision 0024 in #176; frames follow as its C1 |
| W6 | Tolerance propagation: first-order covariance of geometric quantities through the T4 sensitivities, Monte Carlo check in V | Done for section properties (#178: `section.properties.tolerance`, R7.22, V2 Section 3.6) and for node positions (`mesh.shell.tolerance.node_position_covariance` through the frozen-topology node Jacobian and `blade.parameters`, R9.22) |
| W7 | Fibre geometry: geodesic and fixed-angle paths on the loft, per-element fibre angle fields; drape mechanics stay downstream | Paths done (#180, #405). Per-element angles: fibre rules on `LayerExtent` and `ShellMesh.layer_angles` (decision 0051, #289). Done: angles per cut segment and point (`CutLayerAssignment.layer_angles`, `PointLayers.layer_angles`) and tows that cross partition edges (#289) |

#### Tensor programme (T, 2026-12-02)

Maintainer decision (2 Dec): build the five tensor-maths ideas in this order,
geometry only. The investigation, the maths and the measured numbers are in the
plan doc https://claude.ai/artifact/1cRbz5Pz47r1GkjYJpgk1d. Smooth section
curves and the signed-distance Hessian stay in row L4b; the rows below build on
that curve rather than duplicate it.

| Id | What | State |
|----|------|-------|
| T0 | Fast patch evaluation: vectorised `PartitionPatch.derivatives_many` / `surface_many`, one spline operator across t, PCHIP rows evaluated together, shell graph cached per cut; field helpers evaluate a partition in one call | Done (#148) |
| T1 | Surface tensors: `SurfaceTensors` (first and second fundamental forms, shape operator, H, K, area element) at nodes, centroids and Gauss points of the curved mesh; offset view through the shifter (outer mould line, cap mid-plane); patch-area and Gauss-Bonnet invariants | Done (#150: tensors, Gauss-point sampling, offsets, `area`, `gauss_bonnet`, `area_report`) |
| T2 | Geometric frames: frame normals oriented to the mesh, reference frames by projecting a global axis (fallback axis on ribs), shared nodal directors, seam rotation check; reference-axis frame and its Darboux vector (initial curvature and twist) | Done (#151: `mesh.shell.frames`, `blade.reference_axis_frames`; `node_frame` default orient deprecated, becomes `"mesh"` in 0.9.8 (#156)). Handedness of B fixed and the swapped-order map for vectors and pseudo-vectors added (CF-005, decision 0025) |
| T3 | Exact section tensors: Green's-theorem moments over smooth curves (exact per cubic segment), `SecondMomentTensor` with principal values and axes, `backend="exact"`, thin-wall tensors and Bredt geometric constants | Done (#152; `integration.green`: spline Green's moments, `SecondMomentTensor`, `thin_wall_tensors`). `ClosedSpline` builds on L4b's `SmoothCurve`, split at corners. Backend `"green"` (decision 0023): label boundaries tagged as arcs or cuts against the recorded aerofoil offsets, integrated on the spline's parallel curves (#164); corner angle 75 degrees so a coarse leading edge stays smooth (#166). Leading-edge limit: opt-in cosine outline sampling `spacing="cosine"`, default flips in 0.9.9 (maintainer decision 3 Dec; #167) |
| T4 | Shape sensitivities: normal velocity from the SDF, Hadamard derivatives of area, centroid and second moments, frozen-topology shell meshing, node Jacobians, named differentiable parameters | Done (#153: `sdf.analysis.sensitivity.shape_velocity`, `integration.green.moment_sensitivity`, `tensor_sensitivity`, `mesh.shell.morph.morph_mesh`, `node_jacobian`; frozen topology by morphing instead of a mesher option). Named parameters: `blade.parameters` (`with_parameter`, `blade_family`, thicknesses and station fields) (#157). Section sensitivities through clipped labels: `section.properties.green.section_property_sensitivity`, Hadamard on the green backend's tagged boundaries (#165) |
| T5 | Metric-tensor sizing: curvature metric from the second fundamental form with an isotropic cap and an aspect bound, metric-quality column, metric-driven chordwise measure, local span refinement at the leading edge (new decision) | Done (#155; `mesh.shell.sizing.curvature_metric`, `metric_quality`; at h = 0.1 on the benchmark blade the partition mesh has metric aspect 3.3 max against Gmsh's 6.3, though its raw aspect is 8.1 against 3.4). Sam decided 2026-12-02: measure only; no local span refinement (it would break "every node row is a station cut", ADR 0015, 0018) and no metric-driven measure for now |

#### Mesh trust (direction review, 2026-12-03)

| Id | What | State |
|----|------|-------|
| D1 | Element Jacobian quality (idea 4): scaled Jacobian and condition number of the target-normalised Jacobian (R9.21) for 3-node, 4-node and polygon elements and the curved 6- and 8-node elements; `element_quality` columns, rollup, strict gate (`check_shell_mesh`, new `check_quadratic_shell_mesh`, `quadratic_shell_mesh(strict=True)`), fuzzer, benchmark row, V3 thresholds | Done (#177) |
| D2 | Partition mesher's rib and tip triangles at the leading edge: linear scaled Jacobian 0.35 (Verdict acceptable 0.5), and 0.03 when curved. The nose skin nodes sit at the sagitta edge, far closer than the fill's interior spacing h, so the fill makes flat ears of three consecutive nose nodes (V3 3.4); the ruled fill keeps 0.57. Grade the fill's interior points to the boundary spacing | Done: the fill grades its seeds from dense ring nodes; worst triangle 0.52 to 0.58, linear and curved (V3 3.4) |
| D3 | The curved gate on ruled-strip meshes: on a 5D-F-LE-0R NACA 0012 blade (root 1.31 m, taper 0.5, length 2 m, h = 0.38 m, `method="ruled"`) four 8-node cap quads turn inside out (scaled Jacobian -0.996): their corners sit off the cap patch's t, so `quadratic_shell_mesh` puts mid-side nodes up to 0.10 m away. The partition mesh of the same blade passes. Gone with the ruled mesher in 0.9.9 | Done (ruled-strip mesher removed, 0.9.9) |

#### Curved-axis blades (C, decision 0024, 2026-12-03)

Wave 2 of the 2026-12-03 direction review: sections normal to a curved reference
axis, rotation-minimising frames, SO(3) interpolation of frame-valued inputs.
Accepted as [decision 0024](../decisions/0024-sections-normal-to-a-curved-axis.md)
(maintainer, 3 Dec: "Accept as drafted"); prototype `scripts/prototypes/curved_axis_cuts.py`.

| Id | What | State |
|----|------|-------|
| C1 | Reference-axis object: C1 check of the offset law, arc length, analytic tangent and curvature, RMF + twist frames, analytic Darboux vector; `reference_axis_frames(frame=...)` through a deprecation cycle | Done: `blade.reference_axis` / `ReferenceAxis` (R8.26, R8.27), `frame="rmf"`; leaving `frame` out warns, default flips to `"rmf"` in 0.9.9 |
| C2 | Opt-in normal cut (`section_normal_at`, name to settle) by re-slicing the outer mould line through the unchanged 2-D builder; refusals for a linear axis or too small a radius; V check against `section_at` on a straight blade | Done: `BladeGeometry.section_normal_at` / `blade.section_normal_at` returning `NormalSectionCut` (R8.28); the builder split out as `_build_cut`; refuses a non-C1 axis, a plane leaving the blade, or a ruling met twice; equals `section_at` on a straight axis to 1e-12 |
| C3 | Consumers adopt normal cuts (BeamDyn export, beam initial curvature), after the trailing-edge pinch is reopened | Consumer repositories; after C2 and TE3 (decision 0030). Absorbed by CR12 (the `plane` argument of `probe`) |

#### Trailing edge (TE, decision 0030, 2026-12-05)

The deferred trailing-edge pinch, reopened by the maintainer: one treatment for the
sweep from root cylinders through flatbacks and thin blunt faces to sharp trailing
edges. Accepted as [decision 0030](../decisions/0030-trailing-edge-treatment.md)
(maintainer, 5 Dec: one centre-line bond shell, a closure partition on every aft
face); prototype `scripts/prototypes/trailing_edge_treatment.py`.

| Id | What | State |
|----|------|-------|
| TE1 | Medial axis of the aft section, local thickness `h(s)`, stacks' meeting point, aft-facing arc, bond length and closure height per station; V document | Done: `blade.trailing_edge_measures` / `trailing_edge_measures_of_surfaces` / `trailing_edge_crossings` (`TrailingEdgeMeasures`, R6.18–R6.21, V1 3.6); the mid-line is chord-normal, $O(y_m'^2)$ from the medial axis. Deprecating `te_blunt_eps` and the blunt flag moves to TE2, where their replacement is used |
| TE2 | Bond branch and `trailing_edge_closure` partition on `shell_graph()` / `mid_surface()`, node fields `h` and available depth, opt-in `trailing_edge="medial"` | Done on `shell_graph()`: `BladeGeometry(trailing_edge="medial", trailing_edge_depth=)`, closure partition, `trailing_edge_bond` branch with `ShellRun.node_thickness_m`, `ShellRun.available_depth_m`; the meshers refuse it until TE3. `mid_surface()` and the section walls are unchanged. Deprecating `te_blunt_eps` and the blunt flag moves to TE3, where the mesher stops using them |
| TE3 | Partition mesher: bond strip, closure partition, one changeover bay per crossing, health checks for the Y junction, fuzzer over the regimes | Done: R9 Section 3.18. Closure counted per station and zipped where its count changes (a root cylinder's aft arc grades down to one element), triangles on the trailing-edge vertex in the changeover bay, bond strip as surface `trailing_edge_bond` with per-element thickness, three new hard invariants, curved bond edges follow the junction, fuzzer `test_fuzz_medial_regimes_pass_the_gate` (cylinder, flatback, blunt, thin blunt, sharp). The ADR's minimum closure height and bond length come with TE3a. Deprecating `te_blunt_eps` and the blunt flag moves to TE5: the default `"pinch"` still uses them until it flips |
| TE3a | Amendment 1 of 0030: shapes cylindrical, blunt (round), truncated; no structure thinner than `2 t_ply` (`BladeGeometry(trailing_edge_ply_thickness=)`, default 1 mm) | Done: R6.22, the bond stops at the truncation point and a face lower than `2 t_ply` is no closure; the OML is unchanged and golden numbers too |
| TE4 | windIO reader places TE layers on the bond and closure hosts (0028) | To do |
| TE5 | V check against the exact solid in every regime, including the sliver lost behind the truncation point; examples; `classify_trailing_edge` reports the three shapes and the regime from the measures, deprecated with `te_blunt_eps`; default flips one release later with golden numbers | Done: V check of every regime against the exact solid (`tests/blade/test_trailing_edge_v_check.py`, V1 3.6), the sliver behind the truncation point (R6.24), `TrailingEdgeMeasures.structure_shape` (R6.23), example `blade/23_trailing_edge_shapes` (Figure R6.2); `extract.classify_trailing_edge` and the blunt-flag helpers of `blade.topology` deprecated (removed in 0.9.18, #555). The `trailing_edge="medial"` default flipped for 0.9.15 (golden numbers unchanged; BG-111 to BG-113 fixed on the way) |

#### Reference blades and new designs (F, decision 0033, 2026-12-09)

One canonical blade behind two doors (readers and authored inputs), eight rules
([decision 0033](../decisions/0033-one-blade-two-doors.md)). Tracking issue #233.

| Id | What | State |
|----|------|-------|
| F0 | Decision 0033 | Done (#234) |
| F1 | Trailing-edge chain: TE3 (#211), amendment 1 (#231), TE4, TE5 | TE3 and amendment 1 in review; TE4, TE5 to do |
| F2 | Open fixes: cap slivers (#227), C2 reference-axis offsets (#220) | In review |
| F3 | Import report and windIO arc convention: detect from metric evidence, place under it, report it (#232) | Done (#235) |
| F4 | Feasibility margins as an interface; a mesh bay that would fold is refined or refused | Done: signed margins `blade.feasibility_margins` (#238); a curved mesh that folds warns with its margin (#239). Every fold found came from the pinch trailing edge, so its cure is the TE5 default flip, not bay refinement |
| F5 | Reference-blade acceptance suite: per published blade, expected import report, section values against published ones, mesh invariants; reads the private checkout, skips without it | To do |
| F6 | Topology signature: whether two blades share partitions, crossings and counts | To do |
| F7 | Imported blade as a starting design: CST fit within a stated tolerance, span-table values as parameters, round trip | To do |

#### Canonical representations (CR, decisions 0035 to 0040, 2026-12-12)

One description per quantity, a unique split into parts, and a closure check that the
parts add back to the whole. Decisions accepted by the maintainer on 2026-12-12; closure
checks in `tests/canonical/` (#283). Issue #282. Implementation order: CR1, CR2, CR3, then CR4 to CR6.

| Id | What | State |
|----|------|-------|
| CR1 | One twist (measured in the normal plane) and one exchange frame; frame rates carry prebend, presweep and pretwist (0035) | Done: `frames()` and `k3` take the section twist, `ReferenceAxis.section_twist` / `section_twist_rate` (BG-100 fixed). Feeds G33 (#244) |
| CR2 | Position through the wall `X(s, t, n)`; layers are `n` intervals; eccentricity derived (0036) | Done: `mesh.layer_intervals`, `CutLayerAssignment.intervals`, per-point `blade.point_layers` |
| CR3 | One arc length in metres around the section; `t`, insets and windIO arcs derived (0037) | Done: `ShellGraph.arc_intervals()` |
| CR4 | Mesh nodes carry (partition, station, arc position) (0038) | Done: `ShellMesh.node_host`, `node_arc`, `mesh.node_parameters` |
| CR5 | Topology signature as a step function of span; events with positions (0039) | Done: `blade.topology_signature`, `blade.topology_events` (events carry `z`, runs only); drop keys from `structure.drop_stations(..., keys=True)` |
| CR6 | Trailing-edge regions tile their zone (0040) | Done: `SectionCut.solid_regions()` / `blade.solid_regions`; the regions tile the section's material and the treatment is its own region |

#### Section probe and one blade field (CR7 to CR18, proposed decisions 0041 to 0046, 2026-12-12)

From the generalisation-gap audit after 0035 to 0040 (gaps G1 to G16 in the audit). A
section is a probe of one blade field `X(s, a, n)`; the maintainer chose on 2026-12-12
that the field is refined to a tolerance on every line between stations (0041 option B).
Decisions 0041 to 0044 accepted by the maintainer on 2026-12-12; closure checks in `tests/canonical/` are strict `xfail` until
their row lands. Starts after the CR rows above (CR3, CR4, CR5, the SG-044 fix, done; CR6 waited
on SG-045, now fixed).

**How this block is run.**

1. *Thin slice first.* CR7s runs the whole chain (field, probe, jet, ASM
   `from_section_jet`) on one straight blade with one topology and two stations before
   any row is generalised, so the jet protocol meets a consumer before it is fixed.
2. *One tolerance before refinement.* The tolerance model (TM) comes before CR7: option
   B refines until within `eps`, so `eps` must have one meaning and one source.
3. *Gates on every row:* its closure check; a runtime budget (CR7 states the station
   count and build time it may add over today's build, and caches patches); a consumer
   regression gate (at defining stations, ASM stiffness and shell-fem section results
   before and after agree within a stated tolerance); and the closure checks over the
   catalogue, under the Hypothesis fuzzer, and in the private reference suite (F5)
   where present.
4. *Releases and removals.* Rows are grouped by target release (0.9.12 carries the strip removals;
   the trailing-edge default flip moved to 0.9.15, after the removals, as TE5 is not done).
   What each row replaces is deprecated in the release it lands and removed in the next.
   The rows TM to CR16 all shipped early, in 0.9.12 and the coming 0.9.13, so their
   0.9.13 to 0.9.16 labels are groupings, not version numbers: the #314 deprecations
   ship in 0.9.13 and CR17 removes them in 0.9.14.

| Id | What | Release | State |
|----|------|---------|-------|
| D41-44 | Decisions 0041 (section probe), 0042 (regions tile, two property methods), 0043 (member records), 0044 (span position `s`) | 0.9.13 | Accepted (#294). 0044's laminate frame landed (#438): E's `e1` is the projected axis tangent in `element_axes`, `reference_frames` and the fibre-rule angles; stations by index and transverse members at `s` still open |
| TM | Tolerance model: one `eps` family (length, angle, relative) with one source, replacing the scattered constants and literals; `eps` of 0041 is one of them | 0.9.13 | Done: `implicit_geometry_kernel.tolerance` (`Tolerances`: coincident, collinear, parameter, solve, gap, fidelity), the twelve named constants read it, a ratchet test stops bare literals growing (722 left to move as code is touched) |
| CR7s | Thin slice: field, `probe`, jet and an ASM adapter on one straight blade, one topology, two stations | 0.9.13 | Kernel part done: `blade.BladeField` (runs splined through the builder's points at stations, linear or PCHIP in span, bays bisected until within `fidelity`, station cap, `FieldReport` with gaps, cuts and build time), `blade.probe(field, s)` returning `SectionJet` (placement, field-moved `mid_surface()`, `wall()`, provenance; protocol `SECTION_JET_VERSION` 0.1). Test blade: 3 to 12 stations, 2.3 s. ASM `from_section_jet` next |
| CR7 | Blade field: patches per constant-topology interval (CR5 events) through builder cuts, refined until the rebuilt cut is within `eps` on every line; station cap reported when hit (0041) | 0.9.14 | Done: `BladeField` brackets every topology event by bisection to `Tolerances.gap` of span (`FieldReport.events`, `FieldEvent`), interpolates each run only within its interval of constant topology (linear or PCHIP), reads a position inside a bracket on the nearer side, and checks only smooth bays against `fidelity`. Runtime budget: about log2(L / gap) builder cuts per event plus one per added station (web-ending test blade: 19 stations, 36 cuts, 4.2 s). Uses its own event search until CR5's positions land |
| CR8 | Point record: CR4's node parameters extended to (partition, `s`, `a`, `n`), layer intervals with the through-thickness metric `1 − n κ` (CR2, `SurfaceTensors.offset`), frame and curvature, on mesh nodes and section points (0036, 0038, 0041) | 0.9.14 | Section points done (#302): `SectionJet.point_record` with `metric`, `band_area`, `layer_areas`; check passes (layer bands built as parallel curves have the metric's area to 2e-4). Mesh nodes done (#302): `mesh.node_records` (host, `a`, `s`, frame E, H, K, `area_ratio`, `band_area`); on a prismatic blade the node metric equals the jet's to 1 % of the curvature term (patch and field spline are two fits of one curve) |
| CR9 | `probe(s, plane)` returns the section jet: placement, walls and cell loops, layer intervals, regions and properties, topology context, provenance; `section_at` and `section_normal_at` become wrappers (0041) | 0.9.14 | Done in part: `probe(field, s, plane="z" or "normal")` (the normal plane meets each run by a secant solve along the span, so it reads the field, not a re-resolved builder cut), `SectionJet.runs` (`JetRun`: points, `t`, arc length `a` in metres, unit tangent, signed curvature, span position), `cells` (`JetCell`), `integrals()` (thin-wall area, centroid, second moments of the jet's walls), `layer_assignment(extents)` and `point_layers(...)`, `topology` (`JetTopology`), `to_blade`; protocol 0.2. Old paths deprecated (#314): `section_normal_at` warns for `probe(..., plane="normal")` and `cut_layer_assignment` for `SectionJet.layer_assignment`, both go in 0.9.16; `section_at` stays as the builder cut the field is built through (it is the field's station source, so a wrapper would be circular). Region properties done (#316): `SectionJet.regions()` gives each solid region (CR6) by partition with its layer keys, area, centroid and second moments by the boundary (shoelace) integrals, on either plane (protocol 0.7); they add up to the whole section. Sensitivities done (#322): `FieldDerivative.jet(s, plane=)` on either plane gives run point derivatives at fixed `t` (`runs`; `points` never `None`), the thin-wall integrals' and each region's derivatives (a step that changes the region names is refused); `BladeField.region_covariance` and `jet_covariance(plane=)` from the same Jacobian. Checks: region derivatives add up to the total, the planes agree on a straight axis, central differences of rebuilt blades to 0.2 % |
| CR10 | Jet rates: `v_n` and partition end velocities in the moving frame, as one screw vector (Darboux vector and translation); placements and frames interpolated on SO(3)/SE(3) by exp and log (0035, 0041). Closes G33 (#244) | 0.9.14 | Done on the `z` plane: `SectionJet.rates()` (`JetRates`, `RunRates`: each point's analytic span rate at fixed `t` per metre of arc, its normal and tangential parts, the shape rate after the placement's screw, and the partition end velocities), `BladeField.point_rate`; `frames.so3_exp`, `so3_log`, `interpolate_frames`, `Screw`, `screw_between`. Checks: centred differences, rigid skins on a twisting prismatic blade, exp(log R) = R, interpolated frames equal the axis frames. Normal-plane rates done (#302): in the moving basis, equal to the z-plane rates on a straight axis, bending carries no rate. Wall-gauge rates done (#312): `RunRates.thickness`; G33 closed |
| CR10c | Second span rates of a section jet, for a section model's second-order taper (ASM parity plan A5): each run point's `d2(x, y)/ds2` at fixed `t`, the same with the frame's rigid motion taken out, and each wall gauge's second rate; the kernel extension of G33 so a consumer never differences cuts (0041) | 0.9.15 | Done: `RunRates.second`, `shape_second`, `thickness_second` (section-jet protocol 0.8) and `BladeField.point_rate2`. `z` plane analytic (the field's second span derivative and the axis's `d2z/ds2`); normal plane, rigid part and gauges by second differences inside one bay, one-sided at a station. Checks: second differences of the field, a quadratically thinning skin on a bent axis, the planes agree on a straight axis, the centripetal rigid part of a constant twist |
| CR11 | Mesh probe for shell-fem post-processing, replacing the node search by distance from `z_station`; the rest of L10 (`solid_regions()` landed with CR6) and a 3D signed distance of the blade from the field (0041, 0042) | 0.9.14 | Mesh probe done: `mesh.probe(mesh, z)` or `probe(mesh, origin=, normal=)` returns `MeshSection` (`MeshSegment` per crossed skin or web element: element id, partition, laminate data, the edge and weight of each end, `interpolate(nodal)`); at a mesh station it is the station nodes exactly, a station is cut once. `solid_regions()` done (#310). 3D signed distance done (#312): `BladeField.wall_distance(points)`, `|n| - g/2` from CR13's inverse map |
| CR12 | Consumers: ASM `from_section_jet(jet, laminate_for)`; shell-fem mesh probe, no label-to-kind laminate fallback; 1d-fem stations from `s` and initial curvature from the jet; absorbs C3 (normal cuts become the `plane` argument) | 0.9.15 | Done in the consumers on 12 Dec: ASM `from_section_jet`, shell-fem `BladeMesh.section(z)` on `mesh.probe`, 1d-fem `blade_beam_job(probe=, plane=, initial_curvature=)` with taper from `jet.rates()`. The consumer regression gate is recorded in the 0.9.13 release PR. Left before CR17: ASM, 1d-fem and plybook still call `cut_layer_assignment` in tests, examples and docs |
| CR13 | Inverse map of the whole field: a 3D point gives (partition, `s`, `a`, `n`) and its distance, choosing the partition itself (today `PartitionPatch.closest` and `SmoothCurve.closest` invert one patch or curve). For load mapping, sensors, mesh-to-mesh transfer, deformed or scanned shape comparison (0041) | 0.9.15 | Done: `BladeField.locate(points)` returns `FieldLocation` (run, `t`, `z`, `s`, foot, signed `n` along `x_t × x_z`, normal), Gauss-Newton on `(t, z)` per candidate run, nearest wins. Check: round trip of random `(run, t, z, n)` to 1e-7 in parameters and 1e-9 m in `n`. Arc length `a` follows from the jet's runs |
| CR14 | Typed tensors and one frame vocabulary: every returned vector or tensor carries its frame tag, kind (vector or pseudo-vector, 0025) and, for symmetric 2-tensors, Voigt order and shear factor; R1, `FrameTag` and the frame table agree after 0035 | any | Done (#295, #298): `frames.TypedVectors`, `TypedTensors`, `VoigtVectors`, `FrameAtlas`, `typed_field`; tags `D` and `xyz`; outputs declare `FIELD_FRAMES`; R1.30 to R1.33; check `tests/canonical/test_typed_tensors.py` (round trips through all 49 frame pairs). The suite's frame table is updated in its own record |
| D45-46 | Decisions 0045 (design derivatives of the field) and 0046 (reference direction field for ply angles) | 0.9.15 | Accepted: 0045 (#305) and 0046 (#305), marked so in the 0.9.13 release PR |
| CR15 | Design derivatives of the field: `dX/dp` for the named blade parameters (`blade.parameters`), chained to mesh nodes, the jet and section properties; tolerance covariance then follows from the same Jacobian for the mesh and the jet alike (extends W6) (0045) | 0.9.16 | Done (#305): `BladeField.derivative` gives points and jet integrals; covariance done (#312): `BladeField.jet_covariance(s, parameters, cov)` |
| CR16 | Reference direction field for ply angles: one surface vector field (the projected axis tangent of 0044) carried by parallel transport from the fundamental forms, so plybook's angle 0 means the same on the leading edge, the root cylinder and the webs; W7 paths start from it; angles stay plybook's (0046) | 0.9.16 | Done (#305): `BladeField.reference_frame` and `fibre_direction` (angle required); 0046 chooses projection over parallel transport (path independent, equals E's e1); webs and W7 paths read it |
| CR17 | Removals: `section_normal_at` (function and method), `cut_layer_assignment`, taper differencing and the other names CR9 to CR12 deprecate | 0.9.14 | Done (#324): `section_normal_at` (function and method) and `cut_layer_assignment` removed; the private `_cut_layer_assignment` the jet reads stays, with #288 fixed there (BG-101); `test_cut_layers.py` reads the jet, `test_normal_cut.py` the private builder cut (the 0035 twist measure); API snapshot, nitpick baseline, R1, R8, MIGRATING, U6 and dated notes in 0024, 0035, 0041, 0044 updated. Taper differencing: nothing in the kernel to remove |

**Section properties, stated plainly (0042).** There are two integration methods.
(1) Boundary integration by Green's theorem: backend `"hybrid"` (default) applies it as
the shoelace sum on the polygon edges of each emitted label, and backend `"green"` on
smooth label curves. (2) Area integration over the SDF: backend `"quadtree"` (adaptive)
and `"grid"` (uniform). `"hybrid"` uses the shoelace sum for emitted labels and the
quadtree only for residual labels. Both methods read one region set; 0042 adds the check
that they agree label by label. See R7 section 1.

#### Public API freeze (AF, API review 2026-12-15)

From the public API review of 15 Dec (section F, steps 1, 2, 3 and 5, with the renames of
section D); the maintainer asked on 15 Dec to execute it. The deletions of the docs
coverage findings, the contract and theory writing (step 4, R11 to R13, U8, the
Parameters/Returns linter) and performance are separate rows elsewhere. Versions stay
0.9.x: "frozen" means the stable tier stops moving, not a 1.0. Deprecations ship in the
release after the PR merges (0.9.15 at the time of writing) and go in the next one.

| Id | What | State |
|----|------|-------|
| AF1 | Tier every public name (stable, provisional, internal) in `docs/u/U5_stability/tiers.toml`; the API snapshot records the tier; tests: one tier per name, stable names have a docstring, demoting a stable name is a break. No behaviour change | Done (#337) |
| AF2 | Public doors for the deep imports downstream packages use (mesh frames and curvature, windIO arc readers and document reader, cap placement rule, `chord_fraction_from_pitch`, `read_vtu_arrays`, mesh orientation); then the consumers switch | Done (#345): kernel doors (`tests/test_public_doors.py`); the windIO arc readers are provisional, as a reader object may replace them. Consumers switch after the next release pin |
| AF3 | Section D renames, old names warn for one release | Done (#363), old names removed in 0.9.18 (#555): frames long names and frame-id constants, `rR_from_zL_scalars`, `QuadTreeSpec`, `mesh.probe` to `probe_mesh`, `KINDS`/`FOOT_KINDS` to `CURVATURE_KINDS`/`FOOT_BAND_KINDS` (the review proposed `REGION_KINDS`/`JOINT_FOOT_KINDS`; they enumerate curvature kinds and foot bands), `windio_layer_extents`; the windIO table functions go internal in AF4; `panel_colour` and the internal `region_color` become one spelling and the `SECTION_GEOMETRY_*` environment variables become `IGK_*` in AF3b. Left for the maintainer: one name for the thin-wall integrals (`geometric_integrals`, `JetIntegrals`, `ThinWallTensors`) and the swapped-order trio (kept, provisional) |
| AF3b | `IGK_*` environment variables (old `SECTION_GEOMETRY_*` warn until 0.9.16, `_env.env_setting`); `region_color` to `region_colour` | Done (#374); the old variables are ignored from 0.9.18 (#555) |
| AF4 | Shrink: the internal tier leaves `__all__`, served with a `DeprecationWarning` for one release | Done (#376): 40 names, removed in 0.9.18 (#555) |
| TW1 | One name and one implementation for the thin-wall integrals, left open by AF1 to AF5 (#462) | Done (#463): `integration.thin_wall_integrals` and `strip_integrals` (R7.24, R7.25), result `ThinWallIntegrals`; `SectionCut.integrals()` and `SectionJet.integrals()` call it; `geometric_integrals`, `GeometricIntegrals`, `JetIntegrals`, `thin_wall_tensors` and `ThinWallTensors` are removed in 0.9.19. Sibling order integration, cut, probe (decision 0053). Left: the trailing-edge wedge in the jet's integrals (R11 Limit 5) |
| TW2 | One shoelace routine: `boundary_polygon_sums` and `boundary_polygon_centroid` in `geos`, exported by `integration`; `geos.signed_area` the one orientation area (#462) | Done (#463): `ring_sums_S`, strip integral, jet regions, GEOS centroid, rib-fill centroid and six signed-area copies moved; the quadtree's cut-leaf moments stay their own code (area integration is independent of boundary integration); door baseline one line shorter |
| TW3 | One exact point-in-polygon test: `geos.points_in_edges`, `points_in_ring`, `point_in_ring`, array signs `geos.orientations` (decision 0048, #462) | Done (#463): jet (two float copies), rib fill, GEOS `contains` and the solid section mesher moved; door baseline two lines shorter |
| TW4 | One offset measure `det(1 - q S)` and its moments through a layer: `_numeric.offset_measure`, `offset_moments` (#462) | Done (#463): strip integral, jet point record, surface patch and mesh node records moved. Left of the duplicate families found on 23 Dec 2026: curvature and surface tensors, layer stack depths, closest point on a polyline, arc-length resampling and PCHIP slopes, tolerance propagation |
| TW5 | Name the two integration methods on the objects: `INTEGRATION_METHODS`, a `method` field on `ThinWallIntegrals`, `JetRegion` and the section-property meta, `boundary_` in the shared shoelace names (#462) | Done (#463). Left for the door steps (decision 0053): split `integration` into `integration/boundary` and `integration/area` and forbid imports between them |
| AF5 | Freeze checks: a change to a stable name in the snapshot needs the `breaking` label | In part: `api-freeze` workflow and `scripts/api_freeze.py` on `main`; left, the maintainer makes `api-freeze / stable-names` a required check. The numpydoc check on the stable tier landed in #375 and reads its scope from `tiers.toml` |
#### Reproducible and validated results (RR, API review G3, G6, G7, 2026-12-15)

From the maintainer's public API review of 15 Dec (sections G3 reproducibility, G6
validation and verification, G7 citation and archiving). Small pull requests, one row
each. The SciPy-required fix (#329), provenance (G1), the archive format (G2) and the
Numba cache performance work are separate rows of that review.

| Id | What | State |
|----|------|-------|
| RR1 | Constraints file per release (`requirements/releases/0.9.N.txt`, written by `scripts/release_env.py` in the release PR) with the GEOS version CI loaded; `geos.lib.geos_version()` | Done (#333) |
| RR2 | Seeds: no unseeded random generator in `src/` (test); Numba: cached and fresh compiles give identical numbers (test) | Done (#333): `tests/reproducibility/ (seed scan; two processes on one `NUMBA_CACHE_DIR`, SDF, Delaunay and shell-mesh digests equal, cache hits checked), U4 section |
| RR3 | One command that regenerates every committed figure and checks it against the committed copy | Done (#333): `scripts/figures.py` (`--check` restores the tree), weekly report-only `figures` workflow. Baseline on Linux CI's fonts: 181 of 1,676 committed figures move past 0.5 % (fonts, timing plots), so it cannot gate yet; making CI the reference machine (regenerate all once) is the maintainer's call |
| RR4 | Coverage gate raised in steps (to 85 %, then 90 % on `blade`, `section`, `mesh`), branch coverage reported | Gate in place (#359): `scripts/coverage_gate.py` gates lines and branches together, total 78 % and per package (`blade` 85, `mesh` 79, `section` 72, measured 15 Dec without the cad and mesh extras); floors only rise. Next steps to 85 % / 90 %: tests for `section` (73.7 %) and `mesh` (80.4 %), the lowest modules first |
| RR5 | Property-based invariants for any valid blade (closure, tiling, orientation, frame orthonormality, digest stability); the long fuzzer in CI on a fixed seed budget | Done (#359): `tests/test_blade_properties.py` (tiling, probe closure, run orientation, frame orthonormality, inverse map, digest stability; 4 derandomized blades per PR, 40 in the long run, all pass), `fuzz` workflow runs the three long fuzzers on seed 20261215 on `main` and weekly |
| RR6 | Manufactured solutions for `probe` and `BladeField.locate`: a blade from a known analytic field, jet, rates and derivatives checked to round-off | Done (#359): `tests/blade/test_manufactured_solutions.py`, a self-similar blade reproduces field, rates, integrals, design derivatives and the inverse map to round-off (V7) |
| RR7 | Independent references on public geometries: OpenCascade areas and volumes of the solid regions, published benchmark sections | Done for OpenCascade (#359): `tests/validation/test_occ_section_regions.py`, region area, centroid and second moments to round-off; found BG-104 (#346). Published benchmark sections done in V9 (row LT2). Section tools (PreComp/BECAS/VABS geometric parts) on public blades need the published files: with V5 on the maintainer's machine, to do |
| RR8 | DOI per release (Zenodo, connected by the maintainer), `CITATION.cff` and README carry it | Prepared (#371): README *Cite* section, U0 *How to cite*, D4 *Archives*. Waits on the maintainer switching the repository on in Zenodo; the concept DOI then goes in `CITATION.cff` (`doi:`) and a README badge |
| RR9 | Docs archived per release (built HTML attached to each GitHub release) | Done (#371): `docs-archive` workflow runs after `release` and attaches `implicit-geometry-kernel-docs-v0.9.N.zip`; run it by hand with a tag for older releases |

#### Solids follow the generalisation rules (decision 0050)

Decision 0050 holds the solid regions, the section-plane solid mesh and the layered
blade solid (0049) to the rules the shell mesh and the section jet follow. "WIP" is the
section-plane mesher's work-in-progress branch (`mesh/solid/section.py`) as read on
16 Dec; it is reviewed against these rows before it merges.

| Id | What | WIP on 16 Dec | State |
|----|------|---------------|-------|
| SR1 | Read the field: `section_solid_mesh(jet)` meshes `probe(field, s, plane)`; the normal plane reads the field's runs; span coordinate `s` (0041, 0044) | Done for the normal plane: a normal-plane jet is meshed on its own runs (the points where the plane meets the field's runs), with the layers stacked along the in-plane normals, so a wall keeps its gauge in the plane; the old projection of the `z` cut thinned the walls facing a bend by the cosine of the axis slope and left the mid-line up to 0.2 mm off the jet's runs on the bent test blade. On a straight axis at a station the two meshes agree to round-off. Left: the cores and the trailing-edge bond are still placed by projection, as `SectionJet.regions()` places the regions; a `z`-plane jet between stations still reads the builder's cut, within the field's gap bound; the mesh stores `z`, not `s` | In part |
| SR2 | One region set: the mesher reads only `SectionJet.regions()`; the trailing-edge medial split and cap end faces go into `solid_regions()`; per-region mesh areas converge to the region areas (0042, 0040, 0030) | Done in #364: `solid_regions()` ends loop partitions on the mesh's columns (mitre, or own normal at a bond), splits the trailing-edge wedge on the medial axis of the outer mould lines, keeps a cap part with its holder and records it as a partial layer (`SolidRegion.partials`); the mesher reads the regions for material, and the shell graph only for the arc coordinate `a` and the web mid-lines. Every region's mesh area matches its polygon to 0.23 % or better over the catalogue (the bond's tip, polyline fidelity) | Done |
| SR3 | Through the wall: layer interfaces are mesh lines and surfaces; node records (partition, `s`, station, `a`, `n`); element keys (region, partition, sub-partition, layer, stack position, row) (0036, 0038) | Layer interfaces are mesh lines; nodes carry host, `a`, `n`; elements carry region, kind, layer, stack position, sub-layer and (#364) row within the layer. Nodes now also carry run, `t`, stack, entry and fraction in the wall (SR10). The layered solid's nodes carry their station (`node_station`) and section node, its elements their bay and section element (so stack position, sub-layer and row). Layers that end part-way along a wall end on a face of the mesh, and each element names its stack (`section_solid_mesh(extents=)`, #569). Missing: station on the section mesh's nodes (with SR1), sub-partition key (no sub-partitions in the solid regions yet) | In part |
| SR4 | One arc length: fix BG-107 (0.11 m gap in `arc_intervals` on 3B, 4B, 5B layouts with angled webs) at its source (0037) | Done in #364: `arc_intervals` follows `closed_loop_chain()`; the mesher reads it and refuses a gap over `Tolerances.gap` (BG-107 Fixed, #362) | Done |
| SR5 | Members are records: no branching on label prefixes or family letters (0043) | Done in #364 for the mesher (partial layers come from region records). `solid_regions()` still maps the constructive labels to partitions, as the region builder | Done (mesher) |
| SR6 | Typed 3D frames: E frame with tilt (`e1` projected axis tangent, `e3` wall normal) and the fibre reference from `BladeField.reference_frame`, with frame tags (0035, 0046, CR14) | Done: `SectionSolidMesh.e1`, `e3` (3D, `xyz`, declared in `FIELD_FRAMES`), `basis` (E) and `fibre_directions(angle)`, read from `BladeField.reference_frame` at each element's run and `t`; the 2D `tangent` and `normal` are their in-plane traces | Done |
| SR7 | Swept solid by topology bays on the shell stations; persistent lines as surfaces; drop stations and sub-partition windows as stations; shared node ids with the shell mesh; layer rows end at a sub-partition step (0039, 0018, 0016, 0028, 0031) | First step done: `mesh.layered_solid_mesh(geo, shell)` sweeps the section meshes bay by bay on the shell mesh's stations and columns (`Hex8`/`Hex20`, `Wedge6`/`Wedge15`); every station is meshed in one topology and joined by node names, not coordinates; a web's extra row lines (from run ends and cap faces inside its foot) are paired across its two ends by order, not by distance, so its row count cannot change along the span; a web that starts or ends keeps its foot columns where it is absent (0018) and its elements are the core's there; `node_shell` names the shell node each column lies under. Columns that come within the merge distance of each other at any station (a cap end face, a web row line's foot, a run end, a shell column) are one column at every station, by a merge plan over all stations; a web's junction run end is always one of its row lines; cap corners on a web's faces pair by order; run ends are named by web junction or run pair: all 40 catalogue layouts build on a tapered NACA 2418 blade (27 before), and a mesh with an element inside out is refused (a core's triangles are the middle station's, carried by harmonic extension, and can fold on a long chunk). Any real topology event (a cap or layer that starts or ends, a trailing-edge closure that changes its count) is refused with `TopologyChangeError`. To do: join those events bay by bay, drop stations and sub-partition windows, layer rows ending at a sub-partition step; web and partition names are ranks at each station, so an event that renumbers them cannot be followed by name yet Layers that stop along the span: `layers=` with `SpanLayer` joins a skin's or a cap's sub-layer that stops at a station (end face, ramp from the geometry's thickness law, open pocket, shared nodes past the ramp; the web's or core's row beside a cap's closes with it, as wedges and flagged core wedges with one edge shut; R14.8, R14.9). A web's sub-layers too (about its mid-line, both faces move, R14.10; the skin's strip between closing feet shuts with them; refused where the mid-line would pass into another sub-layer; BG-121 open). A sub-layer that starts or stops at a step of the geometry (no ramp) has the cavity beside its end face: the row is the core's in that bay (stage 1 of a cap that changes where a web ends; maintainer decision of 18 Dec 2026 for the conformal join). A cap's end face that steps along the arc at a station keeps both its places as columns at every station, with the cap's rows run on between them as the cavity's on the narrow side (stage 2; R14 section 3.6). The web end itself (stage 3; R14.11): a cap's part that stops where a web ends, with the cap two sub-layers (the thin side's closes on the first station past the event, the thick side's starts there), the cap's parts followed along the span by their places, the part past its end as closed rows, and a web's junction line at every station; example blade/37 draws it. A shell column that the trailing-edge wedge takes in along a chunk is a column at no station, with the wedge's own columns in its place (R14.12); likewise a web's shell column that is one line with another of the web's lines at some stations only. Left: a chunk that runs past a web's end to where the trailing-edge wedge takes in the ended web's place, a part that ends at its full thickness, sub-partition steps | In part |
| SR8 | No thresholds: snap and merge distances from `Tolerances`; refusals with signed margins; clamp events in provenance (0033 rules 5 and 7, 0047) | In #364 every literal is a named constant from `Tolerances` or machine epsilon. The cap-face snap (`_FACE_SNAP`, 5 % of the gauge) records a `clamp` event with the distance moved and its margin. Left: the rows' rounding keys; refusals with signed margins | In part |
| SR9 | Exact decisions: point in region, ray crossings and orientation by the kernel's exact predicates; error order of each construction in R, checked in V (0048) | Done in #364: ray crossings and point-in-ring decide sides with `geos.predicates.orientation` where the float cross product is within round-off. Error orders written in the new [R14](../r/R14_solid_mesh.md) and checked in `tests/mesh/test_solid_constructions.py` (#417): the mitre is exact for straight runs and off curved runs' offsets by `kappa n^2 tan^2(theta/2) / 2` (R14.3); the medial depth is solved to round-off and follows the outer ring's chord error (R14.5); the area error is second order with straight edges and fourth with mid-side nodes, observed 1.8 and 4.2 (R14.6, R14.7). Open: web and cap areas move by up to 8e-5 at first order in h, likely the merge distance that scales with h (R14 Limits 3) | Done |
| SR10 | Derivatives from the field: node velocities per layer thickness and design parameter, span rates of first and second order, checked against central differences (0045, BG-105) | Done: node records (`node_run`, `node_t`, `node_stack`, `node_entry`, `node_fraction`) place every wall node from the field (`node_positions`); `thickness_velocities(key)` analytic per layer key, and with `sublayer=` per sub-layer of a split layer (a consumer's ply); `node_velocities(derivative)` and `span_rates(field)` (first and second order) from the field's own derivative at a fixed topology, feet slid along their web lines and the rest (bond zone, cores, mid nodes) by harmonic extension. Checked against region area rates: webs and cores 0.1%, caps 1.4%, totals 0.01 to 0.4%. Layered solid: `LayeredSolidMesh.node_positions(field, reference=)`, `node_velocities(derivative)` and `span_rates(field)` read each station's records, as differences of two readings of one record; spanwise mid-side nodes follow the field between stations (mean distance to the true outline at mid-bay 3e-6 m against 2.4e-5 m for the chords' middles on 0.5 m bays); velocities match the mesh rebuilt either side to 0.05 % across the wall at the 90th percentile (0.4 % worst). Left: a record does not place a node on a slanted cap end face (0.9 mm), a medial split corner (1.4 mm) or a pinched tip (7 mm) exactly, so absolute placement from a record alone is not offered on the layered solid | Done |
| SR11 | Provenance record and geometry digest on every solid mesh and export; partition names and ply-book layer keys unchanged (0047, 0020) | Done in #364 for the section-plane mesh: `SectionSolidMesh.provenance()` with the digest of the section's shell graph, the options and the build's events; names are the partition names and ply-book keys. `LayeredSolidMesh.provenance()` likewise, with the blade's geometry digest at its stations. `write_solid_vtu` writes both solid meshes with their provenance and the region, kind and layer legends in the file | Done |
| SR12 | Invariants of 0049 plus closure with the shell mesh at `(s, a)`, on reference blades and new designs; Gmsh solid benchmark (L10) and OpenCascade region volumes (RR7) as independent references (0033 rule 8) | Area within about 1e-4 and nodes within micrometres of the polygons on a NACA 2418 across the catalogue; 5C-*-LE cuts do not build. Layered solid: volume of each bay within 6e-5 of Simpson's rule on the region areas (quadratic elements), faces conform, and `LayeredSolidMesh.shell_closure(shell)` measures the distance from each shell node to its solid column: under 1e-6 m on plain columns, up to 0.9 mm at a slanted cap end face (h = 50 mm), and about 7 mm at a pinched trailing edge, where the shell's corner node is on the mid-line inside the wall and the solid's tip column, on the outer mould line, has no length. Only the trailing-edge bond's own shell node has no column. OpenCascade volume reference done in #417 (`tests/validation/test_occ_layered_solid.py`, V7 section 3): every skin, cap, web and core region of a box-spar blade within 2e-6 to 2e-4 of OpenCascade's ruled solid, the trailing-edge bond within 0.3 %. Gmsh solid benchmark done (row L10): section area within 7e-5, second moments 1.4e-4 and torsion constant 2e-4 of Gmsh's, layered volume 6e-5; three defects of the section mesher found: BG-155 and BG-156 fixed, BG-157 open | In part |
| SR13 | Shell column counts that change along a chunk (decision 0052 rule 2, plan rows SS4, SS8): the layered solid follows each shell column along the span, and under a five-node element of the shell the wall holds a prism in each row, ten nodes in a linear solid and 25 in a quadratic one (`mesh.elements`, R15; R14 Section 3.5). The three-to-one bays of the default shell stay refused: followed through the wall they leave wedges, which disturbed the stress beside them by 4 to 12 % of peak in the comparison of 23 Dec 2026 (maintainer decision of 23 Dec 2026: prisms, no wedges) | Done for five-node elements on the loop and on webs: linear elements (#468), quadratic elements (#511; in the comparison of 23 Dec 2026 repeated with quadratic elements the stress in the prisms is within the difference between two hexahedral meshes). Open: the quadratic shell mesh's ten-node element (SS8, defined in R15.5); a five-node element in a core in place of the shut wedge; a hexahedron pattern for three-to-one bays if the default shell is to be followed |

Plies stay outside: rows per layer are a mesh parameter, and whole-ply extents come
from plybook (`whole_ply_extents`, plybook P11).

#### Robustness model (RB, decision 0048, 2026-12-15)

The maintainer chose computational-geometry best practice on 15 Dec (tensor-gaps
review, issue #347): exact decisions, accurate constructions with a stated error, no
masking. One small pull request per row. Golden numbers should not move; one that does
is a degenerate case for the bug log. Derivative error control (Richardson on
`FieldDerivative`) and clamp events in provenance are rows of the API review (field
theory and provenance work), not repeated here.

| Id | What | State |
|----|------|-------|
| RB0 | Decision 0048 and these rows | Done (#348) |
| RB1 | One exact orientation predicate, `geos.orientation` (Shewchuk's floating filter, rational fallback) and `geos.segments_cross`; the web-crossing test in `section/cells/builders.py`, the Delaunay fill's boundary recovery and `geos.geom` point-in-ring use it; no `== 0.0` on a float expression in those decisions; dead copies in `mesh/fill/polygon.py` and `blade/topology/ribs.py` removed | Done (#348): `tests/section/test_robust_predicates.py` (rational reference; naive floating signs are wrong on a near-collinear grid) |
| RB2 | Compiled exact `geos.predicates.orient2d` and `incircle` (Shewchuk filters, exact floating-point expansion fallback) in the numba Bowyer–Watson fill, the fill Qhull falls back to on degenerate seeds; the absolute `det > 1e-18` threshold is gone | Done (#367, issue #366): tests against rational arithmetic, a cocircular lattice that is Delaunay and tiles its hull |
| RB3 | GEOS precision model as the tolerance class `geos_grid` (0 = floating, the default); `geos.lib.set_precision_grid` / `precision_grid`; positive grids use GEOS's snap-rounding overlays and snap offsets; provenance records the grid in force; U7 GEOS guide | Done (#380, issue #379): `tests/section/test_geos_precision_grid.py` |
| RB4 | `sdf.distance_record(node)`: the sides on which a tree is an exact signed distance and its Lipschitz constant, by the CSG rules of R4 Limits 1 to 3 (union exact outside, intersection and subtraction inside, offsets on the side they grow into, shells outside, varying offsets none); opaque callables unknown until declared (`sdf.declare_distance`). Follow-ups done (#393): the camber split and parallel-web clips declare their records, so every section component has a known Lipschitz constant (at most 1.004 on the catalogue); the quadtree's refine test checks it against `refine_band_scale` and reports an undeclared leaf; `MidSurfaceNode.thickness` states when it is a length | Done (#383, issue #382): `tests/sdf/test_distance_record.py` (each record checked against brute-force distances) |
| RB5 | `sdf.field_gradient(node, points)`: analytic in-plane gradients of every node type (closest-point unit vectors for primitives, polygons, lofted polygons and polylines; combinator rules); `GradientUnavailable` for opaque callables until `sdf.declare_gradient`; `GeometrySolver` uses them (`gradient_method="difference"` is the explicit opt-in fallback, reported on `SolveResult.gradient_method`) and leaves a point with a zero gradient unconverged instead of guarding the division; `shape_velocity` uses them for nodes and raises where no normal exists | Done (#385, issue #384): `tests/sdf/test_field_gradient.py` (21 node types against fourth-order differences) |
| RB6 | No-masking ratchet test: counts of epsilon guards, broad `except`, silent repairs (`buffer(0)`, `make_valid`) and test tolerances looser than `1e-4` without an R citation, which may only fall (`tests/test_no_masking.py`) | Done (#387, issue #386) |
| RB7 | Burn-down of RB6 (start: 91 guards, 67 broad excepts, 4 silent repairs, 168 loose test tolerances, counted by the RB6 test on 16 Dec 2026 with RB3 to RB5 merged) | Done: silent repairs 4 to 0, guards 91 to 0, loose test tolerances 168 to 0 (measured and tightened, or citing their R section), broad excepts 67 to 10, the 10 left deliberate and listed (#391, #396 to #400, #401) |
| RB8 | Objectivity tests (rigid motion, reparametrisation and reversal of `t`, pitch-axis shift) in `tests/test_surface_objectivity.py`; frame changes of typed tensors were already tested (`tests/canonical/test_typed_tensors.py`). Pointwise Gauss and Codazzi–Mainardi residuals dropped: from one set of derivatives they hold identically (decision 0048, note of 16 Dec) | Done (#389, issue #388) |
| RB9 | Global reach of offsets (gap 3 of the review): `blade.medial_radii` gives each sample of an oriented surface the radius of the largest empty ball tangent on each side (shrinking ball on a k-d tree, exact for the sample) capped by the patch's focal distance, and the sample bounding it; `MedialRadii.check_offset`; `mesh.shell_medial_radii` on a shell mesh's sheets with the laminate normal; R11.22 | Done (#403, issue #402): `tests/blade/test_reach.py`, `tests/mesh/test_shell_reach.py` |
| RB10 | Darboux frame of fibre paths (gap 8 of the review): `FibrePath.normal_curvature` and `geodesic_torsion` from the second form (R8.30); the tangent and `geodesic_curvature` from the patch's derivatives instead of differences of the samples (geodesic: the integrator's rates; fixed angle: the closed form R8.31) | Done (#405, issue #404): `tests/test_fibre_paths.py` |
| RB11 | Units on typed values (gap 7 of the review): `unit` on `TypedVectors`, `TypedTensors` and `VoigtVectors`, kept by frame changes and multiplied by `cross`; `frames.parse_unit` (powers of m and rad; the labels `index` and `mixed`) and `frames.field_unit`; every `FIELD_FRAMES` declaration is `(frame, kind, unit)`, scalars included, checked by `check_field_frames` | Done (#407, issue #406): `tests/canonical/test_typed_tensors.py` |
| RB12 | High-order cut leaves for the area method (gap 5 of the review): Saye's dimension reduction on each cut leaf, the base split at the roots on the leaf's faces and `q` Gauss points per piece, `O(h^{2q})` against `O(h^2)` for the polygon rule; roots from values of `phi` with Lipschitz exclusion, leaves classed by the centre's Lipschitz bound; opt-in `QuadtreeSpec(cut_rule="saye", cut_order=q)` (R7.23) | Done (#409, issue #408): `tests/integration/test_saye_cut_leaves.py` |
| RB13 | Correlated random fields (gap 9 of the review): Karhunen-Loeve expansion of `sigma^2 rho(|x - y| / l)` on weighted points by the Nystrom method (`mesh.karhunen_loeve`), modes orthonormal in area, cut at a stated share of the variance; exponential, squared-exponential and Matern 5/2 kernels; on a shell mesh's sheets with lumped node areas (`mesh.shell_karhunen_loeve`); normal-offset position covariance, the field counterpart of R9.22 (R9.25) | Done (#411, issue #410): `tests/mesh/test_random_field.py` |

#### Shell mesh sizing contract (SS, decision 0052, 2026-12-22)

The maintainer asked on 22 Dec for a shell mesher that is stable on every blade
concept by one general rule, not by fixes tuned on the four- and five-web layouts.
Decision 0052 states the rule as a sizing contract in multiples of `h`; issue #448
tracks it. A draft pull request (#442) holds an event list and trial studies that SS2
draws on. One pull request per row. Order after SS4: SS4b, SS4c, SS5 alongside,
SS7, SS8, SS9, SS10, SS11 if needed, SR13, then SS6:

| Id | What | State |
|----|------|-------|
| SS1 | The contract as decision 0052; `tests/mesh/test_shell_sizing_contract.py` measures it on the 18 gallery layouts and records what fails today (a list that may only shrink); BG-128 logged | Done (#449) |
| SS2 | Rule 3, every event a row: one inventory of span events with bisection brackets (web starts and ends anywhere along the span, cap and closure contacts, key crossings, window ends) in `mesh.shell.stations`, placed before regular rows; with automatic stations an observed event within `e h` of another row shares it (R9.26, `clamp` event) and the web's strip reaches the shared row; `e` is `Tolerances.mesh_line` | Done (#450): 3D-F-PA-10R meets the row-pitch check; golden numbers and the layered solid's web-end test unchanged. Key crossings stay exact rows until SS3. Not ported from #442: the cap-trim bisection (SG-047, its own pull request) |
| SS3 | Rule 1, line identity: a partition boundary within `e h` (`Tolerances.mesh_line`) of another line at every station where it is real stands on that line (R9.27), both keys in the skeleton, a `clamp` event per line | Done for whole-span neighbours (#452): 2D-F-PA-10R worst aspect 15,789 to 242. Moved to SS4: lines close along part of the span only (joining them there needs the all-quad count change; the strict gate refuses skin triangles). Open for SS6: band edges (the layer assignment reads a layer's edge at its exact place, so a moved band edge reads as a straddled element) and a partition narrower than `e h` |
| SS4 | Rule 2, counts follow width: a column count per station for every skin segment and web segment, one parity along the span, all-quad three-to-one transitions between rows with their inside nodes on the section (R9.28, R9.29); held lines keep clear of their neighbours; `element_quality["target_edge"]` records the edge the rule asked for; decision 0018 amended by 0052 | Done for whole segments (#457): at `h` = 120 mm nine of the eighteen gallery layouts meet the whole contract, no layout has an edge over 1.5 `h`, and the rest hold between 1 and 22 thin quads. Open, each its own row below: SS4b, SS4c. The layered solid mesher refuses a chunk whose shell column count changes; carrying the pattern through the wall is row SR13 |
| SS4b | Block graph (structured-grid practice: topology before nodes): one explicit object holding the blocks (a partition between two mesh lines over a run of rows), their sides and corners, and which lines are real at which rows, built and checked before any node is placed, errors naming the block and the row. The trailing-edge closure's extent may then differ from row to row, which is what stops 4D-F-PA-10R and 5D-F-PA-10R at the root today (the closure reaches the second aft web at `z` = 0 and the first from the next row on). Meshes of layouts whose blocks were already consistent stay identical | First part done (#467): the closure's extent is read per station, the closure's segments are their union, a bay is zipped only for the segments the closure covers at one of its stations; both layouts build. Second part done (#490): `mesh.shell.BlockGraph` holds every member's lines, their place and the count of each segment at each station; the mesher builds and checks it before its first node (members at one run of rows, lines in order, no column on no width, three edges round the ring, every transition within what its pattern takes in a bay), errors name the block and the row, and the mesh keeps it as `ShellMesh.blocks`, the per-bay map the layered solid asked for. Meshes are unchanged node for node. To do: the mesher's bay loop reads its counts from the graph alone, and SS7 solves them on it |
| SS4c | Lines that converge while both are real (a web that runs into the trailing edge): maintainer decision of 22 Dec 2026, one triangle at the meeting point. The lines share a node there, the strip ends in one logged skin triangle, and the strict check allows a skin triangle there and nowhere else outside the closure. A web a few millimetres tall is recorded as a narrow member, not counted as a thin quad. Built on SS4b | Done for partition boundaries and held lines (#467, R9.30): thin quads at `h` = 120 mm on the gallery blade 151 to 13 (4D-F-PA-10R), 391 to 18 (5D-F-PA-10R), 22 to 14 (3D-F-LE-10R). To do: the narrow member (a web within `e` edges of another line over its whole height) |
| SS5 | Rule 4, span pitch graded 2 to 1 across event rows; row pitch also follows curvature along the span by the sagitta rule used round the section. Independent of SS4b | First part done (#472): rows beside a bay shorter than half the target edge are placed by equidistribution of a size function that grows by two per bay (R9.31), and the ring starts at the trailing-edge vertex, which is continuous through a web start, in place of the closure's first node, which is not (R9 Section 3.18): 4D-F-PA-10R and 5D-F-PA-10R now fail the contract on 'shortest edge' only, as the other seven recorded layouts do. The strip beside the closure keeps one count through the rows the closure covers (#509): the root bay of those two layouts is plain quads, worst scaled Jacobian 0.60 and 0.62 where it was 0.36 and 0.34. Second part done (#625): the span sagitta covers the whole skin, not the two edges only (R9.39); on the gallery the worst bay stands at 0.96 of the budget, so no gallery row moves. Row done Third part done (#625): the ends of layers' span windows are rows before the regular rows are placed (BG-224, BG-234), the chordwise edge size is graded along the span as round the section (BG-236), and a change of count is made in a bay long enough for its pattern |
| SS6 | Close out, last of all: `KNOWN` removed (empty since #488: a member narrower than the asked edge is judged against its own size, maintainer decision of 23 Dec 2026, and all eighteen gallery layouts meet the contract); the contract checked over the catalogue's feasible layouts, at three sizes, with automatic and prescribed stations; a test that the shell mesher holds no length in metres; gallery figures regenerated once; BG-128 Fixed | Done: the contract runs over the 18 gallery layouts and, in turn, over the 40 catalogue layouts with every placement, two sizes and given stations (#540); its `__main__` runs all 360 cases, with no failure but the six sections the layout itself cannot place. Four faults it showed are fixed (BG-166 to BG-169, R9.41). A blade eight times larger with `h` eight times larger gives the same mesh (`tests/mesh/test_shell_scale.py`). Figures regenerated and BG-128 Fixed (#625) |
| SS7 | Counts solved together (interval assignment): one bounded solve over the block graph that stays close to the asked size, keeps every block quad-meshable, puts count changes where cells are closest to square and keeps them off web feet and rib rows; the per-segment rule of SS4 stays as the fallback. Needs SS4b | Built as an option (#497): `mesh.shell.counts.solve_counts` finds each segment's counts along the span as the path of least cost by dynamic programming (R9.33; the problem separates by segment), `counts="solve"` of `partition_mesh` and `column_shell_mesh` uses it with the per-segment rule as the fallback. Measured on the eighteen gallery layouts at 120 mm: contract met, worst scaled Jacobian equal, between 1 % more and 6 % fewer elements, up to eight more changing bays. Not better in quality, so the default is unchanged; the worst elements are not made by where counts change (SS10 measures where they are). Keeping changes off web feet inside a segment is not built |
| SS8 | Pentagon transitions as an option (maintainer decision of 22 Dec 2026: all-quad stays the default, the pentagon is an option, not a replacement): `transitions="pentagon"` changes a count by one with a single row of five-sided elements, no inside nodes; the strict check knows both modes; one table compares both on every gallery layout, and a change of default is a maintainer decision on that table. A consumer needs a five-sided shell element or an export split to analyse such a mesh. Maintainer decision of 23 Dec 2026: built next, after the root bay of SS5 and before SS7 | First part done (#479): `shell_mesh(..., transitions="pentagon")`, the count rule with no parity, the element of (R9.32), `ShellMesh.pentagon_rows`, the strict check. Second part done (#625): the table over every gallery layout (R9 Section 3.24): with pentagons 1 % to 12 % fewer elements, no element under 0.6 and the lowest 1 % over 0.9 on every layout, where the quad pattern has 0.72 to 0.81; the default is unchanged. Left: the quadratic form (ten nodes), the quadratic prism in the solid (SR13) |
| SS9 | Layer edges under rule 1: a layer edge within `e h` of another mesh line stands on it, the layer's true extent kept on the record with the offset logged and the layer's meshed area within a stated bound. Needs SS4b | Done (#540): R9.36, `mesh.shell.close_lines`. Edges stand within `e h` of their own place and never chain (BG-162), the offset is on `SkeletonLine.offset`, a layer's area is kept to 1 % of an element's width per edge, and a band narrower than `e h` keeps its width. An edge that crosses a web foot is a new line on the far side (R9.37, BG-163). Left as it is: two layer edges on a web that are close along part of its span only keep a line each |
| SS10 | Measure by curvature class: element quality in the surface's own metric as well as in 3D, reported for flat, singly curved and doubly curved blocks; inside nodes of a block by transfinite interpolation in arc length and span. Gives the table that decides SS11 | Part done (#500): where the worst plain quads are was measured on the 18 gallery layouts (sheared strips where a refinement comes and goes along the span, and the plain quads beside a three-to-one pattern in a bay shorter than an edge); a segment's columns are now faired along each run of one count ((R9.34), `mesh.shell.span_fairing`). Second part (#506, maintainer decision of 25 Dec 2026): span bays are split by the typical (median) loop edge, so blades without ribs keep rows at the target edge, and the fairing works through count changes (`fair_strip`). Third part (#525): quality by curvature class (R9.35, `mesh.shell.curvature_class`), in space and in the surface, measured on the gallery and on a cylinder, a barrel and a waist (R9 Section 3.21): the doubly curved class keeps the floor of the others (worst 0.757 and 0.772), the two measures agree to 0.003, and eight of the nine gallery quads under 0.6 are flat web quads. Fourth part (#530): a web's segments are faired along the span as the skin's are: no web quad of the gallery is under 0.6 (worst 0.585 to 0.608 on three layouts, the other fifteen node for node as before). Left: one skin quad under 0.6 on 2D-F-LE-4R (a pattern quad in a bay a quarter of an edge long); inside nodes by transfinite interpolation not needed on this evidence |
| SS11 | Elliptic smoothing on doubly curved blocks only, mesh lines held, every change kept only if quality does not drop; started only if SS10 shows a shortfall; flat and singly curved blocks unchanged node for node | Not started: SS10's table (#525) shows no shortfall on doubly curved blocks (worst scaled Jacobian 0.757 on a barrel, 0.772 on a waist, equal in space and in the surface to 0.003). Reopened if a doubly curved blade falls under the floor of the other classes |
| SS12 | An element carries every partition it covers: where rule 1 puts a partition's edge on a mesh line close to it, or an edge is no mesh line (the start of the skin loop), the elements beside it lie partly over the next partition. Each skin element has its share of every partition it covers and carries each one's wall and layer extents at that share (R9.42); the area report and centroid tensors read the shares | Done (#604): `mesh.shell.partition_shares`, `ShellMesh.partition_shares`; BG-209, BG-211, BG-214 and BG-217 fixed. Open after it: BG-216 (band window ends a hair apart along the span), BG-218 (the count's slack against the contract's longest edge) |

#### A door at every directory level (DL, decision 0053, 2026-12-22)

The maintainer asked on 22 Dec how stable the kernel is below the public API, and
structures a code base in directory levels with a stabilised API at each level.
Measured that day: 34 of 39 directories declare `__all__`, but of the imports in `src/`
that cross a directory boundary about one in six names the door. Decision 0053 states
the rule; issue #455 tracks it. `docs/door-baseline.txt` is the list of what is left
and only shrinks. The purpose, in the maintainer's words: "categorise/group, and correctly stack
code through the directory levels, to then have internal/private API freezing at each
level", so that nested operations read as a "crystal clear logical flow" for teaching
and documentation. The section jet, the section cut and the mid-line with thicknesses
are one example of such a flow, not the frame: the map of DL2 covers the whole library
and comes before any module moves. DL3 onward follow the map's freeze order, bottom tier first; DL7 and DL8
wait for the shell and solid meshers to stop moving (rows SS and the solid rows).

| Id | What | State |
|----|------|-------|
| DL1 | Decision 0053; `scripts/check_doors.py`, `tests/test_doors.py` and the baseline (5 directories without a door, 396 imports past a door, 28 underscore names across a boundary, 15 two-way sibling pairs). No source module changes | Done (this pull request) |
| DL2 | The stacking map of the whole library: [STACKING_MAP.md](STACKING_MAP.md) (249 modules given a group and a level, six stacking rules, seven tiers, the target tree, 12 rings and how each is broken); decision 0053 amendment 1; `check_doors.py` reports `long-file` for a file over 1,000 lines not counting comment-only lines (6 today) | Done (this pull request) |
| DL3 | Freeze tiers 0 and 2 and `geos`: every import that reached past the doors of `contract`, `catalogue`, `structure` and `geos` now uses the door (69 baseline lines) (`geos` gains `incircle`, `orient2d` and `signed_area`, `structure` gains `pchip_slopes`); `geos/wkb` names no geometry class and sits below `geos/geom`, which holds `loads`; `geos` registers its version and grid with `provenance` (`register_dependency`, `register_tolerance`), so the modules beside the packages import no package, and a test holds that. Baseline 450 lines to 380. No file moves; golden numbers unchanged | Done (this pull request) |
| DL4 | Freeze `sdf`, part 1: `sdf/kernels` and `sdf/nodes` get doors (explicit `__all__`, no star imports); `distance`, `gradient`, `solve` and `sensitivity` move into the new `sdf/analysis/`; the `SDFCallable` protocol moves out of the top door into `kernels/protocol.py`; the top door is built on the four inner doors and gains 14 provisional names that `structure`, `section` and `blade` build on; every caller uses a door. Baseline 380 lines to 290, no `sdf` line left. Golden numbers unchanged | Done (this pull request) |
| DL4b | Freeze `sdf`, part 2: the CSG ring of `nodes/primitives`, `nodes/csg` and `nodes/bbox` is broken. `nodes/bbox` is the box type and its algebra and names no shape; each shape answers `bbox()` itself; `expr_bbox(expr)` calls it. Boxes and golden numbers unchanged | Done (this pull request) |
| DL5a | Freeze `frames`: `frame_ids` and `frame_tags` move into `frames/ids/`; `geometry`, `point_transforms`, `span`, `swapped` and `rotations` into `frames/transforms/`; `typed` into `frames/tensors/`; each directory has a door and the top door is built on the three; `facade.py` stays the one module that offers them together. One order: `ids`, `transforms`, `tensors`, `facade`. Baseline 290 lines to 287, no `frames` line left. Every name at the `frames` door is where it was; golden numbers unchanged | Done (this pull request) |
| DL5b | `integration` is the two methods of decision 0042, kept independent: `integration/boundary/` (`shoelace`, `green`, `offset_boundary`, `thin_wall`) and `integration/area/` (`spec`, `types`, `build`, `contour` and the seven quadtree modules, so the pair `(modules)` and `quadtree` is gone). Each has a door and the top door is built on the two. Neither imports the other: `check_doors.py` has a sixth kind of problem, `dependent`, for siblings declared independent, with tests. Nothing is shared between the two, so nothing had to move below them. Eight names that `section` and `plotting` read join the top door as provisional | Done |
| DL6a | `section/inputs/`, the first of the twelve directories: the component labels (`assembly/labels`) and the host protocols (`midlines/host`) move below everything that builds a section, behind a door; every caller in `section` imports from it. `blade/cut.py` still reaches past the `section` door for `SectionMidlineHost`, which a test keeps off the public door; that line stays in the baseline for DL7 | Done |
| DL6b | `section/curves/`, the second directory: `midlines/ring_geometry` (closed-ring and open-polyline arithmetic, which imports only root modules) moves there behind a door; `_MIN_SEGMENT_LENGTH_M` loses its underscore because `junctions` reads it. `junction_primitives` stays in `midlines` until `clip/` exists, because it offsets rings through the polygons of `boundary` | Done |
| DL6 | `section`: records down to `inputs/`, `spec` split into `inputs` and `build`, `midlines` and `boundary` split into `curves` and `clip`; the inputs ring and four pairs broken; the twelve doors in the map's order; the 28 underscore names that cross a boundary in `section` settled. Several pull requests, one directory boundary each | To do |
| DL7 | `blade`: the eight directories of the map, the cut and shell-graph ring and the field and probe ring broken, `probe.py` under 1,000 lines. The loft and windIO ring goes with plan rows BD | To do, after the meshers settle |
| DL8 | `mesh`: the tables and health ring, `fields/` apart from `shell/`, `solid/section/` and `solid/layered/` as directories, every file under 1,000 lines | To do, after the meshers settle |
| DL9 | Close out: `archive`'s code out of its door, `plotting/blade.py` under 1,000 lines; every door's package docstring states what comes in, what goes out and which door is below, and a D-manual page walks the stack one door per step; baseline empty and removed; the signatures behind second-level doors join a snapshot beside `tests/golden/api.json`; tests of door behaviour import the door | To do |

#### One blade definition record (BD, decision 0054, 2026-12-22)

The maintainer asked on 22 Dec for the best long-term way to build blades from windIO
files. Decision 0054 puts one frozen `BladeDefinition` between every input and the loft;
issue #458 tracks it. Golden numbers do not move in any row. One pull request per row,
in order:

| Id | What | State |
|----|------|-------|
| BD1 | Decision 0054 | Done (this pull request) |
| BD2 | `blade.BladeDefinition` (frozen, comparable, serialisable; provisional) and `BladeGeometry.definition`, built from the constructor's arguments; the recipe digest, the archive and provenance read it in place of `_inputs` | To do |
| BD3 | One constructor body: `BladeGeometry(definition)` builds, and the keyword form compiles to a definition first; `with_parameter` replaces a value in the definition | To do |
| BD4 | Doors return the record: `read_windio(source) -> BladeDefinition`, `BladeConcept.definition(...)`, the planform CSV reader; `blade.from_windio` at the package door; `BladeGeometry.from_windio` and `from_concept` warn; the loft and windIO ring leaves `docs/door-baseline.txt`; the archive stops storing the source document and still loads older archives | To do |
| BD5 | `write_windio(definition)` writes the structure as well as the outer shape; a round-trip test record to record on the reference blades, with what the format cannot hold listed in the report | To do |
| BD6 | One release after BD4: the two aliases go; `BladeDefinition` promoted to stable | To do |

#### Long-term plan (LT, phases 0 to 6, 2026-12-24)

The maintainer accepted this order on 24 Dec. The aim is for the kernel to be the one
trusted, research-grade source of blade geometry for every downstream package, with a
stable API backed by evidence. Every release stays 0.9.N (decision 0008). Each phase has
a tracking issue holding its steps; the rows below say where each phase stands. Phases 1
and 2 can overlap, phase 3 needs phase 1, phase 4 needs phase 3, and phase 5 runs
alongside, a step moving forward when a downstream package is blocked by it.

Verification and validation follows the shared standard's split
([G-0024](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0024-local-and-global-verification-and-validation.md),
[G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)):
the kernel keeps local evidence of its own geometry (phase 2); checks that need a second
tool, private data or a whole-design study are global and run in the orchestrator
(phase 3). A global miss is narrowed to one tool and filed there.

| Id | Phase | Exit gate | State |
|----|-------|-----------|-------|
| LT0 | Finish the meshers (#480) | Every catalogue layout and every published blade builds a shell mesh and a layered solid mesh with no refusal; a CI sweep over the 40 layouts, the published-blade half run locally | In progress: sizing contract rules 1 to 4, pentagon transitions (#479), narrow members (#488), the solid's cap joins and its prisms for count changes (SR13, linear #468 and quadratic #511), web strip fairing (#530), and the shell and section fixes for published blades (#588, #598, #604) done. Sweep measured on 26 Dec: every shell mesh builds; the solid builds 77 of 160 chunks on main, more with its queued fixes. Left: the solid's refusals, BG-213, BG-220 (#605), SS6, the sweep as a CI job |
| LT1 | Lock the contract (#481) | A pull request that changes a stable name fails unless labelled `breaking`; 0.9.18 ships the announced removals; a release carries a DOI | In progress: DL1 to DL6b done; the 0.9.18 removals done (#555, released in 0.9.18); rest of DL6, the required `api-freeze / stable-names` check, Zenodo, coverage floors, BD2 to BD6 (gap G5, started 26 Dec) left |
| LT2 | Local verification and validation of the geometry (#482) | Every exported geometric quantity has a V case naming its reference kind and tolerance; each miss fixed or in V7 Limitations | In progress. Published benchmark sections done ([V9](../v/V9_benchmark_sections.md), `tests/validation/test_benchmark_sections.py`, data checkout): isotropic NACA 0012 without and with webs against published 3D finite elements (regions, thin-wall integrals, Bredt constant), Werthen box against its closed form, NACA 2412 with webs against its published contour; found BG-160 (#556). Closed forms for exported quantities that had none: `oml_area`, `chord_point`, `chord_fraction_from_pitch`, `axis_directions`, the box fields, `pchip_slopes`, `mesh_quality` (V1, Section 3.11). Published blades against their own definition begun ([V10](../v/V10_published_blade_definitions.md), gap G1); the Gmsh solid benchmark (L10, #560) done. To do: a register of every exported quantity and its check, the rest of V10, the Gmsh solid against the native solid (G3) |
| LT3 | Downstream loop and global validation in the orchestrator (#483) | Five downstream packages on one release, none passing `trailing_edge="pinch"`, consumer checks required, an orchestrator study for every published blade | In progress: medial bond rule in the section model done (section model #441); shell-fem example on the medial edge done (shell-fem #205); first published-blade edgewise check measured (the old gap was not the kernel's); five packages move to 0.9.18 next; whole-chain studies (G2) and curved axes (G4, step C3) left |
| LT4 | Design use (#484) | One optimisation and one uncertainty study run in CI as examples, derivative error stated | In progress: decisions 0055 and 0056 and rows LV0 to LV6a done; exact section-property reference, a geometry-only optimisation and a tolerance study (G8) left |
| LT5 | Generality and speed (#485) | A run-time budget met on the largest published blade, measured in CI | In progress: P1 and the CI tiers (#478) done; counts that drop along the span (G7), the budget on the largest published blade and the solid's area order (G10) left |
| LT6 | Record that the stable API has settled (#486) | Four criteria met and recorded in a decision; no version bump | To do, after LT1 to LT3 |

Ten further steps, accepted by the maintainer on 26 Dec with the recommended choice on
each open question, fill gaps no row above covered. Each belongs to the phase named.

| Id | Step | Phase | Choice of 26 Dec |
|----|------|-------|------------------|
| G1 | Published blades against their own definitions: outer shape, web and cap places, mid-bay probes; cases read a data checkout and skip without one | LT2 | Started first |
| G2 | Every published blade through the whole chain in the orchestrator, the beam against the shell included; each miss narrowed to one tool | LT3 | After the medial bond rule and the shell example fix merge |
| G3 | The layered solid against an independent Gmsh solid (row L10) | LT2 | Uses the Gmsh solid wrapper of #560; after LT0 |
| G4 | Curved axes taken downstream (step C3) | LT3 | After BD3 |
| G5 | One blade definition record (rows BD2 to BD6) | LT1 | Started alongside G1 |
| G6 | A face along `y`, such as a box section (#565) | LT2 | An arc-length outline beside `y(x)`, opt-in |
| G7 | Element counts that drop along the span | LT5 | A span size law `h(s)`, with five-node transitions where the solid follows |
| G8 | A worked optimisation, manufacturing tolerances to the mesh, an exact section-property reference | LT4 | Geometry-only optimisation in the kernel first; the exact reference first of all |
| G9 | Rest of the door freeze (DL6 to DL9) and the five duplicate routine families left after TW1 to TW5 | LT1, LT6 | All five families, those outside `mesh` first |
| G10 | A run-time budget on the largest published blade, the solid's area error at second order | LT5 | Budget set at 1.5 times the first measurement |

#### Label margins, node velocities and zero sets (LV, decisions 0055 and 0056, 2026-12-25)

The maintainer asked on 23 Dec for a plan for three additions and on 25 Dec to go ahead
with the recommended structure: mesh node velocities that follow the surfaces a node
lies on (decision 0055), a margin on every label and a zero-set kind on every distance
record (decision 0056). Issue #507 tracks it. Every row is additive and no golden
number moves. One pull request per row, run in this order: LV0, LV1, LV3, LV4, LV6a,
LV6, LV7, LV2, LV5, LV8, LV9.

| Id | What | State |
|----|------|-------|
| LV0 | Decisions 0055 and 0056, these rows, the references in `docs/references.bib` | Done (this pull request) |
| LV1 | `DistanceRecord.zero_set` (`"boundary"`, `"superset"`, `"unknown"`); the four cases where CSG stops being a distance as V1 rows and tests; R4 Limit 10 | Done (#510) |
| LV2 | `sdf.require_zero_set`, `erosions_of_supersets`, `ZeroSetError`: the Newton solves (`GeometrySolver.project`, `intersect`), the zero loops and the area method refuse a tree that erodes a `"superset"` field that is not exact inside; a `"superset"` root is read with a `"zero_set"` event by the zero loops (a raise there would refuse two circles whose boxes overlap); a stalled projection is a `"stall"` event (zero loops, `snap_oml`, `snap_wall_mid`). Run locally on nine published blades of the private checkout, root cylinders included: 1,326 erosions, none of a superset | Done (#531) |
| LV3 | `FieldSample.margin` (default `+∞`) and one rule per combinator (R4.35), checked by brute force; the catalogue's section-property time within 5 % (measured: within run-to-run noise of about 8 %) | Done (#524) |
| LV4 | `sdf.margin_gradient` (`∇μ` by the closed forms of `field_gradient`); `sdf.label_ties` with the rival member; the whole-section tiling check compares the field's tie pairs with the boundary method's shared edges (SG-044 and SG-045 are fixed on main, so this guards them) | Done (#528) |
| LV5 | `sdf.label_rates(node, plus, minus, h, bounds)` returns `LabelRates`: the design rates of area, first and second moments of every labelled region by Hadamard on the zero set and the label lines `{μ = 0}` (R4.36), with no area integrated; second order on smooth boundaries, first order where a label line meets the zero set. Against the boundary method label by label on a section in cap and web thickness: within $10^{-3}$ m²/m. Left for later: reading these rates from `FieldDerivative.jet` for the area method | Done (#536) |
| LV6a | Every shell mesh node carries a parameter record: trailing-edge bond nodes the bond and their arc along it, tip-closure and rib interior nodes host `"face"` and mean value coordinates on their face's boundary (`ShellMesh.node_face`, `mesh.face_coordinates`); the closure check covers every node | Done (#539) |
| LV6 | `mesh.node_velocity` for shell meshes: `NodeVelocity(geometric, gauge, rank, condition, events)`, rank from the skeleton, the conditioning event; `node_jacobian` read from it; a new R13 section | To do (after LV6a) |
| LV7 | V2 checks (face nodes, joint and corner rows, the joint line against an independent intersection, mesh independence, area derivative by Hadamard, conditioning of two planes); the V8 row on sliding `t` closed for node velocities; a worked example | To do (after LV6) |
| LV8 | The same for the section and layered solid meshes; `node_position_covariance` can take the geometric part | To do (after the solid cap-join stages) |
| LV9 | Release notes, tiers for the new names, consumers told | To do (last) |

#### Consumer adapter gaps (to do)

Maintainer rule (12 Nov): a consumer hands all of its geometry to the kernel. Anything
a consumer's adapter still has to compute, convert, approximate or refuse is a kernel
to-do, listed here until the adapter can drop it. The list comes from building a kernel
blade out of a parametric shell-model consumer's inputs (law-defined planform, airfoil
family with a root-circle blend, webs, caps, ribs, stringers) and out of windIO files.

| Id | What the adapter does today | What the kernel should do | State |
|----|-----------------------------|---------------------------|-------|
| G1 | Maps windIO `nd_arc` itself, because the reader used `x/c = 1 - 2 min(s, 1 - s)` (webs 25–290 mm off on a 15 MW blade) | Place arcs on the section the blade has at that span (`blade/windio_arc.py`) | Done (K9, #58) |
| G2 | Refuses suction and pressure caps with different chord bands | Per-side cap windows (`CapPlacementRule.from_side_windows`, `cap_windows` returning a mapping) | Done (K9, #58) |
| G3 | Cannot pass a web through its two attachment points (one chord position per web) | Two-foot webs: `web_positions` pairs of (suction, pressure) fractions | Done (K9, #58) |
| G4 | Works round partial-span webs kept root to tip (BG-036) | Web span window from the `nd_arc` grid; layout steps down where no web is live | Done (K9, #58) |
| G5 | — (found on the way) | A single-cell tip at a coarse `h` lost its tip closure (4-node ring); the loop now closes on at least five nodes | Done (K9, #58) |
| G5b | Could not get within 0.1 mm at a trailing edge however many stations it added | Station airfoils pass through their given points; round trailing ends and bases listed as points are kept (BG-042, BG-043) | Done (K9, #58) |
| G5c | Saw webs start and end at the nearest mesh station | Partial-span web ends are forced stations (BG-045) | Done (K9, #58) |
| G6 | Bisects stations until the loft is within 0.1 mm of its own analytic surface (81 stations become a few hundred) | Take the outer shape as laws or a callable `section(z)` and refine stations to a stated tolerance | Done (`BladeGeometry.from_section`; linear samples, no second morph) |
| G7 | Adds quarter-point probes because the airfoil morph changes rule (smoothstep or linear) when one station is at least 60 % thick and the next is not | One documented morph rule, or the rule as an explicit option | Done (`airfoil_morph`: auto, smoothstep, thickness, linear) |
| G8 | Converts every chord fraction: its fractions are measured from the pitch axis on the chord law, the kernel's on each station's own x extent (they differ across a root blend) | Accept positions in metres from the pitch axis, or a reference chord law | Done (`web_x_from_pitch`, `cap_x_from_pitch`, `Stringer.position_m`, `chord_fraction_from_pitch`) |
| G9 | Flips the twist sign | State the twist convention in `Station` and offer the other sense | Done (`twist_sense`: `nose_up` default, `nose_down`) |
| G10 | Leaves `merge_cap_and_skin` off: with it on the caps vanish from the shell graph and one cap run meshes a degenerate triangle | Fix; add to the bug log | Done (BG-040: keep the cap partitions on the merged cut) |
| G11 | Records a cap-edge difference (up to 17 mm on a root circle): the kernel cuts the edge at `x` on the cap mid-plane, the consumer at `x` on its node surface | Choice of the surface the edge is measured on | Done (`cap_edge_reference`: `midplane` default, `outer`) |
| G12 | Refuses tilted webs | A tilt angle on a web (two-foot webs already carry the geometry) | Done (`web_tilt_deg` on a chord-fraction web) |
| G13 | Refuses webs with different layups; one cap thickness for both sides | Thickness per web and per cap side | Done (`spar_cap_thickness=(suction, pressure)`, `shear_web_thickness` one value per web) |
| G14 | Refuses wall nodes on the outer surface (`wall_reference = oml`) | A reference-surface option for the shell graph (mid-surface, OML) | Done (`wall_reference`: `mid` default, `oml`) |
| G15 | Refuses stringers whose chord position or height varies along the span | Stringer position and height as span laws | Done (`Stringer.position_law`, `Stringer.depth_law`) |
| G16 | Finds windIO spar caps by layer name (`spar`, `cap`); a file that names layers by keypoint (10 MW) gets none | Identify caps by structure (the band between the web feet, uniaxial material) or take an explicit list | Done (`cap_id`: name rule default, `between_webs`, or a name list; BG-041) |
| G17 | Sums ply thicknesses itself for skin, cap and web | Thickness per partition from the stack (decision D4) | Done (`StackThickness.from_layup`, `StackThickness.from_windio`) |
| G18 | — | Webs that cross between stations (BG-037) | Done (web anchors follow the placed arcs) |
| G19 | Splits rib and tip-closure polygon cells into triangles for a solver element that takes triangles. A fan split at a reflex corner put a triangle outside its cell, over the next one (0.09 % extra rib and tip area at a production size; nothing raised because each triangle was rewound to positive area) | Ship a valid split of each polygon cell (through reflex corners, every piece inside its cell, a piece outside raises), so the consumer takes cells or triangles from the kernel | Done (0.9.3 meshes rib and tip cells as triangles, unstructured, with boundary recovery; `tests/test_rib_triangles_cover_cells.py` checks no fold and no overlap per station plane) |
| G20 | Keeps its own blade mesher with curved 8-node quads, because the kernel's shell mesh is linear (4-node quads, 3-node triangles); its kernel-cut strip mesher is deprecated (maintainer, 2026-12-01) and the station mesher is to go once this is done | Optional higher-order shell mesh: mid-side (and centre) nodes placed on the partition patch from its analytic surface (decision 0017), same partitions and node sharing | Done in the kernel (decision 0021): `mesh.quadratic_shell_mesh(mesh, geo)` gives 8-node quads and 6-node triangles with mid-side nodes on the partition patches (no centre node); next the consumer takes it through its kernel-mesh builder and drops its station mesher |
| G21 | Asks for the ruled mesher's region names (`cap_su`, `te_su`, ...) after `shell_mesh(geo, h=...)`, which since #113 returns the partition mesher's names (`spar_cap_suction_surface`, ...); one shell-fem test fails against `main` ([V6](../v/V6_consumer_compatibility.md)) | One set of region names for both meshers, or a stated map from the old names to the new | Done: the consumer moves to the partition names; the kernel keeps one scheme and ships no map (decision 0020, maintainer 2026-12-01; shell-fem#33) |
| G22 | Keeps `method="ruled"`: the partition mesher meshes a web with a `region_graph` span window over the whole span, and `web_x_from_pitch` cannot drop a web where it is absent (BG-066) | A web span window the section honours, so both meshers follow it | Done: `section_at` drops a web outside its `WebMember` window (`SectionGeometry(absent_webs=)`), the partition mesher follows; the consumer can move off `method="ruled"` |
| G23 | Re-reads each element's run at the bay-root station so the laminate and its offset come from one station (BG-067) | One owning station per element, exposed, with every per-element shell field from it | Done (#174) |
| G24 | Gets a far finer ruled mesh than `h` asks for (44,120 elements at `h` = 1 m on a 210-station loft), so its move to 0.9.7 is held (#175) | Chordwise edges graded by curvature as in the partition mesher; span stations that follow `h` where the loft is smooth | Done: chordwise edges graded (BG-068); mesh anchors are topology events, not every defining station (BG-069, maintainer 2026-12-03) |
| G25 | Its partial-span web (per-web `shear_web_thickness`) raises outside the window once the section honours it, blocking the move to the partition mesher (BG-070) | Per-web values that follow the live webs | Done: the thickness list follows the layout resolution's `web_indices` |
| G26 | Reads a windIO file's outer shape itself (planform, aerofoils, reference axis) and hands the kernel stations or a `section(z)`, because the library read only the `structure` block; the full reader was example 08's | `read_windio_outer_shape` and `BladeGeometry.from_windio` in the library, windIO 2.x, with an optional `BladeConcept` in the file's outer mould line; `write_windio(version="2.0")` round-trips | Done (decision 0027; BG-071 fixes the reader's mirrored twist) |
| G27 | Tags skin elements by side from partition names it parses itself (the ply book's per-side layups, deck groups) | The skin side of each element on the mesh | Done: `ShellMesh.side` |
| G28 | Finds the root nodes to clamp, and the tip nodes, by filtering coordinates itself | Node sets on a mesh station | Done: `ShellMesh.station_nodes(index)` |
| G29 | Builds each element's material axis and its angle from the first edge (a solver's THETA) itself, with its own chord for ribs and the tip | Per-element reference axis and edge angle in the kernel's frames | Done: `mesh.shell.frames.element_axes` (span `+z`, chord fallback of decision 0026) |
| G30 | Places plies itself: staggered drop footprints, arc bands of windIO layers and the per-element stack, outside the kernel | Named layer extents placed on the mesh, overlapping and stacking, with mesh lines at their edges and stations at their drops | Done: `structure.LayerExtent`, `mesh.apply_layer_extents`, `drop_stations` (decision 0028). windIO skin, cap and web layers placed as extents (`blade.windio_layer_extents`; web layers cover their web whole, #251). Section cuts: `blade.cut_layer_assignment` gives each mid-surface segment its keys and thicknesses from the same extents (#253). `apply_layer_extents` keeps a covered skin element's outer face on the mould line (#255) |
| G31 | Would have to flip the kernel's curvature signs to its element normals and rebuild the principal direction in 3D from `theta` on the partition's parametrisation, to feed a shallow-shell element | Curvature signed against the element normal, principal frame in 3D and the curvature tensor `b` (decision 0029) | Done (`element_curvature` / `node_curvature` with `orient="mesh"`; keys `d1`, `d2`, `normal`, `b`) |
| G32 | Staggers plies across a wall itself: rebuilds each host's arc length to keep a ply edge a fixed distance in metres from the cap edge, and would need a mesh line at every ply edge | Band edges in metres from a host edge, the host's width, and partial layers spread over the element their edge crosses | Done (decision 0031): `structure.Inset`, `blade.host_width`, `blade.resolve_insets`, `LayerExtent(mesh_lines="span")`, `LayerAssignment.layer_shares` |
| G33 | Cuts the blade twice (z and z + dz) and differences the two sections to get taper rates: each wall point's dX/dZ, dY/dZ and each wall's dt/dZ in the section frame. Needs equal topology at both cuts, a guessed step, and carries the difference error (`section_taper_from_geometry` in the section model) | Exact span rates of a section cut: per wall point d(point)/dz and per wall dt/dz, from the partition patches' analytic x_z and the thickness laws (decision 0017), in the cut's point order and frame. Geometry only | To do (#244) |
| G34 | Builds its own windIO blade because the kernel picks caps and the skin gauge by layer name: renames place-named cap layers `spar_cap:<name>` so the region graph sees them, sets the cap placement from side windows, and sums the whole-loop layers (gelcoat, veils, linings) for the skin itself | Caps and skin chosen by rule, not name: one `cap_id` for the cap gauge, windows, region graph and layout, and a whole-loop skin gauge | Done (#256): `blade_from_windio(cap_id=, skin_id=)`, `windio_gauges(skin_id=, cap_sides=)`, `WallRegionGraph.from_windio_structure(cap_id=)`, `windio_arc.cap_layer_sides_from_windio_structure` |
| G35 | Meshes the section's solid material itself on a kernel cut: offsets skins to the mould line, stacks layers and caps, lands web feet on the cap face, fills the trailing-edge wedge, sets each element's wall and fibre reference axes, and differentiates nodes by layer thickness (the section model's `section_mesh_from_cut`, BG-106) | A native partition-conformal solid mesh of a section, beside the shell mesh: structured `(a, n)` patches on the regions that tile the section (0042) with every layer interface a mesh line (0036), keys and frames per element, node parameters, layer-thickness velocities and span rates (BG-105). Decision 0049 | In progress: section-plane mesh `mesh.section_solid_mesh` (FD-009) with frames and derivatives; layered blade solid `mesh.layered_solid_mesh` on spans of one topology and across web ends (FD-010); other topology events and the consumers' move to do (#357) |
| G36 | Refines its own coupon meshes toward a corner (structured patches graded geometrically) to resolve the singular stress at free edges and ply ends, and cannot refine a blade cut (the section model's B2, BG-109) | Optional geometric grading in the section mesher toward band ends, web feet, cap ends and free edges, along the run and through the layers, conformity and column names kept | To do (#394) |
| G37 | Gives one laminate to a whole wall of a solid section mesh, so a blade whose plies stop part-way along a wall is refused or averaged (the section model's per-segment laminates) | `section_solid_mesh(extents=)`: layers that cover part of a skin, cap or web end on a mesh face there, the inner ones step out, and each element names its stack (`element_stack`, `wall_stacks`) | Done for the section mesh (#569, R14 Section 3.7). To do: the same in the layered solid |

Not kernel work: the trailing-edge bond and core fill are materials inside the section,
and plies, loads and solvers stay in consumers.

Maintainer decisions (10 Nov): the kernel produces the analysis shell mesh and
consumers use it without remeshing (Gmsh only for comparison in consumers);
skin and web mid-surfaces are quad patches, ribs and the tip closure polygonal
meshes; the tip closure is part of the skin shell, not a rib.

Status keys are **Steps 1–9**. Phase numbers in the body are historical names for
the same work; they are not extra steps.

| Step | Phase names in the body | What |
|------|-------------------------|------|
| 1 | — | Stabilise |
| 2 | — | Safety net |
| 3 | — | `structure/` member model |
| 4 | — | Sections assembled through `structure/` |
| 5 | Phase 1 (done), Phase 2 / 2d (after the remaining moves), Phase 3d | Target tree, then `SectionSpec` / `SectionOptions` |
| 6 | — | Seams with materials and meshing |
| 7 | Phase 5 | Completeness |
| 8 | Phase 4 | Exactness |
| 9 | — | Optional separate blade-model package |
| — | Phase 3a–c, 3e | Naming and plots; 3e is plots into `[plots]` |

| Step | What | State |
|------|------|-------|
| 1 | Stabilise: lint fix, naming fix, data clean-up | Done (PR #4, #5). Branch protection, consumer-name grep and mypy on `src/` added. `v0.4.1` was skipped; tagged `v0.5.0` |
| 2 | Safety net: golden numbers, API snapshot, downstream check script | Done (PR #6) |
| 3 | Member model in `structure/` (contributions, builders, assembler, span laws, span field nodes) | Done (PR #6) |
| 4 | Sections assembled through `structure/` (`section/assembly/plan.py`, `members.py`) | Done (PR #7) |
| 5 | Move to the target tree, one PR per top-level package; then `SectionSpec` and `SectionOptions` | **Done** — tagged `v0.5.0` |
| 6 | Seams with materials and meshing (thickness law protocol, named edges, forced stations, size fields, merged cap and skin option) | **Done.** Seams in this kernel; Gmsh and constitutive plies stay in consumers |
| 7 | Completeness (Phase 5 list below) | **Done** (7.1–7.10). Mid-surface patches and optional STEP (`[cad]`) shipped |
| 8 | Exactness (Phase 4 below). Tag 0.6.0 after mid-surface, plots extra, and alias removal | **Done.** Nose, insert polygons, linear loft scalars (`TableLaw`; PCHIP removed), mid-surface field from `shell_graph`, plots extra, and 0.5.x alias removal |
| 9 | Separate blade-model package | **Declined.** Consumers keep their own adapters |

Step 5 breakdown (Phase 2 complete; tagged `v0.5.0`):

| Slice | What | State |
|-------|------|-------|
| Phase 1a/1b | One shape model: CSG shapes are `SDFNode` subclasses, compile step removed | Done (PR #8) |
| Phase 1c | One polygon gateway: `section/boundary/polygons.py` (Shapely then; GEOS `PolygonOps` now) | Done (PR #9) |
| `sdf/`, `integration/`, `frames/` | Move to the target tree | Done (PR #10, #11, #12) |
| 5a | `props` → `properties`, `recipes` → `walls` | Done (PR #13) |
| 5b | `constructive` into `boundary` and `properties` (`export.py` → `boundary/walls.py` and `cores.py`; `labels` and `emitters` → `boundary/`; `properties.py` → `properties/polygons.py`) | Done (PR #14) |
| 5c | `placement` into `layout` | Done (PR #15) |
| 5d | `blade/` split `cut.py` (`shell_graph.py`) | Done (PR #16) |
| Phase 2 | `SectionSpec`, `SectionOptions`, `api` → `spec`; then tag 0.5.0 | **Done** (folder move + keyword aliases + wall-type registry). Tagged `v0.5.0` |

Decisions already made by the maintainer:

- Port the four-kind member model (wall partition, branch, region, transverse member),
  geometry only. Thickness is a law in metres; plies and layup libraries stay downstream.
- The parametric layout catalogue (`{X}{Y}-{Z}`, 40 layouts) stays the front door. Each
  id compiles to a list of contributions. Ribs are a second, spanwise axis of a concept,
  not a fourth letter in the code.
- Spar caps stay a separate stacked wall layer under the skin, so geometry is unchanged.
  A merged cap and skin laminate (one wall on the combined midline) becomes an opt-in
  section option in step 6.
- The public name for webs is `ShearWeb` (blade-anatomy term). `SpanWeb` was
  removed in 0.6.0.
- `sdf/` stays self-contained: nothing in it imports `section/` or `blade/`.
- `section/` stays one package, with subpackages in pipeline order (decided 6 Nov).
- Release tags are made by the `release` workflow when a release PR merges
  (decision 0013, 22 Nov; it replaced "maintainer only").
- This package is the source of truth for **blade geometry parameterisation**
  (airfoils, planform, layout catalogue, gauges in metres, members, span topology,
  `shell_graph`). It compiles published windIO (and parametric) inputs into
  `BladeGeometry` for suite benchmarks. Source YAML stays in the private
  private blade data. Constitutive plies, loads, solvers and Gmsh stay in
  consumers. `src/` names no consumer.
- Plots live in `implicit_geometry_kernel.plotting` behind `[plots]`; root
  `plotting/` was removed in 0.6.0 (decision 1).
- The mid-surface query field is a view of `shell_graph`, not `(oml + cavity) / 2`
  as the spec (decision 2).
- Older demos under `examples/demos/` stay; port them onto `SectionSpec` /
  `SectionGeometry` / `BladeGeometry` / `shell_graph`. Do not delete (decision 3).
- Seams with materials and meshing live **in this kernel** (step 6). A Gmsh driver
  and ply ABD/PCOMP do not. No third blade-model package (decision 4; step 9 no).
- Public docs describe the three geometry products and roles. `src/` and `tests/`
  must not name consumer packages (`tests/test_consumer_names.py`). Scripts and
  `docs/internal/FORK.md` may name checkouts.
- Kernel mesh is `build_shared_quadtree`. Optional extra `[mesh]` (`gmsh`) is
  the Gmsh benchmark wrapper `mesh.gmsh` (decision 0019, 2026-12-01). `[cad]` / STEP patches shipped after
  step 6.
- 0.6.0 closes the deprecation window: mid-surface exactness, plots extra,
  alias removal. Maintainer tags it.

## How to work on a step

Every PR must show that it changes no numbers, except PRs in the exactness step, and
those state the size of each change in the PR body.

```bash
ruff check src tests scripts examples
python -m pytest -q                                # includes tests/test_snapshots.py
python scripts/snapshots.py                        # golden numbers and API, no update
python scripts/check_consumer.py PATH/TO/CONSUMER  # each downstream checkout
```

- **Golden numbers** (`tests/golden/*.json`, relative tolerance 1e-9): section
  properties, midline strips and cell loops for every catalogue layout at 0, 15 and 35
  degrees of twist, plus a lofted blade cut at five stations. Regenerate with
  `python scripts/snapshots.py --update` only in an exactness PR, and say why.
- **API snapshot** (`tests/golden/api.json`): new public names pass; a changed or removed
  signature fails. Regenerate only when the change is intended and in the changelog.
- **Downstream check**: run `scripts/check_consumer.py` against each package that pins
  the kernel. It installs this checkout and runs that package's tests.
- **One concern per PR.** Moves and renames go in their own PRs, apart from logic
  changes.
- **Deprecate, then remove.** An old import path stayed as an alias module for one minor
  release (pattern: `import <new> as _moved; sys.modules[__name__] = _moved`) and was
  listed in the changelog. Those 0.5.x aliases were removed in 0.6.0.
- Add an entry under `## Unreleased` in `CHANGELOG.md` for every PR.
- Never push to `main` directly.

## Target architecture

The kernel is a general-purpose library for blade and wing section geometry, and the
source of truth for that **parameterisation**. It names no consumer in `src/`: no
repository-specific code paths, options or defaults. A consumer pins a release tag,
imports the public API, and keeps adapters (mesher, ply stacks, solvers) on its own
side. The three products — integrated properties, wall midlines / `shell_graph`,
cell wall loops — are the shared geometry for beam FE, thin-wall section models,
constitutive thickness, and conformal shell FE.

Layers, with imports pointing down only:

```
contract  <-  sdf / integration / frames  <-  structure  <-  catalogue  <-  section  <-  blade  <-  extract
```

Extras (`plotting` `[plots]`, leftover `mesh` `[mesh]`, `blade.cad` `[cad]`,
`profiling.py`) are not layers. Geometry modules must not import them. The
in-kernel mesh is `integration/quadtree`. Consumers use `shell_mesh` as
it is; `mesh/gmsh/` is the optional Gmsh benchmark wrapper (decision 0019).

- `catalogue/` holds WX-Y-Z-NR tokens; it imports only itself (and `contract`).
- `structure/` defines what members exist (wall partitions, branches, regions,
  transverse members) in geometric terms only.
- `section/` turns them into exact walls, midlines and properties at one station.
- `blade/` lofts stations and places transverse members along the span.
- Constitutive plies, Gmsh, solvers and loads stay out of the kernel. Step 6
  defines seams (`ThicknessLaw`, named edges, size fields) so consumers plug in.

### Robustness rules

| Area | Rule | Enforced by |
|------|------|-------------|
| Agnostic | No consumer names, paths or special cases in `src/` or tests. Docs describe products and roles | `tests/test_consumer_names.py` (src and tests) |
| Public API | Only names in the top-level `__all__` and `contract/` are public | API snapshot test |
| Versioning | Semantic versions; removals only in a minor release (pre-1.0) after one release of deprecation warnings; tags never move. Releases stay on 0.9.x; do not tag `v1.0.0` (maintainer, 11 Nov: the public API is not worked out) | Changelog; tags by the maintainer |
| Main branch | Every change through a PR with green CI (lint, doc links, tests on Python 3.11 to 3.13, examples, wheel build, consumer suites) | Branch protection on `main`, no bypass |
| Releases | A `v*` tag equals `v` + `__version__`; wheels go to PyPI only when publishing is switched on | `release.yml` |
| Docs site | Manual (the Markdown tree) plus an API reference from each package's `__all__`; built on every PR with warnings as errors, published to GitHub Pages from `main` | `docs.yml` |
| Contributor files | CITATION.cff, CONTRIBUTING, SECURITY, issue and PR templates, Dependabot, pre-commit, API stability policy; rules in AGENTS.md, scope in SCOPE.md, decisions in docs/decisions/, CODEOWNERS | CI coverage report with a floor |
| Module size | `mesh/shell/shell_mesh.py` (2625 lines) and `mesh/tables/tables.py` (1238) split by job in 0.9.4, no behaviour change; old module names still resolve every helper | mypy `check_untyped_defs` on `mesh/` |
| Figures | PNGs rewritten only past 0.5 % changed pixels; mesh exports untracked; cross-machine font differences still exceed that, so regenerated PNGs are committed only when the example's subject changed | `figure_io.write_png` |
| Geometric robustness | Exact decisions (robust predicates), constructions with a stated error order, SDF nodes declare exact distance or Lipschitz bound, no epsilon guards or silent repairs (decision 0048) | Plan rows RB1 to RB8 |
| Numbers | Results reproducible between releases unless the changelog says otherwise | Golden-number test |
| Dependencies | Runtime: numpy, numba, scipy (BG-102: the aerofoil spline and the Delaunay and Voronoi fills take one path). Offset/overlay: ctypes ``libgeos_c`` (system/conda GEOS). Extras: matplotlib, cadquery, gmsh, pyyaml, contourpy | Core-install CI job |
| Typing | Ships `py.typed`; public API annotated; strict (`disallow_untyped_defs`) on structure, contract, frames, catalogue and extract, roadmap in `docs/d/D2_contributing/typing.md` | mypy on `src/` in CI |
| Docstrings | Public functions and classes documented; floor 69 % with plotting excluded, raised as coverage grows | `interrogate` in the lint job |
| Tests | Tests of 4 s or more are marked `slow` in `tests/conftest.py`; PRs run the full suite on Python 3.13 and fast tests elsewhere | `tests.yml` |
| CI installs | Dev and docs extras resolve from `requirements/ci.txt`; the core-install job stays unpinned | `tests.yml`, `docs.yml` |
| Releases page | A tag makes a GitHub release with its changelog section and the wheel | `release.yml` `github-release` |
| Security scan | CodeQL on Python and workflows, weekly and on PRs | `codeql.yml` |
| Traceability | Issue first, PR says `Closes #N`, changelog lines end with the PR number | [workflow standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/workflow.md), PR template |
| Data | No private blade inputs in the repo; examples that need them skip without a local clone | Example 09 pattern |
| Submodule use | `pip install -e path/to/kernel`, no build step or generated files | Wheel-build job |

### Target tree

The end state. Every phase moves code toward it, and nothing is added outside it.

```
implicit_geometry_kernel/
  contract/        hand-off types (public)
  geos/            ctypes libgeos_c, WKB, kernel Polygon (C++ swap surface)
  sdf/             distance fields, self-contained
    nodes/           base, primitives, csg, bbox, tagged, span, lofted   (done)
    kernels/         numba kernels: primitives, polygon, grid, csg, transforms   (done)
    shapes/          airfoil and NACA fields   (done)
    solve/           GeometrySolver
  integration/     shoelace sums; quadtree/ (tree, soa, marching, moments, quadrature)   (done)
  frames/          section frames; tensors/ (inertia, moments, forces, thickness)   (done)
  structure/       contributions, builders, assembler, span laws   (done)
  catalogue/       WX-Y-Z-NR tokens (not inside section/layout)
  section/         in pipeline order:
    spec/            SectionSpec, SectionOptions, validation
    layout/          station layout, through-thickness anchoring   (done)
    walls/           one module per wall type, registered (skin, cap, web, core, insert)   (done)
    assembly/        plan, members, MultiCellSection
    boundary/        polygons, walls, cores, emitters, labels   (done)
    midlines/
    junctions/
    cells/
    properties/      including polygons.py from constructive   (done)
  blade/           loft façade, stations, cut, shell_graph, oml, concepts/, topology/
  extract/         marching (zero loops), curves (feature curves)
extras (not layers):
  plotting/        [plots]
  mesh/            leftover [mesh] convenience (not the kernel mesh)
  blade/cad.py     [cad] STEP writer
  profiling.py     optional timers, not on root __all__
```

Rules that keep it fixed:

- At most three levels: package/subpackage/module.py. Exception: a former oversized
  module may become a subpackage (`blade/topology/`, `sdf/kernels/`). No further nesting.
- Modules are 400 lines or fewer; packages hold 12 modules or fewer. A file that grows
  past the limit splits within its own folder.
- The import-boundary tests enforce the layer order.
- `tests/` and `docs/` mirror `src/` folder for folder.

Large modules and where they go:

| Module today | Split into |
|--------------|-----------|
| `integration/quadtree.py` | Done: `quadtree/tree.py`, `soa.py`, `marching.py`. Object-model `refine.py` / `refine_multi.py` dropped |
| `section/assembly/multicell.py` | webs, caps, skin and a short `section.py` (partly done by `plan.py` and `members.py`; ~261 lines) |
| `frames/tensors.py` | Done: `tensors/inertia.py`, `moments.py`, `forces.py`, `thickness.py` |
| `section/constructive/export.py` | Done: `boundary/walls.py`, `boundary/cores.py` |
| `integration/quadrature.py` | Done: `quadtree/moments.py`, `quadtree/quadrature.py` |
| `section/api/worker.py` | Done: `spec/build.py` (emit), `spec/prep.py` (cache key / sized assemble), `spec/worker.py` facade |
| `blade/cut.py` | Done: `cut.py` (SectionCut, walls, cells) and `shell_graph.py` (graph, partitions, topology diff) |
| `blade/loft.py` | Done: façade in `blade/loft/` (`loft.py`, `loft_tables`, `loft_cut`, `loft_fields`, `locked_loft`) |
| `blade/topology/map.py` | Done: `map.py` plus `map_walk` / `map_loft` |
| `blade/shell_graph.py` | Done: product plus `shell_graph_build` |
| `section/assembly/build_spar_caps.py` | Done: peel into `build_spar_caps_pads` |
| `plotting/plot_section.py` | Done: `plot_section_axes` / `plot_section` / `plot_section_hybrid` |

## Step 5 (continued): Phase 2 — one section input, no hidden settings

After 5c and 5d. This is still part of step 5, not a new status row.

- **2a.** `SectionSpec`, a frozen dataclass with one name per quantity: `layout`,
  `airfoil`, `twist_rad`, `gauges` (a `Gauges` object for skin SS/PS, cap and web,
  replacing both the thickness arguments and `zone_gauges_m`) and `webs` (x positions in
  metres, optional y anchors). It validates once in `__post_init__`; keyword alias
  rules live on `from_kwargs` / the helpers in `section_spec.py`.
- **2b.** `SectionOptions` for computational choices: outputs, props backend, quadtree
  settings (depth, max cells, band scale), sample counts, retain_mesh. The
  `SECTION_GEOMETRY_*` environment variables become defaults on this class (profiling
  may keep its variable; it does not change results).
- **2c.** `build_section_geometry(spec, options=SectionOptions())` is the only entry
  point. The keyword form becomes a thin wrapper that builds a spec and warns.
  `BladeGeometry.section_at` builds a `SectionSpec` internally.

## Step 5 (continued): Phase 2d — one place per wall type

**Done.** Station wall kinds dispatch on `SECTION_BUILDERS` (`on_shell_product`,
`polygon_by_surface`). `StiffenerWall` is a registered constructive kind. Label
helpers (`is_skin_label`) remain indexing, not a second kind registry.

Adding a member type means one module in `section/walls/` plus a registration,
with no edits elsewhere. Phase 2d **extends** the existing `structure` builders
and `SECTION_BUILDERS`. Do not add a second, parallel registry.

```python
class WallType(Protocol):
    kind: str
    def place(self, spec) -> list[WallInstance]                 # where it sits
    def field(self, inst) -> SDFNode                            # distance field
    def polygon(self, inst, boundary) -> Polygon                # exact solid
    def midline(self, inst, boundary) -> Polyline | None        # None for solids (cores)
    def junctions(self, inst, others) -> list[JunctionRule]     # how it meets other walls
```

- Each stage (assembly, boundary, midlines, junctions, cells, properties) loops over the
  registry and never tests names. Labels come from kind plus index, made in one place.
- Contract tests: a dummy stiffener type registered only in tests flows through to
  properties, midlines and cell loops without any edit in `src/`.

Member kinds (already in `structure/`):

| Kind | Lives in | What it is | Members |
|------|----------|------------|---------|
| Wall partition | section | extra thickness inside a footprint on the wall | skin, spar caps |
| Branch | section | own mid-surface meeting the wall; may have a free end and partial span | shear webs, stringers |
| Region | section | volume only, no mid-surface | cores, LE/TE inserts, bondlines |
| Transverse member | blade, at a station z | lies in the section plane | ribs, bulkheads, frames |

A rib is not a section wall type: it appears only in the cut at its own z. So it is a
second extension point at blade level (`TransverseMember`: name, z, region). A branch
with `extent=(z0, z1)` makes its ends topology events (existing `TopologyEvent`).

Concept model for the long term: `BladeConcept = SectionLayout + SpanwiseScheme`. The
scheme is a typed list of spanwise members (bulkhead, rib, frame, partial-span stringer)
with position and parameters. Short codes such as `2D-F` are named presets; the typed
spec is the source of truth.

## Phase 3: names a new reader can follow

Not a status-table step. 3d is already tracked as step 5.

- **3a.** Done: tracking codes in `src/` and `tests/` comments are plain sentences;
  history still lives in `docs/d/D7_bug_log/section.md`.
- **3b.** Done: `Airfoil` is the shape; `AirfoilSDF` is its field via
  `Airfoil.to_sdf()`. NACA maths lives in `sdf.shapes.naca`.
- **3c.** Done: one name per concept; dual names removed in 0.6.0
  (`CellPolygon`, `interpolate`, `SectionGeometry`, `web_offsets`, `ShearWeb`).
- **3d.** The tree moves (step 5). Moves only, no logic.
- **3e.** Plots: `implicit_geometry_kernel.plotting` behind `[plots]`; root
  `plotting/` removed in 0.6.0.
- Also: Done: leftover downstream package names stripped from live `docs/`
  (fork history stays in `docs/internal/FORK.md`).

## Step 6: seams with materials and meshing

The kernel defines small interfaces; the other side plugs in. The kernel imports
neither Gmsh nor a ply library. Adapters live in consuming tools, not in a
separate blade-model package.

| Seam | Kernel provides | Other side provides |
|------|-----------------|---------------------|
| Thickness | `ThicknessLaw` protocol: T at (z, s) in metres, plus footprint fields | a layup-based law built from a ply stack, with ply-drop tapers |
| Edges | partition and ply-drop edges as named curves at every station, plus forced stations (member ends, ribs) | the mesher conforms and maps names to physical groups |
| Size | distance, thickness and curvature fields | the mesher's size callback |

Also in this step: the merged cap and skin option (one wall laminate on the combined
midline instead of a stacked cap layer), opt-in, default off, golden numbers unchanged
when off.

## Step 7 (Phase 5): completeness

Each gap is closed with a worked example and a test. Order of need:

1. **Done.** Transverse members (ribs, bulkheads, frames) with rib faces in the
   shell graph (`TransverseMember`, `BladeGeometry.transverse`, `ShellGraph.faces`).
2. **Done.** Branches with free ends and partial span (stringers).
3. **Done.** CST airfoils, thickness-ratio families about the camber line, flatback/blunt TE with
   a set TE thickness, Selig and Lednicer readers, interpolation by t/c.
4. **Done.** Span laws linear (`TableLaw` / `np.interp`); PCHIP removed. Root cylinder to airfoil transition as a named law.
5. **Done.** Thickness fields over (z, s) with ply-drop ramps as geometry (law plus taper length).
6. **Done.** Named key points (LE, TE, cap edges, web feet) at every station.
7. **Done (OML).** Watertight OML surface mesh (STL/OBJ) from a quad span grid.
   Mid-surface patches per member and optional STEP behind `[cad]` shipped.
8. **Done.** Point queries: thickness, member and local frame at any 3-D point; distance
   to the OML; batched.
9. **Done.** Planform plus airfoil CSV reader and a windIO writer so a geometry round-trips.
10. **Done.** `validate()`: members leaving the span, too-thin walls, unclosed OML,
    with station and member named.

Out of scope on purpose: constitutive plies and stiffness; Gmsh; solvers; loads.
Geometry seams for thickness, named edges and size fields are step 6.

## Step 8 (Phase 4): exactness

Each change has a test that measures the error before and after against an analytic
reference. Golden numbers are regenerated in these PRs with the change stated.

| Gap | Today | Change | Check |
|-----|-------|--------|-------|
| Airfoil nose | surfaces looked up by x after a cubic resample, split at the smallest-x vertex (NACA 0015 upper surface 8e-5 c off at x = 0) | **Done.** split at the true LE (farthest from TE); NACA 4-digit thickness from the formula. The split is at the smallest-x point again since BG-194 (#589): the farthest point is not the foremost one on a thickened cambered section, and the spline rang beside a tabulated nose. The analytic check still holds | error against analytic NACA thickness at x/c 0 to 0.01 below 1e-8 |
| Mid-surface field | `(outer + cavity) / 2`, only a true mid-surface where thickness is uniform | **Done.** signed SDF of the `shell_graph` skin loop | `|phi|` at loop-run interiors vs graph midpoints on all 40 layouts below 5e-4 |
| Quadtree remainder | LE/TE inserts still integrated on a depth-7 quadtree | **Done.** emit inserts as polygons; keep the quadtree as a test cross-check | insert area and moments match shoelace sums to 1e-12 |
| Loft scalars | chord, twist, pitch axis, offset linear between stations | **Done.** linear only (`TableLaw` / `np.interp`); PCHIP removed — sparse knots invented curvature. Airfoils stay linear blends. Superseded for authored laws by [0014](../decisions/0014-smooth-authored-span-laws.md) (L2, L7) | golden `blade.json` stations match linear tables |

Polygon distance (`sdf_polygon`, winding-number sign) is already exact and stays.

## Standing work (not new steps)

- Older `examples/demos/` stay on the gallery (decision 3). Teaching, section
  demos, contract 01, feature-field loft and box-beam assemble use `SectionSpec`
  / `TagNode`.
- Kernel station/CSG mesh is `build_shared_quadtree` (`integration/quadtree`).
  `[mesh]` (`gmsh`) is the benchmark wrapper `mesh.gmsh` (decision 0019), not a
  production mesher. Consumers own ply
  ABD/PCOMP.
- G10/G11 are **closed for this kernel** (thin-wall adapter and PCOMP stay in
  consumers). The TE classifier park is closed (SG-032). `StackThickness`
  ramps at cap edges; cores sit on default `shell_graph.solids`
  ([MERGED_SHELL_GAPS](section/reports/MERGED_SHELL_GAPS.md)).
  `LoftedPolygonSDF` BVH (`accelerate` / `accel_at`) is shipped.
- Mapped loft freeze: loft webs follow intercept `DroppedWeb.index`; no
  per-blade branches in loft code ([blade bug log](../d/D7_bug_log/blade.md)).
- Efficiency is an **open scan**, not an infinite emit track
  ([PERFORMANCE_WORK_SUMMARY](section/reports/PERFORMANCE_WORK_SUMMARY.md)
  kernel scan 2026-11-10). Resume code only with a named timing; do not reopen
  Phase 15 Boolean shaving.

## Risks

- Silent number drift during moves: caught by the golden test.
- Downstream breaks: caught by the `consumers` CI job (`check_consumer.py` on each repository listed in the `CONSUMER_REPOS` variable) on each PR; consumers stay on tags.
- Large shape-model changes: done (Phase 1 landed in PR #8 without number changes).
