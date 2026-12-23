# Frames inventory — coordinate-frame safety baseline

**Audience: internal.** Programme status for frame tagging. Semantics and
transforms belong in [README.md](../u/U7_packages/frames.md) and [section_frames](../r/R1_frames/section_frames.md).

In this repository, live frame code is `src/implicit_geometry_kernel/frames/`.
Rows below that name the fork source's `*_precompute` / `*_utilities` packages or
`material_utilities` are the fork baseline (see [FORK.md](FORK.md)), not in-tree packages.

> **0.2.0:** the shell-frame home (`shell_frames/`: ply stress and strain rotations
> E ↔ M and the shell-solver load channels) and the beam stiffness transform
> (`section_frames/stiffness.py`) were removed. Ply transforms live in
> laminate-constitutive-model (`laminate_mechanics.stress_transformation`,
> `laminate_materials_3d.stress_rotation_3d`); see [FORK.md](FORK.md). Mentions of
> them below are history. The frame tags `FRAME_C`, `FRAME_E` and `FRAME_M` remain.

**Programme:** Coordinate-Frame Safety (WP0 baseline)  
**Date:** 2026-09-23  
**Authority:** this file is the programme status source. Semantics and transforms
remain in [`README.md`](../u/U7_packages/frames.md) / [`section_frames/`](../../src/implicit_geometry_kernel/frames/) /
`shell_frames/` (removed in 0.2.0). Cross-cutting MUST rules:
`docs/d/D2_contributing/api_standards.md`
and `ARCH-MUST-016` in
`MODULE_ARCHITECTURE_STANDARDS.md`.

**Tagging policy:** validated `FrameTag` is required at public / cross-package
boundaries carrying frame-dependent geometry, resultants, stresses, stiffnesses,
or tensors. Documented fixed-frame internal arrays may remain untagged.
Since plan CR14 a kernel output declares each array's frame and kind in
`FIELD_FRAMES` (`frames.tensors.typed`); `tests/canonical/test_typed_tensors.py` lists the
declared outputs and checks every array field is covered. New tags `D` (axis
section frame, decision 0035) and `xyz` (the swapped Cartesian order, R1.11).

**Frozen exceptions (not FrameTag members):**

| Exception | Rationale |
|-----------|-----------|
| NACA / SDF / chord authoring space | Pre-handoff geometry; label as authoring space, not `"geometry"` FrameTag |
| C / isoparametric ξ,η | Element kinematics |
| FE assembly index space | DOF numbering, not structural B/S |
| External-tool adapters | Project-specific / sectionproperties bridges |
| Display-only plot axis invert | Does not change stored `(X_*, Y_*)` |
| WP4.5 aliases (`y`/`z`, `FRAME_SECTION_YZ`) | Dated compatibility; see `WP45_SECTION_FRAME_RENAME_MAP.md` |

Classification: `frame-dependent` | `fixed-frame internal` | `not frame-dependent`.

Status: `compliant` | `remediation-required` | `N/A` | `dated exception`.

---

## Package classification

### Fork source: `*_precompute/module`

| Package | Class | Status | Notes / WP |
|---------|-------|--------|------------|
| `section_selection` | frame-dependent | compliant | FRAME-002/006/007 closed 2026-09-23 |
| `stiffness_selection` | frame-dependent | compliant | Uses `CoordinateFrameTransforms`; B via naming |
| `feasibility` | frame-dependent | compliant | FRAME-001 closed 2026-09-23 |
| `internal_force` | fixed-frame internal | compliant | B via `_XB`/`_YB`/`_ZB` suffixes; no local transforms |
| `utilities/stress` | frame-dependent | compliant | FRAME-003 closed — B touch lever arms via `rotate_S_to_B` |
| `utilities/effective_width_analyzer` | frame-dependent | compliant | Delegates B→S moments |
| `utilities/required_section_depth` | frame-dependent | compliant | Documents B moment; uses decompose helper |
| `utilities/effective_width_lookup` | not frame-dependent | N/A | Tabular lookup |
| `utilities/spanwise_schedule` | not frame-dependent | N/A | Span schedule only |
| `utilities/core_budget` | not frame-dependent | N/A | Scalar budget |

### Fork source: `*_utilities`

| Package | Class | Status | Notes / WP |
|---------|-------|--------|------------|
| `geometry_utilities/coordinate_frames` | frame-dependent | compliant | SoT |
| `geometry_utilities/section_contract` | frame-dependent | compliant | `BeamResultantVector.frame`; B midlines |
| `geometry_utilities/section_geometry` | frame-dependent | compliant | Legacy `rotate_chord_to_blade` removed; midlines use `chord_to_blade` |
| `geometry_utilities/section_properties` | frame-dependent | compliant | Authoring-space vs FrameTag via `frame_labels.normalize_section_properties_frame` |
| `geometry_utilities/section_models` | fixed-frame internal | compliant | Authoring models |
| `geometry_utilities/scale` | frame-dependent | compliant | Delegates transforms |
| `geometry_utilities/root_blend_model` | frame-dependent | dated exception | `frame: str` literals; review 2026-12-31 |
| `mesh_utilities/section_mesh` | frame-dependent | compliant | Canon B handoff + tests |
| `mesh_utilities/area_2d` | not frame-dependent | N/A | Kernel |
| `mesh_utilities/line_1d` | not frame-dependent | N/A | Kernel |
| `load_utilities/section_loads` | frame-dependent | compliant | Tagged resultants |
| `load_utilities/stress` | frame-dependent | compliant | Contour EB; S convention documented |
| `load_utilities/internal_force` | fixed-frame internal | compliant | B naming |
| `fem_utilities/section_shell_fea` | frame-dependent | compliant | Strongest canon tests |
| `material_utilities/laminate` | frame-dependent | compliant | E↔M via canon |
| `material_utilities/orthotropic` | frame-dependent | compliant | Legacy `rotation_matrix_theta` removed; use `ply_stress_transform_E_to_M` |
| `material_utilities/section_bind` | fixed-frame internal | compliant | Strip materials |
| `material_utilities/section_gauge` | fixed-frame internal | compliant | Count-native gauges |
| `material_utilities/section_layup` | fixed-frame internal | dated exception | Local shear rotate; review WP3/WP5 |
| `material_utilities/section_schedule` | not frame-dependent | N/A | Span reconcile |
| `material_utilities/section_sizing` | fixed-frame internal | compliant | S-authoring depth |
| `material_utilities/failure` | fixed-frame internal | compliant | FI in M via callers |
| `material_utilities/isotropic` | not frame-dependent | N/A | |
| `material_utilities/layup` | fixed-frame internal | compliant | Stack types |
| `integration_utilities/*` | fixed-frame internal | compliant | S by API name |
| `fatigue_utilities/*` | not frame-dependent | N/A | Stress histories tagged upstream |
| `parallel_utilities` | not frame-dependent | N/A | |
| `logging_utilities` | not frame-dependent | N/A | |

---

## Finding register

| ID | Severity | Owner | Evidence | Target WP | Status |
|----|----------|-------|----------|-----------|--------|
| FRAME-001 | critical | feasibility | `tc_iteration.py` inline S→B omits `Ixy` | WP2 | **closed** |
| FRAME-002 | high | section_selection | silent S-as-B in evaluation / property packing | WP2 | **closed** |
| FRAME-003 | high | utilities/stress | `compute_stress_at_touch_points_B` uses S touch X as B | WP2 | **closed** |
| FRAME-004 | high | section_geometry | exported unused `rotate_chord_to_blade` | WP3 | **closed** (removed 2026-09-23) |
| FRAME-005 | medium | orthotropic | public `rotation_matrix_theta` duplicates/misnames Tσ | WP3 | **closed** (removed 2026-09-23) |
| FRAME-006 | medium | section_selection | `SectionAppliedLoadData` / row loads untagged | WP4 | **closed** |
| FRAME-007 | medium | section_selection | `SectionFramePropertyData` typed but unvalidated | WP4 | **closed** |
| FRAME-008 | medium | section_properties | `frame="geometry"` ad-hoc string | WP4 | **closed** (authoring-space vocabulary) |
| FRAME-009 | low | conventions | no ARCH-MUST / template DoD for frames | WP1 | **closed** |
| FRAME-010 | low | coordinate_frames | missing `FRAMES_INVENTORY.md` (this file) | WP0 | **closed** |
| FRAME-011 | low | enforcement | no repo-wide transform-delegation AST gate | WP6 | **closed** |

---

## Baseline tests (WP0)

Existing focused coverage in this repo:

```bash
pytest -q tests/frames
```

---

## Status updates

Update this table as each WP closes a finding. Do not delete rows.
