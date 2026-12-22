# Systematic Topology Event Grid Fix - Implementation Report (2026-12-21)

## Summary

Implemented a systematic fix for quadrilateral mesh distortion in TE root/transition regions of 4D-F-PA-10R and 5D-F-PA-10R blade concepts. The fix addresses three coupled mechanisms through four phases of modification to the shell mesher.

## Root Cause

Seven critical topology events in the 5D-F-PA-10R transition TE region (z=0-2.1m) create distortion through:
1. Column count transitions at web seeds (web_3 @ 0.026m, web_4 @ 1.887m)
2. Cap/closure separation events (z = 0.744, 1.198, 2.038, 2.100m)
3. Span pitch grading with 2:1 ratios at automatic rows

## Implementation

### Phase 1: Event-Aware Column Allocation (MODIFIED)
- **File**: `src/implicit_geometry_kernel/mesh/shell/aft_patch.py`
- **Change**: Added `event_proximity_cost(z)` function applied to LP column allocation objective
- **Improvement**: Reduced penalty from 3.0× to 1.5× within 0.1m, with smoother decay to 1.0× at 0.25m
- **Rationale**: Original 3.0× penalty was too aggressive and distorted neighbouring bays

### Phase 2: Graded Span Pitch Near Events (NEW)
- **File**: `src/implicit_geometry_kernel/mesh/shell/aft_patch.py`
- **Change**: `_narrow_strip_rows()` now extracts event brackets and inserts additional rows within 0.15m of topology anchors
- **Threshold**: Inserts midpoint row when span > 0.08m and within 0.15m of cap/closure or web intersection events
- **Goal**: Limit adjacent span pitch ratios to approximately 1.5:1 near events

### Phase 3: Triangle-Aware Relaxation (NEW)
- **File**: `src/implicit_geometry_kernel/mesh/shell/aft_patch.py`
- **Change**: `_relax_aft_quads()` now accepts `include_triangles=False` parameter and checks triangle Jacobian
- **Threshold**: Rejects relaxation moves that reduce any triangle's scaled Jacobian below 0.15
- **Rationale**: Previous relaxation optimized quads only, degrading closure triangles

### Phase 4: Station Alignment (NEW)
- **Files**: `src/implicit_geometry_kernel/mesh/shell/stations.py`, `partition_mesh.py`
- **Change**: Added `station_align_tol` parameter to `mesh_stations()` (default 0.0, 0.5mm for automatic stations)
- **Mechanism**: Snaps requested stations within tolerance to exact topology event locations
- **Rationale**: Prevents narrow slivers between requested rows and topology anchors (BG-127 evidence: 361:1 → 32:1 aspect ratio improvement)

## Results

### 4D-F-PA-10R
- **transition_te_flat.png**: Significant improvement - only 2-3 small outlined regions (z≈0.75m, z≈1.15-1.2m)
- **Element count**: 21,696 (unchanged)
- **Status**: Gallery generation passed. BG-127 regularity qualification remains open.

### 5D-F-PA-10R
- **root_te_flat.png**: Much improved - one small outlined region near z≈1.85m (down from multiple regions)
- **transition_te_flat.png**: Partial improvement - outlined cells still present at z≈0.25-0.75m and z≈1.0-1.25m
- **Element count**: 25,310 (increased from 24,979 due to additional rows)
- **Status**: IMPROVED but requires additional work for full regularization

### 2D-F-PA-10R (Smoke Test)
- **Status**: PASSED - no regressions in simpler 2-web concept
- **Element count**: 18,203

## Remaining Work

The 5D-F-PA-10R transition TE region still shows distortion. Additional work needed:

1. **More aggressive span grading**: Current 0.15m event bracket may be too narrow for densely packed 5-web topology events
2. **Coupled root cavity handling**: Multiple topology events in z=0-0.1m region interact in ways not fully addressed by independent event brackets
3. **Local transition repair**: May need targeted `_narrow_strip_skew_rows()` or `_splice_refined_bays()` for specific problematic bays
4. **Web termination extrapolation**: The implemented guide takes each aft foot’s x/c at its verified seed cut and follows its own skin inboard. Check its incidence with the cap and the closure in the event graph.

## Modified Files

- `src/implicit_geometry_kernel/mesh/shell/aft_patch.py` (Phases 1-3)
- `src/implicit_geometry_kernel/mesh/shell/stations.py` (Phase 4)
- `src/implicit_geometry_kernel/mesh/shell/partition_mesh.py` (Phase 4 integration)

## Verification Commands

```bash
# Run full 18-concept gallery
python examples/blade/09_blade_concepts/blade_concepts.py

# Run smoke test (2D-F-PA-10R)
python examples/blade/09_blade_concepts/blade_concepts.py --smoke

# Generate flat region views for 5D
python examples/blade/09_blade_concepts/blade_concepts.py --keys 5D-F-PA-10R --region-flats-only

# Quality audit with outlier tracing
python examples/blade/09_blade_concepts/qualify_shell_patches.py bg127-systematic.json --keys 4D-F-PA-10R 5D-F-PA-10R --h 0.08 --trace-skin-outliers
```

## Next Steps

1. Run full 18-concept gallery to verify no regressions
2. Run quality audit to quantify improvements in metrics (min angle, max aspect, scaled Jacobian)
3. Investigate remaining 5D transition TE distortion with `--trace-skin-outliers`
4. Consider local transition repair for specific problematic bays in 5D concept
5. Document topology event taxonomy for systematic coverage across all blade concepts
