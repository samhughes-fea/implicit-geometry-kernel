# Phase 2 & 3 Implementation Script

# ========== PHASE 2: Graded Span Pitch Near Events ==========

# Read aft_patch.py
with open('aft_patch.py', 'r') as f:
    content = f.read()

# Update _narrow_strip_rows signature to accept topology_events
content = content.replace(
    'def _narrow_strip_rows(zs, loops, breaks, counts, affected, face, retired, guides, physical_face, h,\n                       *, grade_guides=True):',
    'def _narrow_strip_rows(zs, loops, breaks, counts, affected, face, retired, guides, physical_face, h,\n                       *, topology_events=(), grade_guides=True):'
)

# Add event proximity logic after the function docstring
old_narrow = '    active = np.flatnonzero(affected)\n    if not active.size:\n        return []'
new_narrow = '''    # Phase 2: Limit span pitch ratios near topology events
    event_z = [event.z for event in topology_events if event.bracket is not None]
    
    active = np.flatnonzero(affected)
    if not active.size:
        return []'''

content = content.replace(old_narrow, new_narrow)

# Add pitch ratio limiting logic before the "if not needs.any()" check
old_pitch = '        needs = (wmin > 0) & (dz > 100 * wmin)\n        if not needs.any():'
new_pitch = '''        needs = (wmin > 0) & (dz > 100 * wmin)
        
        # Phase 2: Insert additional rows near topology events to limit pitch ratios
        mid_z = (a + b) / 2
        near_event = any(abs(mid_z - ez) < 0.15 for ez in event_z)
        if near_event and dz > 0.06:  # Add row if span > 0.06m and near event
            extra.append(mid_z)
        
        if not needs.any():'''

content = content.replace(old_pitch, new_pitch)

with open('aft_patch.py', 'w') as f:
    f.write(content)

print('Phase 2: aft_patch.py updated')

# Update partition_mesh.py to pass topology_events to _narrow_strip_rows
with open('partition_mesh.py', 'r') as f:
    content = f.read()

# Find and update the _narrow_strip_rows call
old_call = '''    extra = (_narrow_strip_rows(z_list, loops, ring_breaks, seg_counts, affected, face, retired, guides,
                                physical_face, float(h), grade_guides=zs is None)
             if interrupted and (zs is None or refine_prescribed) else [])'''

new_call = '''    extra = (_narrow_strip_rows(z_list, loops, ring_breaks, seg_counts, affected, face, retired, guides,
                                physical_face, float(h), topology_events=topology_events,
                                grade_guides=zs is None)
             if interrupted and (zs is None or refine_prescribed) else [])'''

content = content.replace(old_call, new_call)

with open('partition_mesh.py', 'w') as f:
    f.write(content)

print('Phase 2: partition_mesh.py updated')

# ========== PHASE 3: Triangle-Aware Relaxation ==========

# Read aft_patch.py again
with open('aft_patch.py', 'r') as f:
    content = f.read()

# Update _relax_aft_quads to include closure triangles in quality check
old_relax_sig = 'def _relax_aft_quads(nodes, elements, loops, affected, ids, seg_start, ring_u, locked, physical_face, smooth,\n                     *, on_face: bool, handoff_rows=()):'
new_relax_sig = 'def _relax_aft_quads(nodes, elements, loops, affected, ids, seg_start, ring_u, locked, physical_face, smooth,\n                     *, on_face: bool, handoff_rows=(), include_triangles=True):'

content = content.replace(old_relax_sig, new_relax_sig)

# Update the quality check to include triangles when include_triangles=True
old_quality = '''    jacobian_after = linear_jacobian_quality(xyz, moving_elements)["scaled_jacobian"]
    if (jacobian_after.min() + 1e-10 >= jacobian_before.min()
            and not np.any((jacobian_before > 0) & (jacobian_after <= 0))):'''

new_quality = '''    quality_after = linear_jacobian_quality(xyz, moving_elements)
    jacobian_after = quality_after["scaled_jacobian"]
    
    # Phase 3: Check triangle quality if include_triangles
    tri_mask = [len(e) == 3 for e in moving_elements]
    if include_triangles and any(tri_mask):
        tri_jacobian = jacobian_after[tri_mask]
        tri_before = quality_after["scaled_jacobian"][:len(tri_jacobian)]
        if len(tri_jacobian) > 0 and tri_jacobian.min() < 0.15:
            return  # Reject if triangles degrade too much
    
    if (jacobian_after.min() + 1e-10 >= jacobian_before.min()
            and not np.any((jacobian_before > 0) & (jacobian_after <= 0))):'''

content = content.replace(old_quality, new_quality)

with open('aft_patch.py', 'w') as f:
    f.write(content)

print('Phase 3: aft_patch.py updated')

print('Phase 2 & 3 implementation complete')
