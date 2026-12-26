# Phase 1 Implementation Only

# Read aft_patch.py
with open('aft_patch.py', 'r') as f:
    content = f.read()

# 1. Update function signature
content = content.replace(
    'def _mesh_clipped_aft_bays(zs, loops, breaks, held, hints, face, counts, affected, h,\n                          *, frozen_rows=None, changeover_rows=(), graded=False):',
    'def _mesh_clipped_aft_bays(zs, loops, breaks, held, hints, face, counts, affected, h,\n                          *, topology_events=(), frozen_rows=None, changeover_rows=(), graded=False):'
)

# 2. Add event proximity cost function
old_text = '    from scipy.optimize import linprog\n    from scipy.sparse import coo_matrix\n\n    nst, nseg = counts.shape'
new_text = '''    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    # Build event proximity map for cap/closure separations
    cap_closure_z = [event.z for event in topology_events
                     if event.kind == "cap_closure_contact" and event.change == "separation"]
    
    def event_proximity_cost(z):
        if not cap_closure_z:
            return 1.0
        min_dist = min(abs(z - ez) for ez in cap_closure_z)
        if min_dist < 0.1:
            return 3.0
        elif min_dist < 0.3:
            return 3.0 - 2.0 * (min_dist - 0.1) / 0.2
        return 1.0

    nst, nseg = counts.shape'''

content = content.replace(old_text, new_text)

# 3. Update edge cost calculation
old_edge = '                edge = arc(start, end, demand, 1.0 + 1 / width)'
new_edge = '''                proximity_cost = event_proximity_cost(zs[j])
                edge = arc(start, end, demand, (1.0 + 1 / width) * proximity_cost)'''

content = content.replace(old_edge, new_edge)

with open('aft_patch.py', 'w') as f:
    f.write(content)

print('Phase 1: aft_patch.py updated')

# Update partition_mesh.py
with open('partition_mesh.py', 'r') as f:
    content = f.read()

# Add _shell_events import
content = content.replace(
    'from implicit_geometry_kernel.mesh.shell.stations import (\n    _align_requested_stations, _anchor_stations, _band_events, _bracket_change, _event_cut,\n    _web_events, mesh_stations,\n)',
    'from implicit_geometry_kernel.mesh.shell.stations import (\n    _align_requested_stations, _anchor_stations, _band_events, _bracket_change, _event_cut,\n    _shell_events, _web_events, mesh_stations,\n)'
)

# Pass topology_events to _mesh_clipped_aft_bays
old_call = '''    retired = _mesh_clipped_aft_bays(
        z_list, loops, ring_breaks, held, hints, face, seg_counts, affected, float(h),
        frozen_rows=closure_trial.columns if closure_trial else None,
        changeover_rows=closure_trial.changeovers if closure_trial else (),
        graded=closure_trial.graded if closure_trial else False,
    )'''

new_call = '''    topology_events = _shell_events(geo) if zs is None else ()
    retired = _mesh_clipped_aft_bays(
        z_list, loops, ring_breaks, held, hints, face, seg_counts, affected, float(h),
        topology_events=topology_events,
        frozen_rows=closure_trial.columns if closure_trial else None,
        changeover_rows=closure_trial.changeovers if closure_trial else (),
        graded=closure_trial.graded if closure_trial else False,
    )'''

content = content.replace(old_call, new_call)

with open('partition_mesh.py', 'w') as f:
    f.write(content)

print('Phase 1: partition_mesh.py updated')
print('Phase 1 implementation complete')
