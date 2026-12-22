import re

# Read the file
with open('src/implicit_geometry_kernel/mesh/shell/aft_patch.py', 'r') as f:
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

with open('src/implicit_geometry_kernel/mesh/shell/aft_patch.py', 'w') as f:
    f.write(content)

print('aft_patch.py updated successfully')
