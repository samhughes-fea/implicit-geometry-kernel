with open('aft_patch.py', 'r', encoding='utf-8') as f:
    content = f.read()

# 1. Update function signature
content = content.replace(
    'def _mesh_clipped_aft_bays(zs, loops, breaks, held, hints, face, counts, affected, h,\n                          *, frozen_rows=None, changeover_rows=(), graded=False):',
    'def _mesh_clipped_aft_bays(zs, loops, breaks, held, hints, face, counts, affected, h,\n                          *, topology_events=(), frozen_rows=None, changeover_rows=(), graded=False):'
)

# 2. Add event proximity cost function
old_text = '    from scipy.optimize import linprog\n    from scipy.sparse import coo_matrix\n\n    nst, nseg = counts.shape'
new_text = '    from scipy.optimize import linprog\n    from scipy.sparse import coo_matrix\n\n    # Build event proximity map for cap/closure separations\n    cap_closure_z = [event.z for event in topology_events\n                     if event.kind == "cap_closure_contact" and event.change == "separation"]\n    \n    def event_proximity_cost(z):\n        if not cap_closure_z:\n            return 1.0\n        min_dist = min(abs(z - ez) for ez in cap_closure_z)\n        if min_dist < 0.1:\n            return 3.0\n        elif min_dist < 0.3:\n            return 3.0 - 2.0 * (min_dist - 0.1) / 0.2\n        return 1.0\n\n    nst, nseg = counts.shape'

content = content.replace(old_text, new_text)

# 3. Update edge cost calculation
old_edge = '                edge = arc(start, end, demand, 1.0 + 1 / width)'
new_edge = '                proximity_cost = event_proximity_cost(zs[j])\n                edge = arc(start, end, demand, (1.0 + 1 / width) * proximity_cost)'

content = content.replace(old_edge, new_edge)

with open('aft_patch.py', 'w', encoding='utf-8') as f:
    f.write(content)

print('aft_patch.py Phase 1 updated')
