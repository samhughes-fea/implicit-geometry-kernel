# 37 · The end of a web in the layered solid

`mesh.layered_solid_mesh` meshes a chunk across the end of a web as one conformal mesh
(decision
[0050](../../../docs/decisions/0050-solids-follow-the-generalisation-rules.md) rule 7,
[R14](../../../docs/r/R14_solid_mesh.md) Section 3.6).

![The sections of the solid before the web's end and at the event's station](figures/web_end_in_the_solid.png)

```python
from implicit_geometry_kernel.mesh import layered_solid_mesh

geo = BladeGeometry(stations, "5D-F-LE-0R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004)
solid = layered_solid_mesh(geo, h=0.06, zs=[1.8, 1.9, 1.96, 2.1])    # the aft web ends near z = 1.946 m
```

```bash
python examples/blade/37_web_end_in_the_solid/web_end_in_the_solid.py
```

About 90 seconds.

## What happens at the web's end

The blade tapers until the cavity at the aft web closes, and the web ends there. The
spar caps change at that one station:

| | Before the event | Past it |
|---|---|---|
| Webs | five | four |
| Cap's extent | up to the aft web | up to the fourth web |
| Cap's thickness | thinned by the section's feasibility clamp, 0.36 mm at the event | 8 mm |

No ramp joins a step like that. The mesher takes the first station past the event as
the event's station and meshes both sections there on one set of lines, so the bays
either side share every node of it and nothing is tied. Where a web or a part of a cap
is gone, its elements stay in the mesh as the core's. In the event's bay the thin cap
closes linearly on the station, and the full cap starts from the station. The mesh's
provenance record says the event for each cap: where it is, the station it was moved
to, and the sliver that closes.

Choose the stations so that one falls just past the event: the event's bay is where
the mesh is approximate, and the record's `moved_m` says by how much.

Still refused with `TopologyChangeError`: a chunk that runs on past the web's end to
where the trailing-edge wedge reaches the web's place (a chunk from z = 1.85 to 3.0 m, for instance; example 25 shows it).

## Checks

| # | Result | Asserted | Printed |
|---|---|---|---|
| 1 | Every element is valid; every face is shared by at most two elements; no two nodes share a place | exact | 659 elements |
| 2 | Five webs in the bay before the event's station, four from it on | exact | 5, 4, 4 |
| 3 | The record says the event for both caps | on the station, sliver under 0.8 mm | 14.3 mm on, 0.36 mm |
| 4 | Away from the event's bay each cap has its sections' volume | $2\times10^{-3}$ | $1.4\times10^{-4}$ |
| 5 | In the event's bay the thin cap has half its section times the bay | within 0.005 | 0.499 |
