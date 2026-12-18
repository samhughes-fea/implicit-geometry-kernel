# 36 · Plies that stop along the span in the layered solid

`mesh.layered_solid_mesh(..., layers=)` splits a layer of the geometry into sub-layers
along the span (decision
[0050](../../../docs/decisions/0050-solids-follow-the-generalisation-rules.md) rule 7,
[R14](../../../docs/r/R14_solid_mesh.md) Section 3.6). The geometry's own thickness
law gives the ramp; `layers=` says which sub-layer stops, and at which station.

![A strip through the skin, the cap and a web along the span](figures/ply_drops_in_the_solid.png)

```python
from implicit_geometry_kernel.mesh import SpanLayer, layered_solid_mesh

geo = BladeGeometry(stations, "2D-F-LC-0R",
                    skin_thickness=lambda z: 0.004 - 0.001 * ramp(z),      # thins by one ply
                    spar_cap_thickness=lambda z: 0.008 - 0.002 * ramp(z),
                    shear_web_thickness=lambda z: 0.006 - 0.002 * ramp(z))  # one ply on each face

window = (0.0, 1.5)                               # the ply is there up to the drop station
layers = {
    "skin_suction_surface:leading_edge": [SpanLayer(0.0015), SpanLayer(0.001, window), SpanLayer(0.0015)],
    "spar_cap_suction_surface": [SpanLayer(0.002, window), SpanLayer(0.003), SpanLayer(0.003)],
    "shear_web_0": [SpanLayer(0.001, window), SpanLayer(0.004), SpanLayer(0.001, window)],
    # ... every skin layer, cap and web alike
}
solid = layered_solid_mesh(geo, h=0.08, zs=[0.5, 1.0, 1.5, 2.0, 2.5], layers=layers)
```

```bash
python examples/blade/36_ply_drops_in_the_solid/ply_drops_in_the_solid.py
```

About 40 seconds.

## What stays where

| Wall | Sub-layers are listed | What stays | What moves |
|---|---|---|---|
| Skin, cap | innermost first | the outer mould line and the plies outside the one that stops | the plies inside it ramp outward onto them |
| Web | from its first face to its last | the mid-line | both faces; the plies either side of one that stops ramp onto each other |

A ply's elements end on a face at its drop station. Over the ramp the wedge between
that face and the plies that close on it is left open (the resin pocket). Past the
ramp the plies either side share their nodes. Where a web's row line closes, the strip
of skin between the feet of the two lines shuts with it: its hexahedra sweep to wedges
over the ramp.

A drop station must be a station of the mesh (`zs`). On a web, the plies that stop
must leave the mid-line in the ply (or on the row line) it is in: the web's junction
with the skin is a line of the mesh at every station. The mesher refuses anything
else with `TopologyChangeError`.

## Checks

| # | Result | Asserted | Printed |
|---|---|---|---|
| 1 | Every element is valid; every face is shared by at most two elements; no two nodes share a place | exact | 1182 elements |
| 2 | The stopped plies are only in the bays up to the drop station | exact | bays 0 and 1 |
| 3 | The ramp bay is short of a full bay by half the stopped plies' volume | within 0.01 | 0.502 |
| 4 | The bay past the ramp is full again | $10^{-3}$ | $7.6\times10^{-5}$ |
| 5 | Each web is 6 mm before and 4 mm after, about one mid-line | $10^{-9}$ m | $10^{-14}$ m |

The row line through the middle of the web in the figure is the web's junction with
the skin. It stands 0.2 mm off the web's mid-line (bug BG-121 in the
[bug log](../../../docs/d/D7_bug_log/blade.md)): the web's faces and thickness are
right, the line between its two middle rows is not.
