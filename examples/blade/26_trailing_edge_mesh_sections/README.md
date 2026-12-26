# 26 · Trailing-edge mesh sections

The mid-surface mesh cut at a section (`probe_mesh`), drawn over the outer mould line
(OML) it was built from, at every trailing edge a blade sweeps through. The OML ends on
a smooth arc (root cylinder, round edge), on two vertices (flatback, truncated face) or
on one vertex (sharp aerofoil). With `trailing_edge="medial"` (decision 0030, the
default from 0.9.15) the mesh answers with a `trailing_edge_closure` across the face,
or with a `trailing_edge_bond` from the ring's trailing-edge vertex to the truncation
cut. The bottom row follows a 2 % face that closes to a sharp edge along the span,
through the station where the closure becomes a bond. The derivations are in
[R6 · Mid-surfaces, cells and the thin-wall idealisation](../../../docs/r/R6_midsurfaces_cells.md),
Section 3.9.

![The mesh section over the outer mould line at nine trailing edges](figures/trailing_edge_mesh_sections.png)

```bash
python examples/blade/26_trailing_edge_mesh_sections/trailing_edge_mesh_sections.py
```

## Checks

| # | Result | Equation | Largest error |
|---|---|---|---|
| 1 | The mesh section has a closure and no bond, or a bond and no closure, as the regime says, for six trailing edges and on all 51 stations of the closing face | (R6.20) | exact |
| 2 | The section is one closed ring under a closure; under a bond it has one node where three walls meet and one free end | | exact |
| 3 | The bond stops at the truncation point or the trailing-edge point; its root is the ring's trailing-edge vertex, on the mid-line behind the point where the stacks meet | (R6.21), (R6.22) | stop: $3\times10^{-10}$ m; root: 0.07 mm, 0.09 mm at most along the closing blade (0.9 mm before BG-115 was fixed) |
| 4 | Along the span the mesh changes from closure to bond at the station next to the zero of the margin | (R6.20) | one station (20 mm) |

Every cut is at a mesh station, so the dots are the mesh's own nodes.
