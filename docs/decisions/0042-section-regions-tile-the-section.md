# 0042. Section regions tile the section; both property methods read them

*Accepted 2026-12-12. Amends [0040](0040-trailing-edge-regions-tile.md) (from the trailing-edge
zone to the whole section) and [0032](0032-solid-geometry-for-benchmarks.md) (the
regions are a product, not only a benchmark export).*

**Decision.** The material of one section is one set of regions: skins, caps, webs,
cores, inserts, bonds, closures and foot bands, each an interval in `(a, n)` of its
host (decisions [0036](0036-position-through-the-wall.md) and
[0037](0037-position-around-the-wall.md)). They tile the section: every region is a
valid ring, no two overlap, and their union is the outer mould line.

The section properties have two integration methods, and both read these regions:

| Method | Backends | Boundary or mesh |
|---|---|---|
| Green's theorem on the boundary | `"hybrid"` (shoelace on polygon edges, the default), `"green"` (smooth curves behind the edges, [0023](0023-green-theorem-property-backend.md)) | the region's boundary |
| Quadrature over the area | `"quadtree"`, `"grid"` (debugging only) | the region's signed distance |

`"hybrid"` and `"green"` integrate every label emitted as a polygon by Green's theorem
and send residual labels to the quadtree. Polygons, SDFs and quadtree occupancy are
views of the one region set, not separate constructions.

**Why.** Today a station's material is built twice, as constructive polygons and as
an SDF and CSG tree, and the two methods read different ones. Nothing checks that the
parts add up. SG-044 (#285): in every flapwise layout with cores the end cores take
the wrong side of their web, and on `2D-F-LC-0R` the region areas add to 1,409 cm²
in an 818 cm² section; the golden numbers include it. SG-045 (#286): at 15 and 35 deg
twist the cap polygons self-intersect at the web and 100 region pairs overlap across
the catalogue. SG-043, SG-012, SG-019, BG-015 and BG-024 were earlier defects of the
same kind. Plan L10 (`solid_regions()`), the area tiling of 0040 and a solid section
model all need regions that tile.

**Follows.**
- Closure checks in `tests/canonical/test_section_regions.py`: the regions' union is
  the section (passes); their areas add to the section's area (strict `xfail` at
  0 deg for SG-044 and at 15 deg for SG-045); the two methods agree label by label to
  the quadtree's resolution (passes at 0 deg).
- When SG-044 or SG-045 is fixed, its `xfail` mark is removed in the same pull request.
- With the code: the regions carry layer keys, never laminates; `solid_regions()`
  returns them; cells are the faces of the wall graph and their areas add to the
  enclosed area.
- R7 Section 1 states the two methods, the four backends and the geometry each reads.
