# integration

Two independent ways to integrate a section: `boundary/` round the boundary
(shoelace sums, Green's theorem, offset families, thin walls) and `area/` over the
area (quadtree on a signed-distance field). Neither imports the other, so each can
check the other; `scripts/check_doors.py` holds this.

**Import:** `implicit_geometry_kernel.integration`

↑ [package](../README.md) · [docs](../../../docs/u/U7_packages/integration.md) ·
[tests](../../../tests/integration/README.md)
