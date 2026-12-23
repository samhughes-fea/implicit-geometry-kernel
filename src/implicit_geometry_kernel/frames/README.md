# frames

R / B / S / S′ / C tags and point / tensor transforms.

**Import:** `implicit_geometry_kernel.frames`

↑ [package](../README.md) · [docs](../../../docs/u/U7_packages/frames.md) ·
[examples](../../../examples/frames/README.md) · [tests](../../../tests/frames/README.md)

Do not reimplement twist or NACA pivot outside this package.
Tree: `ids/` (frame ids and tags), `transforms/` (point maps, the span map, rotations),
`tensors/` (inertia, moment, force and thickness maps, typed vectors and tensors),
`facade.py` (`CoordinateFrameTransforms`). Each directory has a door; import from it.
