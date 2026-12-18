# 07 · Mid-surfaces

The shell mesh's mid-surfaces as OBJ next to the OML STL.

```bash
python examples/blade/07_mid_surfaces/mid_surfaces.py
```

![Shell mesh mid-surfaces](figures/mid_surfaces.png)

`BladeGeometry.write_oml` writes the outer mould line. `mesh.write_mid_surfaces`
writes a shell mesh (`mesh.shell_mesh(blade, h=...)`) into `figures/` with one OBJ
group per mesh region: skin partitions, spar caps and webs as quads, rib cells and
the tip closure as triangles. These are the surfaces a solver meshes, on the
conformal **skin mid**. `.stl` writes one solid per region; `.step` writes one
shell per region and needs the `[cad]` extra.

Before 0.9.10 this example used `BladeGeometry.write_mid_surfaces`, which lofted
strips between sampled stations; that method went in 0.9.12.

↑ [blade examples](../README.md)
