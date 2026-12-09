# 04 · Partition edges and rib faces

Beyond [01](../01_transverse_rib/): `rib_face_polygons` from the mapped loft,
and `partition_edge_curve` along a named pair of shell runs.

> **Deprecated:** `rib_face_polygons` is deprecated in 0.9.10 and goes in 0.9.12 (#236): use the `rib` and `tip_closure` elements of `mesh.shell_mesh(geo, h=...)`.

```bash
python examples/structure/04_partition_rib_faces/partition_rib_faces.py
```

![Rib n-gons on the midspan cut](figures/partition_rib_faces.png)
