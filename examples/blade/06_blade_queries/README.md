# 06 · Thickness field, queries, OML mesh and validate

Ply-drop ramps add geometry-only thickness T(z, s). `query` batches member,
thickness, OML distance and a local frame. `write_oml` writes a watertight
STL/OBJ. `validate()` names the station or member that failed.

```bash
python examples/blade/06_blade_queries/blade_queries.py
```

![Thickness field of a ply drop](figures/thickness_field.png)

Left: `thickness_at(z, s)` over the span and chord, with the drop window dashed.
Right: its cut at the query station, `z = 5 m`. The OML STL goes to `figures/` and is
not committed.
