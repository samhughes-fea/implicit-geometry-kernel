# 13 · Planform CSV round-trip

`read_planform_csv` builds a loft from `z,chord,twist,...` rows;
`write_windio(geo, version="2.0")` writes a windIO 2.0 document (reference axis, outer shape and aerofoil coordinates) that `read_windio_outer_shape` and `BladeGeometry.from_windio` read back.

```bash
python examples/blade/13_planform_csv_roundtrip/planform_csv_roundtrip.py
```

![Cuts from the CSV loft](figures/planform_csv_roundtrip.png)
