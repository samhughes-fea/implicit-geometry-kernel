# 11 · Feature table and station network

Integer feature ids on wall runs, without Gmsh. `station_network(cut)` labels
the shell graph; `wall_meta_from_cut` builds tagged bands;
`station_network_from_meta` re-splits a `wall_mid_sdf` loop by those ids.

> **Deprecated:** `station_network` is deprecated in 0.9.10 and goes in 0.9.11 with this example (#236). The shell mesh carries the same labels: `ShellMesh.skeleton` and the partition names.

```bash
python examples/blade/11_feature_station_network/feature_station_network.py
```

![Station network branches](figures/feature_station_network.png)

Related: teaching [05](../../section/teaching/05_midline_handoff.py),
[contract/01](../../contract/01_three_products_dtos/).
