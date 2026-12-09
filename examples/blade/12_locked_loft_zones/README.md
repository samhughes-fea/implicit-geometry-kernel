# 12 · Locked loft zones

`shell_loft_zones` splits a span into bands of constant loftable signature.
Inside a zone, `LockedLoftPlan` plus `resample_locked` share partition vertices.

> **Deprecated:** `shell_loft_zones`, `LockedLoftPlan` and `resample_locked` are deprecated in 0.9.10 and go in 0.9.12 with this example (#236). The partition mesher holds web feet and partition ends on persistent mesh lines instead (decision 0018).

```bash
python examples/blade/12_locked_loft_zones/locked_loft_zones.py
```

![Locked resample of one zone](figures/locked_loft_zones.png)
