"""Numba's on-disk cache gives the same numbers as a fresh compile (G3, plan RR2).

The compiled kernels use ``cache=True``. A cached run must not differ from the run
that compiled them, bit for bit, or a result would depend on whether the cache was
warm. Each run is its own process with its own ``NUMBA_CACHE_DIR``: the first
compiles and writes the cache, the second loads it (checked through the
dispatchers' cache-hit counters).
"""

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

PROBE = r'''
import hashlib, json
import numpy as np
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import shell_mesh
from implicit_geometry_kernel.mesh.fill import delaunay
from implicit_geometry_kernel.mesh.fill import triangulate_ring
from implicit_geometry_kernel.sdf.kernels import polygon_numba as pn

def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a, dtype=float).tobytes()).hexdigest()

foil = Airfoil.naca4("2418")
verts = np.asarray(foil.contour_points(120), float)
x, y = np.meshgrid(np.linspace(-0.2, 1.2, 151), np.linspace(-0.3, 0.3, 61))
xf, yf = x.ravel(), y.ravel()
out = {
    "sdf_polygon": digest(pn.sdf_polygon_numba(xf, yf, verts)),
    "sdf_polyline": digest(pn.sdf_polyline_unsigned_numba(xf, yf, verts)),
}
ring = np.array([[0, 0, 0], [3, 0, 0], [3, 3, 0], [0, 3, 0], [0, 2, 0], [2, 2, 0], [2, 1, 0], [0, 1, 0]], float)
out["delaunay"] = digest(np.concatenate(triangulate_ring(ring, size=0.45, engine="numba")))
stations = [Station(0.0, 1.0, foil, twist=5.0, pitch_axis=0.3), Station(4.0, 0.7, foil, twist=0.0, pitch_axis=0.3)]
geo = BladeGeometry(stations, "2D-F-LC-2R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                    pitch_axis=0.3, trailing_edge="pinch")
out["shell_mesh"] = shell_mesh(geo, h=0.3).digest()
out["hits"] = sum(sum(f.stats.cache_hits.values()) for f in (
    pn._sdf_polygon_numba_core, pn._sdf_polyline_unsigned_numba_core, delaunay._bowyer_watson_numba))
print(json.dumps(out))
'''


def _run(cache_dir: Path) -> dict:
    env = dict(os.environ, NUMBA_CACHE_DIR=str(cache_dir))
    env.pop("NUMBA_DISABLE_JIT", None)
    proc = subprocess.run([sys.executable, "-c", PROBE], cwd=ROOT, env=env, capture_output=True, text=True,
                          timeout=600)
    assert proc.returncode == 0, proc.stderr[-2000:]
    return json.loads(proc.stdout.strip().splitlines()[-1])


def test_cached_and_fresh_compiles_give_identical_numbers(tmp_path):
    fresh = _run(tmp_path)
    assert fresh["hits"] == 0, "the first run should compile, not read a cache"
    assert any(tmp_path.rglob("*.nbi")), "cache=True kernels wrote no cache"
    cached = _run(tmp_path)
    assert cached["hits"] >= 3, "the second run did not load the cache"
    for key in ("sdf_polygon", "sdf_polyline", "delaunay", "shell_mesh"):
        assert cached[key] == fresh[key], key
