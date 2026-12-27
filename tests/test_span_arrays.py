"""Span arrays: one placed airfoil stack, sagitta before any section, skin and web splits."""

import numpy as np
import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.blade.loft.span_place import offset_rings
from implicit_geometry_kernel.blade.topology.sizing import EPS_OVER_C
from implicit_geometry_kernel.mesh.shell.spanwise import _freeze_sagitta, _span_edges


def _blade():
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0024"), pitch_axis=0.3, twist=8.0),
        Station(10.0, 1.0, Airfoil.naca4("0018"), pitch_axis=0.3, twist=0.0),
    ]
    return BladeGeometry(
        stations, "2D-F-LC-4R", 0.004, pitch_axis=0.3,
        spar_cap_thickness=0.008, shear_web_thickness=0.004,
    )


def _bowed():
    """Twist that bows the leading edge well past the sagitta budget."""
    stations = [
        Station(0.0, 2.0, Airfoil.naca4("0012"), pitch_axis=0.25, twist=0.0),
        Station(4.0, 2.0, Airfoil.naca4("0012"), pitch_axis=0.25, twist=40.0),
    ]
    return BladeGeometry(stations, "0A-LC-0R", 0.004, pitch_axis=0.25)


def test_stacked_placement_matches_oml_polyline():
    geo = _blade()
    zs = np.linspace(0.0, 10.0, 5)
    rings = geo.oml_polylines(zs)
    for i, z in enumerate(zs):
        one = geo.oml_polyline(float(z))
        assert rings[i].shape == one.shape
        assert np.allclose(rings[i], one)


def test_span_sagitta_matches_the_scalar_ruling():
    geo = _bowed()
    zs = np.linspace(0.0, 4.0, 3)
    _le, _te, le, te, budget = _span_edges(geo, zs)
    for i in range(len(zs) - 1):
        za, zb = float(zs[i]), float(zs[i + 1])
        mid = 0.5 * (za + zb)
        expect_budget = EPS_OVER_C * geo._span_scalar(geo._chord, [s.chord for s in geo.stations], mid)
        assert le[i] == pytest.approx(float(_scalar_sag(geo, za, zb, "le")))
        assert te[i] == pytest.approx(float(_scalar_sag(geo, za, zb, "te")))
        assert budget[i] == pytest.approx(expect_budget)


def test_sagitta_freeze_matches_the_per_bay_loop():
    geo = _bowed()
    coarse = (0.0, 4.0)
    frozen, _inserted = _freeze_sagitta(geo, coarse, None, 1.0)
    expect = _scalar_freeze(geo, coarse, None, 1.0)
    assert frozen == pytest.approx(expect)
    assert len(frozen) > 2


def test_vertex_normal_offset_is_the_hand_built_midline():
    square = np.array([[
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
        [0.0, 0.0, 1.0],
    ]])
    moved = offset_rings(square, 0.1)
    step = 0.1 / np.sqrt(2.0)
    expect = np.array([
        [step, step, 1.0],
        [1.0 - step, step, 1.0],
        [1.0 - step, 1.0 - step, 1.0],
        [step, 1.0 - step, 1.0],
        [step, step, 1.0],
    ])
    assert np.allclose(moved[0], expect)


def _scalar_sag(geo, za: float, zb: float, which: str) -> float:
    from implicit_geometry_kernel.blade.cut import _twist_offset

    mid = 0.5 * (za + zb)

    def point(z: float) -> np.ndarray:
        chord, twist, pitch, offset, (x, upper, lower) = geo.interpolate(z)
        i = int(np.argmin(x) if which == "le" else np.argmax(x))
        y = 0.5 * (float(upper[i]) + float(lower[i]))
        local = np.array([[float(x[i]) * chord - float(pitch) * chord, y * chord]])
        xy = _twist_offset(local, geo._placement_twist(twist), offset)
        return np.array([float(xy[0, 0]), float(xy[0, 1]), z])

    a, m, b = point(za), point(mid), point(zb)
    ab = b - a
    length = float(np.linalg.norm(ab))
    if length < 1e-12:
        return 0.0
    t = float(np.dot(m - a, ab) / (length * length))
    return float(np.linalg.norm(m - (a + t * ab)))


def _scalar_freeze(geo, zs, h, fraction) -> tuple[float, ...]:
    from implicit_geometry_kernel.mesh.shell.stations import _target_edge, _unique_z

    chosen = [float(z) for z in zs]
    for _round in range(8):
        present = {round(z, 9) for z in chosen}
        fresh = []
        for i in range(len(chosen) - 1):
            za, zb = chosen[i], chosen[i + 1]
            le = _scalar_sag(geo, za, zb, "le")
            te = _scalar_sag(geo, za, zb, "te")
            mid_z = 0.5 * (za + zb)
            budget = EPS_OVER_C * geo._span_scalar(
                geo._chord, [s.chord for s in geo.stations], mid_z)
            if max(le, te) <= budget:
                continue
            if zb - za < 0.5 * _target_edge(geo, zb, h, fraction):
                continue
            key = round(mid_z, 9)
            if key in present or any(abs(mid_z - s) <= 1e-6 for s in chosen):
                continue
            fresh.append(mid_z)
            present.add(key)
        if not fresh:
            break
        chosen = list(_unique_z(chosen + fresh))
    return tuple(chosen)


def _hand_midline(geo, z: float) -> np.ndarray:
    """Outer mould at ``z``, moved inward along vertex normals by half the skin."""
    ring = geo.oml_polyline(float(z))[None, :, :]
    return offset_rings(ring, 0.5 * float(geo._skin(float(z))))[0]


def test_chord_normal_placement_matches_the_scalar_map():
    from implicit_geometry_kernel.blade.cut import _twist_offset
    from implicit_geometry_kernel.blade.loft.span_place import place_chord_normal, to_chord_normal

    unit = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 0.2], [0.0, 0.1]])
    chord = np.array([2.0, 1.0])
    twist = np.array([0.0, 25.0])
    pitch = np.array([0.3, 0.4])
    offset = np.array([[0.1, -0.2], [0.0, 0.05]])
    zs = np.array([0.0, 4.0])
    placed = place_chord_normal(unit, chord, twist, pitch, offset, zs)
    for i in range(2):
        local = np.column_stack([
            unit[:, 0] * chord[i] - pitch[i] * chord[i],
            unit[:, 1] * chord[i],
        ])
        xy = _twist_offset(local, float(twist[i]), offset[i])
        expect = np.column_stack([xy, np.full(len(xy), zs[i])])
        assert np.allclose(placed[i], expect)
        back = to_chord_normal(placed[i, :, :2], chord[i], twist[i], pitch[i], offset[i])
        assert np.allclose(back, unit)


def test_open_resample_matches_one_row_at_a_time():
    from implicit_geometry_kernel.blade.loft.locked_loft import arc_resample_open
    from implicit_geometry_kernel.blade.loft.span_place import resample_open_many

    rng = np.random.default_rng(0)
    stack = rng.normal(size=(4, 7, 3))
    together = resample_open_many(stack, 5)
    for i in range(4):
        assert np.allclose(together[i], arc_resample_open(stack[i], 5))
    bunched = resample_open_many(stack, 6, bunch=True)
    reference = []
    for row in stack:
        seg = np.linalg.norm(np.diff(row, axis=0), axis=1)
        s = np.concatenate([[0.0], np.cumsum(seg)])
        fraction = np.sin(np.linspace(0.0, 0.5 * np.pi, 6)) ** 2
        target = fraction * s[-1]
        out = np.empty((6, 3))
        for j, tj in enumerate(target):
            k = int(np.searchsorted(s, tj, side="right") - 1)
            k = min(max(k, 0), len(seg) - 1)
            span = seg[k] if seg[k] > 1e-15 else 1.0
            w = (tj - s[k]) / span
            out[j] = row[k] + w * (row[k + 1] - row[k])
        reference.append(out)
    assert np.allclose(bunched, np.stack(reference))


def test_cap_passing_a_web_is_a_station_without_a_section():
    from implicit_geometry_kernel.blade.topology.crossings import key_crossing_stations

    geo = BladeGeometry(
        [Station(0.0, 1.0, Airfoil.naca4("2418"), twist=10.0),
         Station(3.0, 0.7, Airfoil.naca4("2415"), twist=2.0)],
        "2B-CN-LC-0R", 0.003, spar_cap_thickness=0.008, shear_web_thickness=0.004,
        pitch_axis=0.3, web_positions=(0.26, 0.7),
        cap_windows=lambda z: (0.20 + 0.04 * z, 0.45 + 0.04 * z),
    )
    extra = key_crossing_stations(geo, [1.0, 2.0])
    assert len(extra) == 1 and extra[0] == pytest.approx(1.5, abs=1e-6)




def test_a_skin_that_bows_between_straight_edges_gets_a_row():
    """R9.39: thickness that changes slope along a straight planform moves the skin, not the leading or trailing edge."""
    from implicit_geometry_kernel.mesh.shell.spanwise import _skin_bow

    codes, zs = ("0040", "0030", "0024", "0021", "0018"), (0.0, 1.03, 2.11, 3.17, 6.0)
    geo = BladeGeometry([Station(z, 1.0, Airfoil.naca4(c), pitch_axis=0.3, twist=0.0) for z, c in zip(zs, codes)],
                        "0A-LC-0R", 0.004, pitch_axis=0.3)
    rows = tuple(np.linspace(0.0, 6.0, 11))
    _le, _te, le, te, budget = _span_edges(geo, rows)
    assert max(le.max(), te.max()) < 1e-12  # both edges are straight
    # Between two stations the loft is linear in z: only bays with a station inside bow.
    bow = _skin_bow(geo, rows)
    over = np.flatnonzero(bow > budget)
    assert len(over) and all(any(rows[i] < z < rows[i + 1] for z in zs) for i in over)
    frozen, inserted = _freeze_sagitta(geo, rows, 0.6, None)
    assert set(inserted.values()) == {"sagitta"} and len(frozen) == len(rows) + len(inserted)
    assert (_skin_bow(geo, frozen) <= _span_edges(geo, frozen)[4]).all()
