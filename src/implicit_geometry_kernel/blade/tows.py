"""Geodesic tows round the skin loop: a band of tows marched along the span (decision 0051).

Tows leave a start station ``z0`` at one angle from the reference axis and follow
geodesics of the skin (R8.24). They are marched together in ``z``, so every tow is known
at the same span positions and the angle between two neighbours can be read there. With
``p = dt/dz`` and ``w = x_tt p^2 + 2 x_tz p + x_zz`` the geodesic equation is

``p' = -c^t + p c^z``, ``c^k = g^kl (w . x_l)``.

A tow crosses

* from one partition of the loop into the next where the two meet without a fold: the
  tangent keeps its component along the shared edge and the size of the one across it,
  as on the unfolded surface (R8.32);
* a station of a ruled patch, where the surface has a crease along the section, by the
  same rule (:func:`~implicit_geometry_kernel.blade.fibre_paths.across_station`).

A tow ends at a fold (a sharp trailing edge), at a web's foot, and where the partitions
between it and its host change along the span.
"""

from __future__ import annotations

from typing import Any, Literal

import numpy as np

from implicit_geometry_kernel.blade.fibre_paths import across_station
from implicit_geometry_kernel.blade.patch import PartitionPatch
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES as _TOL

#: Steps over the whole span of the stations, and the largest step in ``t``.
_STEPS, _MAX_DT = 200, 1.0 / 32.0
#: Partition edges one tow may cross in one step.
_MAX_CROSSINGS = 64


class _Loop:
    """The host and the loop partitions either side of it, bay by bay of the stations.

    A place on the loop is ``(k, t)``: ``k`` counts partitions from the host (0), forward
    past its ``t = 1`` end and backward past its ``t = 0`` end, round the loop as often as
    it takes.
    """

    def __init__(self, geo: Any, host: str, stations: np.ndarray, max_fold: float) -> None:
        self.geo, self.host, self.z = geo, host, stations
        self._cos_fold = float(np.cos(max_fold))
        self._names: list[frozenset[str]] = []
        self._next: list[dict[str, str]] = []
        for z in stations:
            graph = geo.section_at(float(z)).shell_graph()
            runs = [(r.name, np.asarray(r.points, float)[:, :2]) for r in graph.loop if len(r.points) >= 2]
            self._names.append(frozenset(n for n, _ in runs) | {r.name for r in graph.webs})
            scale = max([1.0] + [float(np.abs(p).max()) for _, p in runs])
            follow = {}
            for a, pa in runs:
                after = [b for b, pb in runs if b != a and np.linalg.norm(pb[0] - pa[-1]) <= _TOL.solve * scale]
                if len(after) == 1:
                    follow[a] = after[0]
            self._next.append(follow)
        self._patches: dict[tuple[str, int], PartitionPatch] = {}
        self._joined: dict[tuple[int, str, str], bool] = {}
        self._places: dict[tuple[int, int], str | None] = {(b, 0): host for b in range(stations.size - 1)}

    def patch(self, name: str, bay: int) -> tuple[PartitionPatch, int]:
        """The patch of ``name`` over the unbroken stations it has round ``bay``, and the bay's number on it."""
        lo, hi = bay, bay + 1
        while lo > 0 and name in self._names[lo - 1]:
            lo -= 1
        while hi < self.z.size - 1 and name in self._names[hi + 1]:
            hi += 1
        if (name, lo) not in self._patches:
            self._patches[(name, lo)] = PartitionPatch(self.geo, name, [float(v) for v in self.z[lo:hi + 1]],
                                                       sampling="flag")
        return self._patches[(name, lo)], bay - lo

    def at(self, name: str, bay: int, t: Any, z: Any) -> dict[str, np.ndarray]:
        patch, own = self.patch(name, bay)
        return patch.derivatives_many(t, z, bay=own)

    def _smooth(self, bay: int, a: str, b: str) -> bool:
        """Whether the ``t = 1`` edge of ``a`` meets the ``t = 0`` edge of ``b`` without a fold in ``bay``."""
        key = (bay, a, b)
        if key not in self._joined:
            zz = self.z[bay:bay + 2]
            da, db = self.at(a, bay, 1.0, zz), self.at(b, bay, 0.0, zz)
            na, nb = np.cross(da["x_t"], da["x_z"]), np.cross(db["x_t"], db["x_z"])
            cos = np.einsum("ij,ij->i", na, nb) / (np.linalg.norm(na, axis=1) * np.linalg.norm(nb, axis=1))
            self._joined[key] = bool(np.all(cos >= self._cos_fold))
        return self._joined[key]

    def place(self, bay: int, k: int) -> str | None:
        """The partition ``k`` places from the host in ``bay``; ``None`` where tows cannot reach it."""
        key = (bay, k)
        if key not in self._places:
            step = 1 if k > 0 else -1
            near = self.place(bay, k - step)
            out = None
            if near is not None:
                ends = self._next[bay:bay + 2]
                if step > 0:
                    found = {e.get(near) for e in ends}
                else:
                    found = {next((a for a, b in e.items() if b == near), None) for e in ends}
                name = found.pop() if len(found) == 1 else None
                if name is not None and self._smooth(bay, *((near, name) if step > 0 else (name, near))):
                    out = name
            self._places[key] = out
        return self._places[key]

    def same(self, bay: int, other: int, k: int) -> bool:
        """Whether the partitions from the host to place ``k`` are the same in two bays."""
        step = 1 if k >= 0 else -1
        return all(self.place(bay, j) is not None and self.place(bay, j) == self.place(other, j)
                   for j in range(0, k + step, step))

    def width(self, bay: int, k: int, z: float) -> float:
        name = self.place(bay, k)
        assert name is not None
        patch, own = self.patch(name, bay)
        x = patch._columns(np.array([z]), 0, own)[:, 0]  # the patch's own t samples
        return float(np.linalg.norm(np.diff(x, axis=0), axis=1).sum())


class _Tows:
    """Tows started together at ``z0``, marched one way along the span and sampled as they go."""

    def __init__(self, loop: _Loop, k: int, t: np.ndarray, z0: float, angle: float, axis: np.ndarray,
                 way: Literal[1, -1]) -> None:
        self.loop, self.axis, self.way = loop, axis, way
        zk = loop.z
        side: Literal["left", "right"] = "right" if way > 0 else "left"
        self.bay = int(np.clip(np.searchsorted(zk, z0, side=side) - 1, 0, zk.size - 2))
        self.zs, self.place, self.angle, self.over = [], [], [], []  # type: ignore[var-annotated]
        self.k = np.full(t.size, k)
        self.t = np.array(t, float)
        self.left = np.zeros(t.size, int)  # the end of the loop (1 or -1) a tow ran over, 0 for none
        self.p = np.full(t.size, np.nan)
        name = loop.place(self.bay, k)
        self.live = np.full(t.size, name is not None)
        if name is not None:
            d = loop.at(name, self.bay, self.t, z0)
            e1, e2, ok = self._axes(d)
            tangent = np.cos(angle) * e1 + np.sin(angle) * e2
            xt, xz = d["x_t"], d["x_z"]
            g = np.stack([np.stack([_dot(xt, xt), _dot(xt, xz)], 1), np.stack([_dot(xt, xz), _dot(xz, xz)], 1)], 1)
            v = np.linalg.solve(g, np.stack([_dot(xt, tangent), _dot(xz, tangent)], 1)[..., None])[..., 0]
            self.live = ok & (v[:, 1] > 0.0)  # a tow that does not run outboard has no angle at a span
            self.p = np.divide(v[:, 0], v[:, 1], out=np.full(t.size, np.nan), where=self.live)
        self._record(z0)

    def _axes(self, d: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        n = np.cross(d["x_t"], d["x_z"])
        n /= np.linalg.norm(n, axis=1, keepdims=True)
        e1 = self.axis - (n @ self.axis)[:, None] * n
        size = np.linalg.norm(e1, axis=1)
        ok = size > _TOL.solve
        e1 = np.divide(e1, size[:, None], out=np.zeros_like(e1), where=ok[:, None])
        return e1, np.cross(n, e1), ok

    def _groups(self, idx: np.ndarray) -> list[tuple[str, np.ndarray]]:
        out = []
        for k in np.unique(self.k[idx]):
            name = self.loop.place(self.bay, int(k))
            assert name is not None
            out.append((name, idx[self.k[idx] == k]))
        return out

    def _record(self, z: float) -> None:
        """Each live tow's distance round the loop from the host's ``t = 0`` edge, and its angle, at ``z``."""
        u, a = np.full(self.t.size, np.nan), np.full(self.t.size, np.nan)
        live = np.flatnonzero(self.live)
        if live.size:
            lo, hi = min(int(self.k[live].min()), 0), max(int(self.k[live].max()), 0)
            width = {k: self.loop.width(self.bay, k, z) for k in range(lo, hi + 1)}
            for name, i in self._groups(live):
                k = int(self.k[i[0]])
                start = sum(width[j] for j in range(0, k)) - sum(width[j] for j in range(k, 0))
                u[i] = start + self.t[i] * width[k]
                d = self.loop.at(name, self.bay, self.t[i], z)
                e1, e2, ok = self._axes(d)
                tangent = self.p[i, None] * d["x_t"] + d["x_z"]
                a[i] = np.where(ok, np.arctan2(_dot(tangent, e2), _dot(tangent, e1)), np.nan)
        self.zs.append(z)
        self.place.append(u)
        self.angle.append(a)
        self.over.append(self.left.copy())

    def _rate(self, groups: list, t: np.ndarray, p: np.ndarray, z: float) -> tuple[np.ndarray, np.ndarray]:
        dp = np.zeros_like(p)
        for name, i in groups:
            d = self.loop.at(name, self.bay, t[i], z)
            pi = p[i]
            xt, xz = d["x_t"], d["x_z"]
            w = d["x_tt"] * (pi * pi)[:, None] + 2.0 * d["x_tz"] * pi[:, None] + d["x_zz"]
            g11, g12, g22, b1, b2 = _dot(xt, xt), _dot(xt, xz), _dot(xz, xz), _dot(w, xt), _dot(w, xz)
            det = g11 * g22 - g12 * g12
            dp[i] = (-(g22 * b1 - g12 * b2) + pi * (g11 * b2 - g12 * b1)) / det
        return p, dp

    def _step(self, groups: list, t: np.ndarray, p: np.ndarray, z: float, h: float) -> tuple[np.ndarray, np.ndarray]:
        t1, p1 = self._rate(groups, t, p, z)
        t2, p2 = self._rate(groups, t + 0.5 * h * t1, p + 0.5 * h * p1, z + 0.5 * h)
        t3, p3 = self._rate(groups, t + 0.5 * h * t2, p + 0.5 * h * p2, z + 0.5 * h)
        t4, p4 = self._rate(groups, t + h * t3, p + h * p3, z + h)
        return t + h / 6.0 * (t1 + 2 * t2 + 2 * t3 + t4), p + h / 6.0 * (p1 + 2 * p2 + 2 * p3 + p4)

    def march(self, z_end: float) -> None:
        """Carry the tows on to ``z_end``."""
        zk, way = self.loop.z, self.way
        z = self.zs[-1]
        dz = float(zk[-1] - zk[0]) / _STEPS
        while way * (z_end - z) > 0.0 and self.live.any():
            wall = float(zk[self.bay + 1] if way > 0 else zk[self.bay])
            stop = wall if way * (z_end - wall) > 0.0 else z_end
            while way * (stop - z) > 0.0 and self.live.any():
                live = np.flatnonzero(self.live)
                h = min(dz, _MAX_DT / max(float(np.abs(self.p[live]).max()), _MAX_DT / dz))
                left = way * (stop - z)
                n = int(np.ceil(left / h - _TOL.parameter)) if left > h else 1
                znew = stop if n == 1 else z + way * left / n
                self._advance(live, z, znew)
                z = znew
                self._record(z)
            # a station is read in the bay outboard of it, as the blade field reads it
            if z == wall and (z != z_end or (way > 0 and self.bay + 2 < zk.size)):
                self._enter(self.bay + way, z)
        if way * (z_end - z) > 0.0:  # no tow is left: none has an answer further on
            self._record(z_end)

    def _advance(self, live: np.ndarray, z: float, znew: float) -> None:
        with np.errstate(over="ignore", invalid="ignore"):
            t, p = self._step(self._groups(live), self.t, self.p, z, znew - z)
        ok = np.isfinite(t) & np.isfinite(p)
        out = np.flatnonzero(self.live & ok & ((t < 0.0) | (t > 1.0)))
        self.live &= ok
        keep = self.live.copy()
        keep[out] = False
        self.t[keep], self.p[keep] = t[keep], p[keep]
        for i in out:
            self._through(int(i), z, znew)

    def _through(self, i: int, z: float, znew: float) -> None:
        """One tow's step where it leaves its partition: to the edge, across it, and on to ``znew``."""
        idx = np.array([i])
        for _ in range(_MAX_CROSSINGS):
            groups = self._groups(idx)
            t, p = self._step(groups, self.t, self.p, z, znew - z)
            if not (np.isfinite(t[i]) and np.isfinite(p[i])):
                self.live[i] = False
                return
            if 0.0 <= t[i] <= 1.0:
                self.t[i], self.p[i] = t[i], p[i]
                return
            edge = 1.0 if t[i] > 1.0 else 0.0
            lo, hi = 0.0, znew - z  # inside, outside
            h = 0.0 if self.t[i] == edge else (edge - self.t[i]) / (t[i] - self.t[i]) * hi
            for _ in range(60):
                t, p = self._step(groups, self.t, self.p, z, h)
                off = float(t[i]) - edge
                if abs(off) <= _TOL.solve ** 2 or abs(hi - lo) <= _TOL.solve ** 2:
                    break
                if off * (edge - 0.5) > 0.0:
                    hi = h
                else:
                    lo = h
                h -= off / float(p[i])  # Newton's step, or the middle where it leaves the bracket
                if not min(lo, hi) < h < max(lo, hi):
                    h = 0.5 * (lo + hi)
            z += h
            self.p[i] = p[i]
            if not self._cross(i, z, 1 if edge == 1.0 else -1):
                break
        self.live[i] = False

    def _cross(self, i: int, z: float, side: int) -> bool:
        """Carry tow ``i`` over its partition's edge into the next one, as on the unfolded surface."""
        k = int(self.k[i])
        here, there = self.loop.place(self.bay, k), self.loop.place(self.bay, k + side)
        if there is None:
            self.left[i] = side
            return False
        a = self.loop.at(here, self.bay, 1.0 if side > 0 else 0.0, z)  # type: ignore[arg-type]
        b = self.loop.at(there, self.bay, 0.0 if side > 0 else 1.0, z)
        xz = a["x_z"][0]
        size = float(np.linalg.norm(xz))
        e = xz / size
        tangent = self.p[i] * a["x_t"][0] + xz
        along = float(tangent @ e)
        across = float(np.sign(self.p[i]) * np.linalg.norm(tangent - along * e))  # towards rising t, as on both sides
        xt = b["x_t"][0]
        shear = float(xt @ e)
        reach = float(np.linalg.norm(xt - shear * e))
        rate = (along - across * shear / reach) / size
        if rate <= 0.0:  # it would turn back along the span
            return False
        self.k[i], self.t[i], self.p[i] = k + side, 0.0 if side > 0 else 1.0, across / (rate * reach)
        return True

    def _enter(self, bay: int, z: float) -> None:
        """Take the tows over station ``z`` into ``bay``."""
        old = self.bay
        for k in np.unique(self.k[self.live]):
            i = np.flatnonzero(self.live & (self.k == k))
            if not self.loop.same(bay, old, int(k)):
                self.live[i] = False
                continue
            name = self.loop.place(bay, int(k))
            assert name is not None
            if self.loop.patch(name, bay)[0].z_interp == "linear":
                rate = across_station(self.loop.at(name, old, self.t[i], z), self.loop.at(name, bay, self.t[i], z),
                                      np.column_stack([self.p[i], np.ones(i.size)]))
                self.p[i] = rate[:, 0] / rate[:, 1]
        self.bay = bay
        self._record(z)

    def read(self, z: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Each tow's place and angle at ``z``, NaN where the tow has ended, and the end of the loop it ran over."""
        zs = self.way * np.asarray(self.zs)
        j = int(np.searchsorted(zs, self.way * z, side="right") - 1)
        if self.way < 0 and j > 0 and zs[j - 1] == zs[j] == self.way * z:
            j -= 1  # a station is recorded on both sides: the first was outboard
        if j >= zs.size - 1:
            return self.place[-1], self.angle[-1], self.over[-1]
        w = (self.way * z - zs[j]) / (zs[j + 1] - zs[j])
        if w == 0.0:
            return self.place[j], self.angle[j], self.over[j]
        return ((1.0 - w) * self.place[j] + w * self.place[j + 1], (1.0 - w) * self.angle[j] + w * self.angle[j + 1],
                self.over[j + 1])


def _dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.einsum("ij,ij->i", a, b)


def tow_angles(geo: Any, host: str, stations: Any, z0: float, angle: float, axis: np.ndarray, n_tows: int,
               max_fold: float, t: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Angles of the geodesic tows from ``z0`` at places ``(t, z)`` on ``host``, NaN where no tow passes.

    ``n_tows`` tows start across the host at ``z0``. Where they leave places of the host
    uncovered, the next partition either side starts as many, and so on round the loop
    until the places are covered or no further tow reaches the host. A place takes the
    angle between the two tows either side of it at its span, interpolated by distance
    round the loop; between the last tow and an end of the loop (a fold or a web's foot)
    that the next tow has run over, it takes the line through the last two.

    Parameters
    ----------
    geo : BladeGeometry
        The blade.
    host : str
        A loop partition or web.
    stations : array_like
        Span stations the patches are built on; the host has a run at each.
    z0, angle : float
        Start station (m) and angle (rad) there from ``axis`` projected onto the surface,
        about ``x_t x x_z``.
    axis : numpy.ndarray
        ``(3,)`` the direction angles are measured from, here and in the result.
    n_tows : int
        Tows per partition at ``z0``.
    max_fold : float
        Largest angle (rad) between two partitions' normals that a tow crosses.
    t, z : numpy.ndarray
        The places to read.

    Returns
    -------
    numpy.ndarray
        One angle (rad) per place.
    """
    loop = _Loop(geo, host, np.asarray(stations, float), max_fold)
    grid = np.linspace(0.0, 1.0, int(n_tows))
    ways: list[Literal[1, -1]] = []
    if z0 < loop.z[-1]:
        ways.append(1)
    if np.any(z < z0) or not ways:
        ways.append(-1)

    def start(k: int) -> dict[Literal[1, -1], _Tows]:
        # the tow on the edge shared with the partition nearer the host is that partition's
        own = grid if k == 0 else grid[1:] if k > 0 else grid[:-1]
        out: dict[Literal[1, -1], _Tows] = {}
        for w in ways:
            out[w] = _Tows(loop, k, own, z0, angle, axis, w)
            out[w].march(float(z.max()) if w > 0 else float(z.min()))
        return out

    where = {float(v): np.flatnonzero(z == v) for v in np.unique(z)}
    way_of: dict[float, Literal[1, -1]] = {v: 1 if (v >= z0 and 1 in ways) else -1 for v in where}
    width = {v: loop.width(int(np.clip(np.searchsorted(loop.z, v, side="right") - 1, 0, loop.z.size - 2)), 0, v)
             for v in where}
    out = np.full(z.size, np.nan)
    first = start(0)
    held: dict[float, tuple[np.ndarray, ...]] = {v: first[way_of[v]].read(v) for v in where}

    def fill() -> bool:
        for v, i in where.items():
            u, a, over = held[v]
            left = i[np.isnan(out[i])]
            if not left.size or u.size < 2:
                continue
            gap = np.diff(u)
            at = t[left] * width[v]
            slack = _TOL.parameter * width[v]
            for n, x in zip(left, at):
                # two neighbours, both still running: NaN beside an ended tow compares false
                j = np.flatnonzero((np.minimum(u[:-1], u[1:]) - slack <= x) & (x <= np.maximum(u[:-1], u[1:]) + slack))
                if j.size and (np.any(gap[j] <= 0.0) or j[-1] - j[0] > 1):
                    raise ValueError(f"its geodesic tows cross at z={v:g}; start them nearer the region or narrow the "
                                     "window")
                if j.size:
                    w = float(np.clip((x - u[j[0]]) / gap[j[0]], 0.0, 1.0))
                    out[n] = (1.0 - w) * a[j[0]] + w * a[j[0] + 1]
            # between the last tow still running and an end of the loop that the next one ran over
            # before v: tows pass there too, and the last two give the angle
            run = np.flatnonzero(~np.isnan(u))
            for end, last, past, inner in ((1, run[-1], run[-1] + 1, -1), (-1, run[0], run[0] - 1, 1)) if run.size else ():
                if not 0 <= past < u.size or over[past] != end:
                    continue
                slope = (a[last + inner] - a[last]) / (u[last + inner] - u[last]) if run.size > 1 else 0.0
                for n, x in zip(left, at):
                    if np.isnan(out[n]) and end * (x - u[last]) > 0.0:
                        out[n] = a[last] + slope * (x - u[last])
        return not np.isnan(out).any()

    turn = len(loop._next[0]) + 1  # partitions in one turn round the loop
    ended = {1: 0, -1: 0}  # batches in a row with no tow left where a place is missing
    k = 0
    while not fill():
        k += 1
        sides = [s for s in (1, -1) if ended[s] < turn and _beyond(s, held, where, t, width, out)]
        if not sides:
            break
        for side in sides:
            batch = start(side * k)
            ended[side] += 1
            for v, i in where.items():
                new = batch[way_of[v]].read(v)
                if np.isnan(out[i]).any() and not np.isnan(new[0]).all():
                    ended[side] = 0
                pairs = zip(held[v], new) if side > 0 else zip(new, held[v])
                held[v] = tuple(np.concatenate(p) for p in pairs)
    return out


def _beyond(side: int, held: dict, where: dict, t: np.ndarray, width: dict, out: np.ndarray) -> bool:
    """Whether a place without an angle lies past every running tow on ``side``."""
    for v, i in where.items():
        left = i[np.isnan(out[i])]
        u = held[v][0]
        u = u[~np.isnan(u)]
        at = t[left] * width[v]
        if left.size and (not u.size or (at.max() > u.max() if side > 0 else at.min() < u.min())):
            return True
    return False


__all__ = ["tow_angles"]
