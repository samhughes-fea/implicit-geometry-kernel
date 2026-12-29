"""Station cuts built in worker processes for the shell mesher (plan P1e, issue #334).

The cuts at different span stations are independent, so their shell graphs can
be built in a process pool. Only the graphs come back (a cut holds SDF closures
and does not pickle); the mesher reads them through :func:`shell_graph_at`,
which falls back to ``geo.section_at(z).shell_graph()`` for any station that was
not prefetched. The worker and serial paths both request the wall graph.
Solid region boundaries are built separately by the solid mesher.

Workers are started with the ``spawn`` method on every platform, so a script
that meshes in parallel must guard its entry point with
``if __name__ == "__main__":``.
"""

from __future__ import annotations

import math
import os
import pickle
import warnings
from typing import Any, Iterable, Sequence

__all__ = ["ParallelCuts", "prefetch_shell_graphs", "resolve_workers", "shell_graph_at"]

_WORKER_GEO: Any = None


def _init_worker(blob: bytes) -> None:
    global _WORKER_GEO
    _WORKER_GEO = pickle.loads(blob)


def _graphs_in_worker(zs: Sequence[float]) -> list[tuple[float, Any, tuple]]:
    from implicit_geometry_kernel.provenance import capture_events

    out: list[tuple[float, Any, tuple]] = []
    for z in zs:
        try:
            with capture_events() as events:
                graph = _WORKER_GEO.section_at(float(z)).shell_graph(include_solids=False)
            out.append((float(z), graph, tuple(events)))
        except Exception as exc:
            # The caller builds this station itself, so it raises the same error there.
            from implicit_geometry_kernel.provenance import emit_event
            emit_event("fallback", "blade.loft.parallel_cuts", "a worker's cut failed; the main process rebuilds it and raises there", error=str(exc))
            out.append((float(z), None, ()))
    return out


def resolve_workers(workers: int | None) -> int:
    """Worker count: ``None`` or ``1`` serial, ``-1`` every core, otherwise the number given."""
    if workers is None:
        return 1
    n = int(workers)
    if n == -1:
        return max(1, os.cpu_count() or 1)
    if n < 1:
        raise ValueError(f"workers must be a positive count or -1, got {workers!r}")
    return n


def shell_graph_at(geo, z: float):
    """The wall graph at ``z``; inside a :class:`ParallelCuts` each is built once, by a pool or here."""
    cache = getattr(geo, "_shell_graph_prefetch", None)
    if cache is not None:
        key = geo._cut_key(z) if hasattr(geo, "_cut_key") else round(float(z), 9)
        hit = cache.get(key)
        if hit is not None:
            graph, events = hit
            if events:
                # The provenance events of building this cut, emitted here at its
                # first use, where a serial build would have emitted them.
                from implicit_geometry_kernel.provenance import emit_event

                for e in events:
                    emit_event(e.kind, e.where, e.message, **dict(e.data))
                cache[key] = (graph, ())
            return graph
        graph = geo.section_at(z).shell_graph(include_solids=False)
        cache[key] = (graph, ())
        return graph
    return geo.section_at(z).shell_graph(include_solids=False)


class ParallelCuts:
    """The shell graphs of one meshing call, kept on ``geo``, and a process pool that prefetches them.

    Use as a context manager; on exit the pool is shut down and the graphs are
    dropped, so nothing outlives the call. A mesh reads the same station many
    times, more stations than the blade keeps cuts of, so each graph is kept
    from its first use. With one worker, or a blade that does not pickle (a
    callable law defined in a script, say), there is no pool and the mesher
    builds every cut itself.
    """

    def __init__(self, geo, workers: int | None) -> None:
        self.geo = geo
        self.workers = resolve_workers(workers)
        self._pool: Any = None

    def __enter__(self) -> "ParallelCuts":
        if self.geo.__dict__.get("_parallel_cuts") is not None:
            return self  # an outer call already runs a pool for this blade
        if self.workers > 1 and hasattr(self.geo, "_cut_key"):
            try:
                blob = pickle.dumps(self.geo)
            except Exception as exc:  # a user callable that does not pickle
                warnings.warn(
                    f"workers={self.workers}: the blade does not pickle ({exc}); building cuts serially",
                    RuntimeWarning,
                    stacklevel=3,
                )
            else:
                import multiprocessing
                from concurrent.futures import ProcessPoolExecutor

                self._pool = ProcessPoolExecutor(
                    max_workers=self.workers,
                    mp_context=multiprocessing.get_context("spawn"),
                    initializer=_init_worker,
                    initargs=(blob,),
                )
        if hasattr(self.geo, "_cut_key"):
            self.geo.__dict__.setdefault("_shell_graph_prefetch", {})
            self.geo.__dict__["_parallel_cuts"] = self
        return self

    def __exit__(self, *exc) -> None:
        if self._pool is not None:
            self._pool.shutdown(wait=True, cancel_futures=True)
            self._pool = None
        if self.geo.__dict__.get("_parallel_cuts") is self:
            self.geo.__dict__.pop("_parallel_cuts", None)
            self.geo.__dict__.pop("_shell_graph_prefetch", None)

    def prefetch(self, zs: Iterable[float]) -> None:
        """Build the graphs at ``zs`` that are not cached yet, spread over the pool."""
        if self._pool is None:
            return
        cache = self.geo._shell_graph_prefetch
        todo: list[float] = []
        seen: set[float] = set()
        for z in zs:
            key = self.geo._cut_key(z)
            if key in cache or key in seen or key in self.geo._section_cache:
                continue
            seen.add(key)
            todo.append(float(z))
        if len(todo) < 2:
            return
        size = max(1, math.ceil(len(todo) / (4 * self.workers)))
        chunks = [todo[i:i + size] for i in range(0, len(todo), size)]
        for part in self._pool.map(_graphs_in_worker, chunks):
            for z, graph, events in part:
                if graph is not None:
                    cache[self.geo._cut_key(z)] = (graph, events)


def prefetch_shell_graphs(geo, zs: Iterable[float]) -> None:
    """Prefetch the graphs at ``zs`` if a :class:`ParallelCuts` pool is active on ``geo``."""
    pool = getattr(geo, "__dict__", {}).get("_parallel_cuts")
    if pool is not None:
        pool.prefetch(zs)
