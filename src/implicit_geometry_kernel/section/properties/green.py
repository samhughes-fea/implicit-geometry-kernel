"""Green's-theorem section properties per label (backend ``"green"``) and their shape sensitivities.

The ``"green"`` property backend (decision 0023, R7 Section 3.12). Each
constructive label (wall solid or core) is emitted as a polygon as for
``"hybrid"``, but its boundary is not taken as the polygon: every edge that samples
the aerofoil or one of its inward offsets is integrated on the smooth curve
behind it (the section-curve spline and its parallel curves), and only the cuts
(web faces, cap ends, skin splits) stay straight
(:class:`~implicit_geometry_kernel.integration.offset_boundary.BoundaryTagger`).
The moments then converge like the spline, not like the polygon.

:func:`section_property_sensitivity` differentiates the same per-label moments
with respect to any parameter that moves the section, by Hadamard's formula on
the tagged boundaries with the normal velocity taken from each label's field
(R7.19), so clipped labels need no remeshing.
"""

from __future__ import annotations

from typing import Any, Callable, Iterable

import numpy as np

from implicit_geometry_kernel.integration.green import (
    SecondMomentTensor,
    moment_sensitivity,
    raw_moments,
    tensor_sensitivity,
)
from implicit_geometry_kernel.integration.offset_boundary import (
    BoundaryPath,
    BoundaryTagger,
    polygon_path,
)
from implicit_geometry_kernel.sdf.sensitivity import shape_velocity
from implicit_geometry_kernel.section.boundary import record_offsets
from implicit_geometry_kernel.section.boundary.cores import emit_constructive_polygons
from implicit_geometry_kernel.section.boundary.labels import classify_property_labels


def _label_key(label: Any) -> str:
    return str(getattr(label, "value", label))


def _parts(geom: Any) -> list[Any]:
    if geom is None or getattr(geom, "is_empty", True):
        return []
    return list(getattr(geom, "geoms", [geom]))


def _rings(geom: Any) -> list[np.ndarray]:
    out = []
    for part in _parts(geom):
        out.append(np.asarray(part.exterior.coords, float))
        out.extend(np.asarray(h.coords, float) for h in part.interiors)
    return out


def _taggers(records: list[tuple[Any, float, Any]], corner_deg: float) -> list[BoundaryTagger]:
    """One tagger per distinct source polygon of the recorded offsets."""
    groups: dict[bytes, tuple[Any, dict[float, list[np.ndarray]]]] = {}
    for src, depth, out in records:
        parts = _parts(src)
        if len(parts) != 1 or parts[0].interiors:
            continue
        ring = np.asarray(parts[0].exterior.coords, float)
        key = ring.tobytes()
        _, offsets = groups.setdefault(key, (ring, {}))
        offsets.setdefault(float(depth), []).extend(_rings(out))
    taggers = []
    for ring, offsets in groups.values():
        try:
            taggers.append(BoundaryTagger(ring, offsets, corner_deg=corner_deg))
        except ValueError as exc:
            from implicit_geometry_kernel.provenance import emit_event
            emit_event("fallback", "section.properties.green", "a boundary ring could not be tagged and is skipped", error=str(exc))
            continue
    return taggers


def _section_twist(section: Any) -> float:
    from implicit_geometry_kernel.section.boundary.walls import _resolve_host

    host = _resolve_host(section)
    return float(getattr(host, "twist_rad", 0.0) or 0.0)


def label_boundary_paths(
    section: Any,
    labels: Iterable[str] | None = None,
    *,
    corner_deg: float = 75.0,
) -> dict[str, list[tuple[BoundaryPath, bool]]]:
    """Each constructive label's boundary as tagged paths, in the section frame.

    Returns ``{label: [(path, is_hole), ...]}``. Labels with no polygon are left
    out; ``labels`` restricts the result.
    """
    with record_offsets() as records:
        polys = emit_constructive_polygons(section, chord_frame=True)
    twist = _section_twist(section)
    taggers = _taggers(records, corner_deg)
    want = None if labels is None else {_label_key(k) for k in labels}
    out: dict[str, list[tuple[BoundaryPath, bool]]] = {}
    for key, geom in polys.items():
        if want is not None and key not in want:
            continue
        paths: list[tuple[BoundaryPath, bool]] = []
        for part in _parts(geom):
            rings = [(np.asarray(part.exterior.coords, float), False)]
            rings += [(np.asarray(h.coords, float), True) for h in part.interiors]
            for ring, hole in rings:
                best = None
                for tg in taggers:
                    p = tg.path(ring, rotation=twist)
                    if best is None or p.arcs > best.arcs:
                        best = p
                paths.append((best if best is not None else polygon_path(ring, rotation=twist), hole))
        if paths:
            out[key] = paths
    return out


def _raw(paths: list[tuple[BoundaryPath, bool]]) -> np.ndarray:
    acc = np.zeros(6)
    for path, hole in paths:
        r = raw_moments(path)
        sign = np.sign(r[0]) if r[0] != 0.0 else 1.0
        acc += (-sign if hole else sign) * r
    return acc


def _props(raw: np.ndarray, label: str) -> dict[str, Any]:
    nan = float("nan")
    if not raw[0] > 0.0:
        return {"area": 0.0, "cx": nan, "cy": nan, "Ixx": nan, "Iyy": nan, "Ixy": nan,
                "r_gyr_x": nan, "r_gyr_y": nan, "label": label}
    props: dict[str, Any] = dict(SecondMomentTensor.from_raw(raw).as_properties())
    a = props["area"]
    props["r_gyr_x"] = float(np.sqrt(max(props["Ixx"], 0.0) / a))
    props["r_gyr_y"] = float(np.sqrt(max(props["Iyy"], 0.0) / a))
    props["label"] = label
    return props


def green_section_properties(
    section: Any,
    labels: Iterable[str] | None = None,
    *,
    corner_deg: float = 75.0,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Per-label properties of the constructive labels by Green's theorem on tagged boundaries.

    Returns ``(properties, meta)``; ``properties`` has the schema of
    :func:`~implicit_geometry_kernel.section.properties.polygons.section_properties_from_polygons`
    and ``meta`` counts the curved and straight pieces.
    """
    paths = label_boundary_paths(section, labels, corner_deg=corner_deg)
    props = {k: _props(_raw(v), k) for k, v in paths.items()}
    arcs = sum(p.arcs for v in paths.values() for p, _ in v)
    pieces = sum(p.segments() for v in paths.values() for p, _ in v)
    return props, {"green_arcs": int(arcs), "green_cuts": int(pieces - arcs), "green_corner_deg": float(corner_deg)}


def section_property_sensitivity(
    section_at: Callable[[float], Any],
    p: float,
    labels: Iterable[str] | None = None,
    *,
    dp: float | None = None,
    corner_deg: float = 75.0,
) -> dict[str, dict[str, float]]:
    """Derivatives of each label's area, centroid and second moments with respect to ``p``.

    ``section_at`` maps the parameter to a built section (for example
    ``lambda t: SectionGeometry(spec(t), options).execute().get_results().section``).
    The boundary of each constructive label at ``p`` is tagged as for
    :func:`green_section_properties`; its outward normal velocity comes from a
    central difference of that label's field in ``p`` (step ``dp``, default
    ``1e-6 * max(1, |p|)``), and Hadamard's formula (R7.19) gives the derivative
    of every moment. Returns ``{label: {"area", "cx", "cy", "Ixx", "Iyy", "Ixy"}}``
    per unit of ``p``.
    """
    p = float(p)
    step = float(dp) if dp is not None else 1e-6 * max(1.0, abs(p))
    cache: dict[float, Any] = {}

    def built(q: float) -> Any:
        if q not in cache:
            cache[q] = section_at(q)
        return cache[q]

    here = built(p)
    constructive, _ = classify_property_labels([_label_key(k) for k in getattr(here, "labels", ())])
    want = list(constructive) if labels is None else [_label_key(k) for k in labels]
    paths = label_boundary_paths(here, want, corner_deg=corner_deg)
    return _label_derivatives(here, paths, built, p, step)


def _label_derivatives(
    here: Any,
    paths: dict[str, list[tuple[BoundaryPath, bool]]],
    built: Callable[[float], Any],
    p: float,
    step: float,
) -> dict[str, dict[str, float]]:
    """Hadamard derivatives (R7.21) of each label in ``paths``, with the fields of ``built(p ± step)``."""
    components = {_label_key(k): k for k in getattr(here, "labels", ())}
    out: dict[str, dict[str, float]] = {}
    for key, items in paths.items():
        label = components.get(key, key)

        def field_at(q: float, _label: Any = label) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
            sec = built(q)
            return lambda x, y: np.asarray(sec.eval(_label, x, y), float)

        def velocity(pts: np.ndarray) -> np.ndarray:
            return shape_velocity(field_at, p, pts, dp=step)

        raw = _raw(items)
        draw = moment_sensitivity([path for path, _ in items], velocity)
        d = tensor_sensitivity(raw, draw)
        m = d["matrix"]
        out[key] = {"area": float(d["area"]), "cx": float(d["centroid"][0]), "cy": float(d["centroid"][1]),
                    "Ixx": float(m[1, 1]), "Iyy": float(m[0, 0]), "Ixy": float(m[0, 1])}
    return out


__all__ = ["green_section_properties", "label_boundary_paths", "section_property_sensitivity"]
