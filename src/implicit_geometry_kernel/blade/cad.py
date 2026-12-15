"""Optional STEP export of mid-surface patches (extra ``[cad]``, cadquery)."""

from __future__ import annotations

from pathlib import Path


def cadquery_available() -> bool:
    """Whether ``cadquery`` can be imported (needed for STEP export)."""
    try:
        import cadquery  # noqa: F401
    except ImportError:
        return False
    return True


def write_mid_surface_step(path, patches) -> str:
    """Write lofted mid-surface patches as a STEP file.

    ``patches`` is ``[(name, rings)]`` with ``rings`` shaped ``(n_span, n_chord, 3)``.
    A :class:`~implicit_geometry_kernel.provenance.Provenance` goes to
    ``<stem>.provenance.json`` beside the file (decision 0047).
    """
    try:
        import cadquery as cq
    except ImportError as exc:
        raise ImportError(
            "STEP export needs extra [cad] (cadquery). Install implicit-geometry-kernel[cad]."
        ) from exc

    path = Path(path)
    patches = list(patches)
    solids = []
    for name, rings in patches:
        rings = list(rings)
        wires = []
        for ring in rings:
            pts = [cq.Vector(float(p[0]), float(p[1]), float(p[2])) for p in ring]
            pts.append(pts[0])
            wires.append(cq.Wire.makePolygon(pts))
        solid = cq.Solid.makeLoft(wires)
        if hasattr(solid, "label"):
            solid.label = str(name)
        solids.append(solid)
    if not solids:
        raise ValueError("no mid-surface patches to export")
    compound = cq.Compound.makeCompound(solids) if len(solids) > 1 else solids[0]
    cq.exporters.export(compound, str(path))
    from implicit_geometry_kernel.provenance import collect_provenance, write_sidecar

    write_sidecar(path, collect_provenance("mid_surface_step", details={
        "patches": [str(n) for n, _ in patches], "cadquery_version": getattr(cq, "__version__", None)}))
    return str(path)


__all__ = ["cadquery_available", "write_mid_surface_step"]
