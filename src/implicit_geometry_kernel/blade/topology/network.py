"""Station wall network: labelled midlines with integer feature ids.

This is the geometric graph a mesher lofts. It is extracted from a ``SectionCut``,
not from Gmsh. Feature ids come from :class:`~implicit_geometry_kernel.sdf.nodes.base.FeatureTable`.
"""

from __future__ import annotations


from dataclasses import dataclass

import numpy as np

from implicit_geometry_kernel.blade.cut import SectionCut
from implicit_geometry_kernel.sdf.nodes.base import FeatureSpec, FeatureTable, SDFNode
from implicit_geometry_kernel.sdf.nodes.tagged import PolylineBandSDF, PriorityUnionNode, TagNode


@dataclass(frozen=True)
class WallBranch:
    """One wall of the station network (a loftable midline)."""

    spec: FeatureSpec
    kind: str
    points: np.ndarray
    thickness: float
    side: str | None = None

    @property
    def label(self) -> str:
        return self.spec.name

    @property
    def feature_id(self) -> int:
        return self.spec.id


def wall_meta_from_cut(cut: SectionCut, table: FeatureTable | None = None) -> tuple[SDFNode, FeatureTable]:
    """Tagged bands of the shell graph: one wall loop plus webs, no nested cap strip."""
    from implicit_geometry_kernel.blade.shell_graph import shell_graph

    if table is None:
        table = FeatureTable()
    nodes: list[SDFNode] = []
    prios: list[int] = []
    graph = shell_graph(cut)
    for run in graph.loop + graph.webs:
        spec = table.add(run.name, run.kind)
        band = PolylineBandSDF(run.points[:, :2], max(0.5 * float(run.thickness), 1e-6), spec.id)
        nodes.append(TagNode(band, spec.id))
        prios.append(spec.priority)
    if not nodes:
        raise ValueError("section has no shell runs to tag")
    return PriorityUnionNode(nodes, prios), table


