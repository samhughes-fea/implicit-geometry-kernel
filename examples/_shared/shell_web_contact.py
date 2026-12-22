"""A local three-sheet split where a measured ownership boundary reaches a web foot."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from _shared.shell_event_chart import TrialBlocked, point_key, material
from _shared.shell_patch_audit import edges, key
from implicit_geometry_kernel.mesh.quality import element_quality
from implicit_geometry_kernel.mesh.shell.fields import _foot_arc
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES


@dataclass
class Contact:
    edge: tuple
    node: int
    uv: tuple
    xyz: np.ndarray
    owners: tuple
    bracket: tuple

    def split(self, cycle):
        ring = []
        for a, b in edges(cycle):
            ring.append(a)
            if key(a, b) == self.edge:
                ring.append(self.node)
        return ring


def contacts(slabs, external, uv, section, first_node):
    """Detect changes of physical owner immediately aft of either foot across a bracket."""
    found = []
    for (_, left), (zs, right) in zip(slabs, slabs[1:]):
        a, b = left[-1], right[0]
        if a.z >= b.z:
            continue
        for side, band in ((0.0, 0), (1.0, -1)):
            owners = a.bands[band][2], b.bands[band][2]
            if owners[0] == owners[1]:
                continue
            z = float(zs[0])
            hit = [
                key(i, j)
                for i, j in external
                if uv[i][1] == uv[j][1] == side and min(uv[i][0], uv[j][0]) < z < max(uv[i][0], uv[j][0])
            ]
            if not hit:  # The cut can already be a perimeter vertex.
                continue
            if len(hit) != 1:
                raise TrialBlocked("Ambiguous host edge for the web-foot contact")
            found.append(
                Contact(hit[0], first_node + len(found), point_key(z, side), section(z).point(side), owners, (a.z, b.z))
            )
    return found


def incident_faces(mesh, old, contact, web):
    """Locate the complete edge star by node IDs, including the forward skin and the incident web."""
    star = [
        i
        for i, c in enumerate(mesh.elements)
        if contact.edge[0] in c and any(key(a, b) == contact.edge for a, b in edges(c))
    ]
    aft = set(old).intersection(star)
    outside = [i for i in star if i not in aft]
    if (
        len(aft) != 1
        or sorted(mesh.surface[i] for i in outside) != ["skin", "web"]
        or any(mesh.partition[i] != web for i in outside if mesh.surface[i] == "web")
    ):
        raise TrialBlocked("Contact edge does not have two skin faces and the selected web")
    return star, outside


def split_attached_face(mesh, i, contact):
    """Keep the opposite boundary fixed. Rank the two triangle/quad fills by worst physical Jacobian."""
    cell = mesh.elements[i]
    if len(cell) != 4:
        raise TrialBlocked("The incident face is not a four-sided block")
    ring = contact.split(cell)
    k = ring.index(contact.node)
    p, b, c, d, a = ring[k:] + ring[:k]
    options = [((p, b, c), (p, c, d, a)), ((d, a, p), (p, b, c, d))]
    nodes = np.array([contact.xyz if n == p else mesh.nodes[n] for n in (p, b, c, d, a)])
    idx = {n: j for j, n in enumerate((p, b, c, d, a))}
    normal = np.cross(mesh.nodes[b] - mesh.nodes[a], mesh.nodes[d] - mesh.nodes[a])
    choices = []
    for cells in options:
        local = [tuple(idx[n] for n in t) for t in cells]
        if any(
            np.dot(normal, np.cross(nodes[t[k]] - nodes[t[0]], nodes[t[k + 1]] - nodes[t[0]])) <= 0
            for t in local
            for k in range(1, len(t) - 1)
        ):
            continue
        table = element_quality(nodes, local, np.full(2, mesh.thickness[i]))
        choices.append(((-float(min(table["scaled_jacobian"])), float(max(table["aspect"]))), cells))
    if not choices:
        raise TrialBlocked("Both incident-face diagonals reverse a facet")
    return min(choices)[1]


def attachment_probes(geo, mesh, nodes, replacements):
    """Compare facet samples with the nearest physical section run, on both sides of the split."""
    from functools import lru_cache

    @lru_cache(None)
    def runs(z):
        g = geo.section_at(z).shell_graph(include_solids=False)
        return (*g.loop, *g.webs)

    def probe(i, cells):
        hits = missing = reversed_facets = samples = 0
        maximum = 0.0
        host = mesh.partition[i].split(":")[0]
        original = mesh.nodes[list(mesh.elements[i])]
        ref = np.cross(original[1] - original[0], original[-1] - original[0])
        for cell in cells:
            vs = nodes[list(cell)]
            for k in range(1, len(vs) - 1):
                t = vs[[0, k, k + 1]]
                reversed_facets += np.dot(ref, np.cross(t[1] - t[0], t[2] - t[0])) <= 0
                centre = t.mean(axis=0)
                for p in (centre, *((centre + t) / 2)):
                    distances = [(_foot_arc(r.points, p[:2])[0], material(r)[0]) for r in runs(float(p[2]))]
                    same = [d for d, h in distances if h == host]
                    samples += 1
                    missing += not same
                    hits += not same or min(same) > min(d for d, _ in distances) + DEFAULT_TOLERANCES.coincident
                    if same:
                        maximum = max(maximum, min(same))
        return dict(
            samples=samples,
            wrong_owner=int(hits),
            absent_owner=missing,
            reversed_facets=int(reversed_facets),
            max_owner_distance_m=maximum,
        )

    return {
        mesh.surface[i]: dict(
            element=i, host=mesh.partition[i], before=probe(i, [mesh.elements[i]]), after=probe(i, replacements[i])
        )
        for i in replacements
    }


def split_cavity_edge(mesh, web, section, old, external, uv, slabs, record):
    """Attach one witnessed contact to all three faces and record incompatible boundaries."""
    found = contacts(slabs, external, uv, section, len(mesh.nodes))
    record["contacts"] = [
        dict(
            side="PS" if c.uv[1] == 0 else "SS",
            z_m=c.uv[0],
            bracket_m=c.bracket,
            owners=c.owners,
            edge=c.edge,
            edge_z_m=mesh.nodes[list(c.edge), 2].tolist(),
            xyz_m=c.xyz.tolist(),
        )
        for c in found
    ]
    if len(found) != 1:
        raise TrialBlocked(f"Expected one between-node web-foot contact, found {len(found)}")
    contact = found[0]
    star, outside = incident_faces(mesh, old, contact, web)
    record["incident_faces"] = [dict(id=i, surface=mesh.surface[i], patch=mesh.name[i]) for i in star]
    attachments = {i: split_attached_face(mesh, i, contact) for i in outside}
    record["incident_perimeters"] = [len(contact.split(mesh.elements[i])) for i in outside]
    uv[contact.node] = contact.uv
    split_edges = []
    for a, b in external:
        if key(a, b) == contact.edge:
            split_edges.extend([(a, contact.node), (contact.node, b)])
        else:
            split_edges.append((a, b))
    record["split_skin_exterior"] = len(split_edges)
    return contact, attachments, split_edges


def contact_rejections(checked):
    """Return mixed-face, physical and patch-level quality failures of the assembled trial."""
    reasons = []
    reasons.append("single split requires a residual triangle on each adjacent quadrilateral")
    for role, probes in checked["incident_face_probes"].items():
        if probes["after"]["wrong_owner"] or probes["after"]["reversed_facets"]:
            reasons.append(f"{role} facet ownership or orientation")
    for row in checked["patches"]:
        a, b = row["before"], row["after"]
        if not b:
            continue
        if b["scaled_jacobian_min"] <= 0:
            reasons.append(f"{row['region']} nonpositive Jacobian")
        if a and any(b[k] > a[k] + 1e-8 for k in ("aspect_max", "corner_skew_max_deg", "volume_ratio_max")):
            reasons.append(f"{row['region']} patch quality regression")
        if a and b["scaled_jacobian_min"] < a["scaled_jacobian_min"] - 1e-8:
            reasons.append(f"{row['region']} patch Jacobian regression")
    return reasons
