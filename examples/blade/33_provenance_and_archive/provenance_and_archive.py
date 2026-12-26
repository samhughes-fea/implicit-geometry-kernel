"""Provenance records, events, tolerances and the .igk archive (decision 0047, U8).

Checks:

1. every product carries one `Provenance` record: the mesh's names the mesher, the
   kernel version, dependency versions (GEOS among them), the tolerance set and an
   inputs digest; a jet's names the probe key (s, z, plane), and probing again from
   that key gives the same section;
2. every file carries it: a VTU and a windIO 2.0 document read back with
   `read_provenance` to the same digest;
3. events: a windIO blade whose pitch axis sits on the leading edge is clamped on
   reading, and the clamp event travels into the records of its jets and meshes;
4. `Tolerances`: a field built to a 0.25 mm fidelity has more stations and smaller
   bay gaps than one built to the 1 mm default, and its jets' records say which set
   made them;
5. the archive: blade, field, mesh, jets and named arrays saved to one `.igk` file
   load back equal, the blade rebuilt from its recipe and checked against its
   geometry digest; a changed digest is refused. A saved jet keeps its runs,
   mid-surface and integrals; its rates need the field, from `Archive.reprobe` (BG-120).

    python examples/blade/33_provenance_and_archive/provenance_and_archive.py
"""

import json
import shutil
import sys
import tempfile
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np  # noqa: E402
from _shared.plotting import NAVY, RED, REFERENCE, SERIES, note, plt, save  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, write_windio  # noqa: E402
from implicit_geometry_kernel.archive import ArchiveError  # noqa: E402
from implicit_geometry_kernel.archive import load as load_archive  # noqa: E402
from implicit_geometry_kernel.archive import save as save_archive  # noqa: E402
from implicit_geometry_kernel.blade import BladeField, probe  # noqa: E402
from implicit_geometry_kernel.mesh import shell_mesh, write_vtu  # noqa: E402
from implicit_geometry_kernel.provenance import read_provenance  # noqa: E402
from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES, Tolerances  # noqa: E402
from implicit_geometry_kernel.blade import blade_from_windio

S = 1.37
TIGHT = Tolerances(fidelity=0.00025)


def blade() -> BladeGeometry:
    stations = [
        Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
        Station(2.0, 1.0, Airfoil.naca4("4418"), twist=4.0, pitch_axis=0.3),
        Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3),
    ]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                         pitch_axis=0.3, span_interp="linear")


def check_records(geo, field, mesh):
    print("1. every product carries one record (decision 0047)")
    rec = mesh.provenance_record()
    print(f"   mesh: product {rec.product}, mesher {rec.details.get('mesher')}, kernel {rec.kernel_version}, "
          f"GEOS {rec.dependencies.get('geos')}, inputs digest {rec.inputs_digest[:12]}...")
    assert rec.kernel_version.startswith("0.9.") and rec.details.get("mesher") == "partition"
    assert rec.tolerances == {k: float(v) for k, v in vars(DEFAULT_TOLERANCES).items()}
    assert len(rec.inputs_digest) == 64
    jet = probe(field, S)
    key = jet.provenance.record.details
    again = probe(field, key["s"], key["plane"])
    a, b = jet.integrals(), again.integrals()
    print(f"   jet: product {jet.provenance.record.product}, key s = {key['s']}, z = {key['z']:.4f}, "
          f"plane {key['plane']}; probing the key again: |dA| {abs(a.area - b.area):.1e}, |dIxx| {abs(a.ixx - b.ixx):.1e}")
    assert a.area == b.area and a.ixx == b.ixx
    return rec, jet


def check_files(geo, mesh, rec, out: Path) -> dict:
    print("2. every file carries the record")
    write_vtu(mesh, out / "blade.vtu")
    from_vtu = read_provenance(out / "blade.vtu")
    doc = write_windio(geo, version="2.0")
    from_windio = read_provenance(doc)
    print(f"   VTU: product {from_vtu.product}, digest matches the mesh: "
          f"{from_vtu.details['digest'] == rec.details['digest']}; windIO: product {from_windio.product}")
    assert from_vtu.details["digest"] == rec.details["digest"] and from_windio.product == "windio"
    return doc


def check_events(doc) -> list:
    print("3. a clamp on reading travels into every record")
    offs = doc["components"]["blade"]["outer_shape"]["section_offset_y"]
    offs["values"] = [0.0 for _ in offs["values"]]  # the pitch axis on the leading edge
    clipped = blade_from_windio(doc)
    jet = probe(clipped, 1.0)
    mesh = shell_mesh(clipped, h=0.12)
    events = [e for e in jet.provenance.record.events if e.kind == "clamp"]
    on_mesh = [e for e in mesh.provenance_record().events if e.kind == "clamp"]
    for e in events[:2]:
        print(f"   {e.kind} at {e.where}: {e.message}")
    print(f"   clamp events: {len(events)} on the jet, {len(on_mesh)} on the mesh")
    assert events and on_mesh
    return events


def check_tolerances(geo):
    print("4. the tolerance set decides the field and is recorded")
    rows = []
    for label, tol in (("default 1 mm", DEFAULT_TOLERANCES), ("0.25 mm", TIGHT)):
        f = BladeField(geo, tolerances=tol)
        gap = float(f.report.max_gap)
        rec = probe(f, S).provenance.record
        rows.append((label, len(f.stations), gap, rec.tolerances["fidelity"], np.asarray(f.stations)))
        print(f"   {label}: {len(f.stations)} stations, largest bay gap {1e3 * gap:.3f} mm, "
              f"jet record fidelity {rec.tolerances['fidelity']}")
        assert gap <= tol.fidelity and rec.tolerances["fidelity"] == tol.fidelity
    assert rows[1][1] > rows[0][1]
    return rows


def check_archive(geo, field, mesh, jet, out: Path):
    print("5. the .igk archive round trip")
    thickness = np.asarray(mesh.thickness, float)
    path = save_archive(out / "blade.igk", blade=geo, field=field, mesh=mesh, jets=[jet, probe(field, 3.1)],
                        fields={"element_thickness": thickness}, notes="worked example blade/33")
    back = load_archive(path)
    same_nodes = np.array_equal(np.asarray(back.mesh.nodes), np.asarray(mesh.nodes))
    same_stations = list(back.field.stations) == list(field.stations)
    saved = back.jets[0]
    same_jet = all(np.array_equal(np.asarray(saved.runs[k].points), np.asarray(jet.runs[k].points)) for k in jet.runs)
    same_jet &= np.array_equal(np.asarray(saved.mid_surface().points), np.asarray(jet.mid_surface().points))
    same_jet &= back.reprobe(0).integrals().ixx == jet.integrals().ixx
    same_jet &= saved.integrals() == jet.integrals()
    try:
        saved.rates()
        rates = "answer"
    except ValueError as exc:
        rates = f"refuse: {exc}"
    print(f"   a saved jet's runs, mid-surface and integrals() equal the original's; its rates() {rates}")
    assert rates.startswith("refuse")
    same_array = np.array_equal(back.fields["element_thickness"], thickness)
    with zipfile.ZipFile(path) as zf:
        sizes = {}
        for info in zf.infolist():
            part = info.filename.split("/")[0] if info.filename.startswith("arrays/") else info.filename
            key = "manifest (JSON)" if part == "manifest.json" else "arrays (.npy)"
            sizes[key] = sizes.get(key, 0) + info.file_size
        manifest = json.loads(zf.read("manifest.json"))
    print(f"   {path.stat().st_size / 1024:.0f} kB on disk; contents {manifest['provenance']['details']['contents']}; "
          f"nodes equal {same_nodes}, stations equal {same_stations}, jet equal {same_jet}, array equal {same_array}")
    assert same_nodes and same_stations and same_jet and same_array
    manifest["digests"]["blade_geometry"] = "0" * 64
    bad = out / "tampered.igk"
    with zipfile.ZipFile(path) as zin, zipfile.ZipFile(bad, "w") as zout:
        for info in zin.infolist():
            data = json.dumps(manifest).encode() if info.filename == "manifest.json" else zin.read(info.filename)
            zout.writestr(info, data)
    try:
        load_archive(bad)
    except ArchiveError as exc:
        print(f"   a changed geometry digest is refused: {str(exc)[:90]}...")
    else:
        raise AssertionError("a tampered archive loaded")
    load_archive(bad, verify=False)
    return sizes, manifest["provenance"]


def figure(rows, sizes, record, events) -> None:
    fig = plt.figure(figsize=(14.0, 7.6))
    grid = fig.add_gridspec(2, 2, width_ratios=[1.1, 1.0], hspace=0.38, wspace=0.25)
    ax0 = fig.add_subplot(grid[0, 0])
    ax1 = fig.add_subplot(grid[1, 0])
    ax2 = fig.add_subplot(grid[:, 1])

    for k, (label, n, gap, fid, zs) in enumerate(rows):
        ax0.plot(zs, np.full(len(zs), k), "|", ms=14, color=SERIES[k], mew=1.6)
        ax0.annotate(f"{label}: {n} stations, largest gap {1e3 * gap:.2f} mm", (0.0, k + 0.28), fontsize=8)
    ax0.set(ylim=(-0.6, 1.8), xlabel="z [m]", yticks=[], title="(a) the field's stations under two tolerance sets")

    names = list(sizes)
    ax1.barh(names, [sizes[n] / 1024 for n in names], color=[NAVY, SERIES[2]][: len(names)])
    ax1.set(xlabel="uncompressed size [kB]", title="(b) what a .igk archive holds")

    ax2.axis("off")
    lines = [f"product          {record['product']}",
             f"kernel           {record['kernel_version']}",
             "git, created     (the commit and UTC time of this run)",
             f"inputs digest    {str(record['inputs_digest'])[:24]}...",
             "dependencies"]
    lines += [f"   {k:<12}  {v}" for k, v in sorted(record["dependencies"].items())]
    lines += ["tolerances"] + [f"   {k:<12}  {v:g}" for k, v in record["tolerances"].items()]
    lines += ["details", f"   contents      {', '.join(record['details']['contents'])}"]
    lines += ["", "an event from another blade (3):", f"   {events[0].kind} at {events[0].where}"]
    ax2.text(0.0, 1.0, "\n".join(lines), family="monospace", fontsize=8, va="top", transform=ax2.transAxes,
             color=REFERENCE)
    ax2.set_title("(c) the archive's provenance record (igk.provenance/1)", loc="left")
    ax2.plot([], [], color=RED)
    fig.subplots_adjust(bottom=0.08, left=0.05, right=0.98)
    note(fig, "Records are plain JSON; the commit, time, platform and dependency versions are those of the run "
              "that drew this figure.")
    save(fig, __file__, "provenance_and_archive")


def main():
    geo = blade()
    field = BladeField(geo)
    mesh = shell_mesh(geo, h=0.12)
    out = Path(tempfile.mkdtemp(prefix="igk_example_"))
    try:
        rec, jet = check_records(geo, field, mesh)
        doc = check_files(geo, mesh, rec, out)
        events = check_events(doc)
        rows = check_tolerances(geo)
        sizes, record = check_archive(geo, field, mesh, jet, out)
    finally:
        shutil.rmtree(out, ignore_errors=True)
    figure(rows, sizes, record, events)


if __name__ == "__main__":
    main()
