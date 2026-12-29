"""BG-279: a web whose layers taper to nothing keeps its taper.

The web starts and ends where its layers together reach an end gauge, the smaller of
1 mm and 5 % of the web's thickest stack, found between the file's rows. All blades here
are synthetic (a NACA 2418 planform written by ``write_windio``).
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from implicit_geometry_kernel.blade import read_windio_outer_shape
from implicit_geometry_kernel.blade.windio_layers import windio_layer_extents
from implicit_geometry_kernel.blade.windio_nd import (WEB_END_GAUGE, WEB_END_SHARE,
                                                      end_webs_with_their_layers)
from implicit_geometry_kernel.mesh import section_solid_mesh, shell_mesh
from implicit_geometry_kernel.provenance import capture_events

sys.path.insert(0, str(Path(__file__).parent))
import test_windio_web_gauge as G  # noqa: E402


def _tapered(peak: float, grid, shape) -> dict:
    """The two-web blade with the aft web's layers scaled to ``peak`` together, along ``shape``."""
    doc = G._doc()
    s = doc["components"]["blade"]["structure"]
    s["layers"] = [lay for lay in s["layers"] if lay["name"] != "orphan_foam"]
    aft = [lay for lay in s["layers"] if lay.get("web") == "aft"]
    total = sum(lay["thickness"]["values"][0] for lay in aft)
    for lay in aft:
        t = lay["thickness"]["values"][0] * peak / total
        lay["thickness"] = G._table(grid, [t * f for f in shape])
    return doc


def _aft(structure: dict, **kw) -> tuple[float, float]:
    aft = [w for w in end_webs_with_their_layers(structure, **kw)["webs"] if w["name"] == "aft"][0]
    return aft["start_nd_span"], aft["end_nd_span"]


def test_a_web_keeps_its_taper_to_the_end_gauge_bg279():
    """#680: rows 0, 0, 4, 4, 0, 0 mm at 0, 0.2, ... 1 once gave the web 0.4 to 0.6 of the span."""
    doc = _tapered(0.004, [0, 0.2, 0.4, 0.6, 0.8, 1.0], [0, 0, 1, 1, 0, 0])
    structure = doc["components"]["blade"]["structure"]
    gauge = min(WEB_END_GAUGE, WEB_END_SHARE * 0.004)
    with capture_events() as record:
        lo, hi = _aft(structure)
    # linear between rows: the stack is `gauge` thick a share gauge/peak into each taper
    assert lo == pytest.approx(0.2 + 0.2 * gauge / 0.004, rel=1e-12)
    assert hi == pytest.approx(0.8 - 0.2 * gauge / 0.004, rel=1e-12)
    event, = [e for e in record if e.kind == "clamp" and e.data.get("web") == "aft"]
    # the two slivers below the gauge: (gauge/peak)^2 of each taper's triangle, of the whole web
    whole = 0.2 + 0.2  # two triangles of height 1 and base 0.2, and the 0.2-long plateau
    assert event.data["lost_share"] == pytest.approx(2 * 0.1 * (gauge / 0.004) ** 2 / whole, rel=1e-9)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        geo = G._blade(doc)
    # the web stands in the taper, where it once had no section
    assert len(geo.section_at(0.3 * G.SPAN).shell_graph().webs) == 2
    assert len(geo.section_at(0.9 * G.SPAN).shell_graph().webs) == 1


@pytest.mark.parametrize("peak", [0.0015, 0.012])
def test_a_thin_web_keeps_the_same_share_of_its_taper(peak):
    """A web of 1.5 mm in all lost two thirds of a 1 mm end gauge's taper; it now starts 5 % of
    its thickness in, and its wall there is its layers' total."""
    doc = _tapered(peak, [0, 0.2, 0.4, 1.0], [0, 0, 1, 1])
    structure = doc["components"]["blade"]["structure"]
    gauge = min(WEB_END_GAUGE, WEB_END_SHARE * peak)
    lo, hi = _aft(structure)
    assert lo == pytest.approx(0.2 + 0.2 * gauge / peak, rel=1e-12) and hi == 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        geo = G._blade(doc)
    z = lo * G.SPAN + 1e-3
    ext, skipped = windio_layer_extents(structure, geo, read_windio_outer_shape(doc).z_of_s)
    assert skipped == ()
    web = [r for r in geo.section_at(z).shell_graph().webs if r.name == "shear_web_1"][0]
    layers = sum(float(e.thickness_at(0.5, z)) for e in ext if e.host == web.name)
    assert float(np.mean(web.thickness)) == pytest.approx(layers, rel=1e-6)
    assert shell_mesh(geo, h=0.4, method="partition", sub_partitions=ext).elements


def test_a_thick_enough_web_starts_where_it_is_one_millimetre_thick():
    doc = _tapered(0.030, [0, 0.2, 0.4, 1.0], [0, 0, 1, 1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        geo = G._blade(doc)
    assert WEB_END_SHARE * 0.030 > WEB_END_GAUGE
    z = (0.2 + 0.2 * WEB_END_GAUGE / 0.030) * G.SPAN + 1e-3
    structure = doc["components"]["blade"]["structure"]
    ext, _ = windio_layer_extents(structure, geo, read_windio_outer_shape(doc).z_of_s)
    # the solid mesh of the walls with the layers builds a millimetre past the start
    assert section_solid_mesh(geo.section_at(z), regions="walls", extents=ext).elements


def test_a_web_that_never_reaches_a_given_end_gauge_is_refused():
    """Never a quiet fall back to the rows: an end gauge above the web's stack is an error."""
    doc = _tapered(0.0008, [0, 0.2, 0.4, 1.0], [0, 0, 1, 1])
    with pytest.raises(ValueError, match="'aft'.*never 1 mm thick"):
        _aft(doc["components"]["blade"]["structure"], end_gauge=1e-3)


def test_a_web_that_steps_is_unchanged():
    """No taper: the web starts at its step, as before."""
    doc = _tapered(0.012, [0, 0.3, 0.3, 1.0], [0, 0, 1, 1])
    with capture_events() as record:
        lo, hi = _aft(doc["components"]["blade"]["structure"])
    assert lo == pytest.approx(0.3, abs=1e-6) and hi == 1.0
    assert not [e for e in record if e.kind == "clamp" and e.data.get("web") == "aft"]
