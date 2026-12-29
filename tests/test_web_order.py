"""IEA 15 web anchors stay in chord order through the web window (BG-037)."""

import os
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def _catalogue():
    env = os.environ.get("PRIVATE_DATA_DIR")
    roots = ([Path(env)] if env else []) + [ROOT / "private_data"]
    for path in roots:
        if (path / "wind" / "iea15" / "IEA-15-240-RWT.yaml").is_file():
            return path
    return None


def _yaml():
    root = _catalogue()
    return root / "wind" / "iea15" / "IEA-15-240-RWT.yaml"


@pytest.mark.skipif(_catalogue() is None, reason="private blade data not cloned")
def test_iea15_cap_stays_outside_the_webs_near_the_tip():
    import runpy

    ns = runpy.run_path(str(ROOT / "examples" / "_shared" / "private_data.py"))
    _name, geo, _z = ns["load_windio"](_yaml())
    # The webs end where their layers end (BG-142), short of the arc grid's last web
    # sample. Over their last metres the anchors follow the placed feet, and the caps
    # stay outside them.
    end = min(w.z1 for w in geo.region_graph.webs)
    checked = 0
    for z in np.linspace(end - 2.0, end, 21):
        feet = geo._web_positions_fn(float(z))
        anchors = dict(geo.region_graph.evaluate_anchors(float(z)))
        if len(feet) < 2:
            continue
        mids = [0.5 * (a + b) for a, b in feet]
        assert anchors["web_0"] == pytest.approx(mids[0], abs=1e-6)
        assert anchors["web_1"] == pytest.approx(mids[1], abs=1e-6)
        assert anchors["web_0"] < anchors["web_1"]
        if "cap_lo" in anchors:
            assert anchors["cap_lo"] < anchors["web_0"]
        if "cap_hi" in anchors:
            assert anchors["web_1"] < anchors["cap_hi"]
        checked += 1
    assert checked > 0
    # past the webs' ends the caps go on, in order, with no web anchor left over
    at_tip = dict(geo.region_graph.evaluate_anchors(113.3))
    assert "web_0" not in at_tip and "web_1" not in at_tip
    assert at_tip["cap_lo"] < at_tip["cap_hi"]
