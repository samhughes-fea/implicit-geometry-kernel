"""How the partition mesher follows a partition boundary along the span."""

import sys
from types import SimpleNamespace

import implicit_geometry_kernel.mesh.shell.partition_mesh  # noqa: F401

# The package's door has a function of the module's name.
_mesher = sys.modules["implicit_geometry_kernel.mesh.shell.partition_mesh"]

FORE = ("skin", "cap")
AFT = ("cap", "skin")


def _orders(stations):
    """The mesh lines' order round the ring at each station of ``[{kind pair: u}]``."""
    loops = [SimpleNamespace(boundaries=list(at.items())) for at in stations]
    foot = [{("junction", "web", 0): 0.2} for _ in stations]  # a web that has ended: its foot is held
    real = _mesher._track_boundaries(loops, {}, foot)
    lines = _mesher._hold_among_feet(real, foot)
    return real, [[k for k, _ in sorted(at.items(), key=lambda kv: kv[1])] for at in lines]


def test_a_line_that_ended_before_its_successor_began_is_not_taken_up_again():
    """BG-146: the cap jumps along the skin, so its edges are new lines, and its aft edge
    then jumps back to where the first one ended. Taken for that line, which had been held
    before the new fore edge, it crossed that edge."""
    real, orders = _orders([
        {FORE: 0.30, AFT: 0.68},
        {FORE: 0.72, AFT: 0.80},
        {FORE: 0.695, AFT: 0.709},
    ])
    assert all(order == orders[0] for order in orders)
    slot = ("junction", "web", 0)
    assert ("partition_boundary", (AFT, slot), 0) not in real[2]


def test_a_line_absent_for_a_station_is_the_same_line_after_it():
    real, orders = _orders([{FORE: 0.30, AFT: 0.60}, {AFT: 0.60}, {FORE: 0.31, AFT: 0.60}])
    assert set(real[0]) == set(real[2])
    assert all(order == orders[0] for order in orders)
