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


def _loops(stations, length=2.0):
    return [SimpleNamespace(boundaries=list(at), length=length) for at in stations]


def test_an_edge_that_moves_far_over_a_long_bay_is_the_same_line():
    """BG-168: 3 % of the loop is far for a bay of 10 mm and near for one of 600 mm."""
    foot = [{("junction", "web", 0): 0.2}] * 2
    loops = _loops([[(FORE, 0.30), (AFT, 0.60)], [(FORE, 0.36), (AFT, 0.65)]])
    far = _mesher._track_boundaries(loops, {}, foot, [2.0, 2.6])
    assert set(far[0]) == set(far[1])
    near = _mesher._track_boundaries(loops, {}, foot, [2.0, 2.01])
    assert not set(near[0]) & set(near[1])


def test_the_closure_end_on_the_ring_start_does_not_cross_a_web_foot():
    """BG-166: the closure ended on one web's cap past a second web's foot; when that web's
    cap takes it to the ring start, on the near side of the foot, it is another line."""
    pair = (_mesher.CLOSURE_NAME, "cap")
    web = ("junction", "web", 1)
    loops = _loops([[(pair, 0.12)], [(pair, 0.0)]])
    past = _mesher._track_boundaries(loops, {}, [{web: 0.0016}, {web: 0.0031}])
    assert not set(past[0]) & set(past[1])
    # With the foot on the ring start itself there is nothing to cross (BG-148).
    on = _mesher._track_boundaries(loops, {}, [{web: 0.0}, {web: 0.0}])
    assert set(on[0]) == set(on[1])


def test_an_edge_that_reaches_a_web_foot_is_held_on_it():
    """BG-168: at the middle station the cap edge stands on the foot, then leaves it on the same side."""
    web = ("junction", "web", 0)
    feet = {(j, "web", 0): 0.20 for j in range(3)}
    lines = [{web: 0.20}] * 3
    loops = _loops([[(AFT, 0.21)], [(AFT, 0.20)], [(AFT, 0.215)]])
    z = [0.0, 0.1, 0.2]
    bounds = _mesher._track_boundaries(loops, feet, lines, z)
    assert set(bounds[0]) == set(bounds[2]) and not bounds[1]
    (key,) = bounds[0]
    assert _mesher._ends_on_feet(loops, feet, lines, bounds, z) == [{}, {key: 0.20}, {}]


def test_an_edge_that_jumps_to_a_foot_on_one_side_is_not_held_on_it():
    """BG-168: near the foot at the station after, 120 mm from it at the station before (a web starts there and the
    section changes at once): held on the foot the line would lean across the bay before."""
    web = ("junction", "web", 0)
    feet = {(j, "web", 0): 0.20 for j in range(3)}
    loops = _loops([[(AFT, 0.26)], [(AFT, 0.20)], [(AFT, 0.21)]])
    key = ("partition_boundary", (AFT, web), 0)
    bounds = [{key: 0.26}, {}, {key: 0.21}]
    assert _mesher._ends_on_feet(loops, feet, [{web: 0.20}] * 3, bounds, [0.0, 0.1, 0.2]) == [{}, {}, {}]
    assert _mesher._ends_on_feet(loops, feet, [{web: 0.20}] * 3, [{}, *bounds[1:]], [0.0, 0.1, 0.2])[1] == {key: 0.20}


def test_an_edge_keeps_its_line_while_it_waits_on_a_foot():
    """BG-168: a cap edge runs onto the foot after it, stays there for two stations and leaves on the side it came from."""
    web = ("junction", "web", 0)
    feet = {(j, "web", 0): 0.20 for j in range(4)}
    loops = _loops([[(AFT, 0.19)], [(AFT, 0.20)], [(AFT, 0.20)], [(AFT, 0.18)]])
    bounds = _mesher._track_boundaries(loops, feet, [{web: 0.20}] * 4, [0.0, 0.1, 0.2, 0.3])
    assert set(bounds[0]) == set(bounds[3]) and not bounds[1] and not bounds[2]
    # Left on the other side it is another line: this one would have crossed the foot.
    loops[3].boundaries = [(AFT, 0.22)]
    over = _mesher._track_boundaries(loops, feet, [{web: 0.20}] * 4, [0.0, 0.1, 0.2, 0.3])
    assert not set(over[0]) & set(over[3])


def test_the_closure_end_keeps_its_line_when_it_leaves_a_foot_beside_another_partition():
    """BG-168: the closure ends on the cap before the foot and on the skin after it; its end is one edge."""
    web = ("junction", "web", 0)
    cap, skin = (_mesher.CLOSURE_NAME, "cap"), (_mesher.CLOSURE_NAME, "skin")
    feet = {(j, "web", 0): 0.05 for j in range(4)}
    loops = _loops([[(cap, 0.04)], [(cap, 0.05)], [(skin, 0.04)], [(skin, 0.03)]])
    bounds = _mesher._track_boundaries(loops, feet, [{web: 0.05}] * 4, [0.0, 0.1, 0.2, 0.3])
    assert set(bounds[0]) == set(bounds[2]) == set(bounds[3]) and not bounds[1]


def test_the_closure_end_keeps_its_line_where_the_closure_gives_way_to_a_cap_at_a_foot():
    """BG-168: the closure shrinks onto a web foot and is gone at the next station, where the skin ends on the web's
    cap instead. That is the same end of the skin, not the line of a cap edge that ended further back."""
    web = ("junction", "web", 1)
    skin_at_cap, skin_at_closure = ("cap", "skin"), (_mesher.CLOSURE_NAME, "skin")
    at = [0.01, 0.01, 0.01, 0.03]  # the foot moves too, and takes the waiting line with it
    feet = {(j, "web", 1): u for j, u in enumerate(at)}
    loops = _loops([[(skin_at_cap, 0.03)], [(skin_at_closure, 0.06)], [(skin_at_closure, 0.01)], [(skin_at_cap, 0.04)]])
    bounds = _mesher._track_boundaries(loops, feet, [{web: u} for u in at], [0.0, 0.1, 0.2, 0.3])
    assert set(bounds[1]) == set(bounds[3]) != set(bounds[0]) and not bounds[2]


def test_a_boundary_that_stays_in_place_gives_way_to_its_successor_there():
    """BG-168: the caps reach the leading edge, so the boundary there changes its kinds and not its place. The later
    line is held on the earlier one, not on the web foot before them, where the two would change order."""
    web = ("junction", "web", 1)
    before, after = ("skin_a", "skin_b"), ("skin_a", "cap_b")
    feet = {(j, "web", 1): 0.49 for j in range(2)}
    loops, lines, z = _loops([[(before, 0.5)], [(after, 0.5)]]), [{web: 0.49}] * 2, [0.0, 0.1]
    bounds = _mesher._track_boundaries(loops, feet, lines, z)
    (first,), (second,) = bounds
    assert first != second
    assert _mesher._ends_on_feet(loops, feet, lines, bounds, z) == [{second: 0.5}, {first: 0.5}]


def test_a_row_between_two_closures_shuts_only_what_both_have():
    """BG-169: the closure at the root reaches one line further than the one outboard. The rows between took the set of
    the nearest, so that line stood on the trailing edge in one row and at its full width in the next."""
    b = [(("end", 0), 0.0), (("line", "near"), 0.1), (("line", "far"), 0.2), (("end", 1), 1.0)]
    loops = [SimpleNamespace(spans=lambda _name, hi=hi: [(0.0, hi)]) for hi in (0.2, None, None, 0.1)]
    breaks = [list(b) for _ in loops]
    names = [(_mesher.CLOSURE_NAME,), (), (), (_mesher.CLOSURE_NAME,)]
    ks, shut, covered = _mesher._collapse_closure(None, loops, names, breaks, [0.0, 0.1, 0.2, 0.3])
    assert (ks, covered[0], covered[3]) == ({0, 1}, {0, 1}, {0})
    assert shut == [frozenset(), {0}, {0}, frozenset()]
    assert [dict(at)[("line", "far")] for at in breaks] == [0.2] * 4
    assert [dict(at)[("line", "near")] for at in breaks] == [0.1, 0.0, 0.0, 0.1]
