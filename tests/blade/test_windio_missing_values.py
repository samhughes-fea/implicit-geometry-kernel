"""BG-306: a windIO file with a missing value is refused, naming the table and the row.

A gap in a thickness table used to give the wall a placeholder thickness beside it, with no
warning. The checks run on every table the reader takes, through each door that takes it.
"""

import copy
import pathlib

import pytest

yaml = pytest.importorskip("yaml")

from implicit_geometry_kernel.blade import blade_from_windio, layer_extents_from_windio  # noqa: E402
from implicit_geometry_kernel.blade.windio import transverse_members_from_windio  # noqa: E402
from implicit_geometry_kernel.blade.windio_blade import (  # noqa: E402
    read_windio_outer_shape,
    windio_gauges,
)
from implicit_geometry_kernel.blade.windio_layers import windio_layer_extents  # noqa: E402
from implicit_geometry_kernel.blade.windio_nd import web_position_table_from_windio_structure  # noqa: E402
from implicit_geometry_kernel.blade.windio_report import windio_import_report  # noqa: E402

FILE = pathlib.Path(__file__).parents[1] / "data" / "windio_made_up" / "blade.yaml"


@pytest.fixture(scope="module")
def made_up():
    return yaml.safe_load(FILE.read_text())


@pytest.fixture
def doc(made_up):
    return copy.deepcopy(made_up)


def _named(rows, name):
    return next(row for row in rows if row["name"] == name)


def _blade(doc):
    return doc["components"]["blade"]


def _inline(value=0.5):
    return {"grid": [0.0, 0.5, 1.0], "values": [value] * 3}


def _put(row, key, sub=None):
    """A sound table under ``key`` of ``row``, to take a value from."""
    row[key] = {sub: _inline()} if sub else _inline()
    return row[key][sub] if sub else row[key]


#: The table as a function of the blade, and how the error names it.
STRUCTURE = {
    "layer thickness": (lambda b: _named(b["structure"]["layers"], "skin_inner")["thickness"],
                        "layer 'skin_inner', thickness"),
    "layer arc": (lambda b: _put(_named(b["structure"]["layers"], "spar_cap_ss"), "start_nd_arc"),
                  "layer 'spar_cap_ss', start_nd_arc"),
    "anchor arc": (lambda b: _named(b["structure"]["anchors"], "spar_ss")["end_nd_arc"],
                   "anchor 'spar_ss', end_nd_arc"),
    "anchor width": (lambda b: _put(_named(b["structure"]["anchors"], "spar_ss"), "width"),
                     "anchor 'spar_ss', width"),
    "plane offset": (lambda b: _put(_named(b["structure"]["anchors"], "spar_ss"), "plane_intersection", "offset"),
                     "anchor 'spar_ss', plane_intersection offset"),
    "web arc": (lambda b: _put(b["structure"]["webs"][0], "end_nd_arc"), "end_nd_arc"),
    "a web's own anchor": (lambda b: b["structure"]["webs"][0]["anchors"][0]["start_nd_arc"], "anchor "),
}
SHAPE = {
    **{f"reference_axis {k}": (lambda b, k=k: b["reference_axis"][k], f"reference_axis {k}") for k in "xyz"},
    **{k: (lambda b, k=k: b["outer_shape"][k], k) for k in ("chord", "twist", "section_offset_y", "rthick")},
}


def _doors(doc, blade):
    structure, z_of_s = _blade(doc)["structure"], read_windio_outer_shape(doc).z_of_s
    return (lambda: blade_from_windio(doc), lambda: layer_extents_from_windio(doc, blade),
            lambda: windio_import_report(doc), lambda: windio_gauges(structure, z_of_s),
            lambda: windio_layer_extents(structure, blade, z_of_s))


@pytest.fixture(scope="module")
def blade(made_up):
    return blade_from_windio(copy.deepcopy(made_up))


@pytest.mark.parametrize("missing", [None, float("nan")], ids=["null", "nan"])
@pytest.mark.parametrize("case", STRUCTURE)
def test_a_gap_in_a_structure_table_is_refused_by_every_door(doc, blade, case, missing):
    table, name = STRUCTURE[case]
    block = table(_blade(doc))
    block["values"][1] = missing
    for door in _doors(doc, blade):
        with pytest.raises(ValueError, match="BG-306") as error:
            door()
        assert f"{name}" in str(error.value)
        assert f"no value in row 2 (grid {block['grid'][1]:g})" in str(error.value)


@pytest.mark.parametrize("case", SHAPE)
def test_a_gap_in_an_outer_shape_table_is_refused(doc, case):
    table, name = SHAPE[case]
    table(_blade(doc))["values"][1] = None
    for door in (read_windio_outer_shape, blade_from_windio):
        with pytest.raises(ValueError, match=f"{name}: no value in row 2"):
            door(doc)


def test_a_gap_in_the_aerofoils_is_refused(doc):
    broken = copy.deepcopy(doc)
    _blade(broken)["outer_shape"]["airfoils"][1]["spanwise_position"] = None
    with pytest.raises(ValueError, match="airfoils spanwise_position: no value in row 2"):
        read_windio_outer_shape(broken)
    foil = _blade(doc)["outer_shape"]["airfoils"][-1]["name"]
    _named(doc["airfoils"], foil)["coordinates"]["y"][4] = None
    with pytest.raises(ValueError, match=f"aerofoil '{foil}', coordinates y: no value in row 5"):
        read_windio_outer_shape(doc)


def test_every_gap_is_named_and_so_is_a_missing_position(doc):
    layers = _blade(doc)["structure"]["layers"]
    _named(layers, "skin_inner")["thickness"]["values"][0] = None
    _named(layers, "spar_cap_ss")["thickness"]["grid"][1] = None
    with pytest.raises(ValueError) as error:
        blade_from_windio(doc)
    assert "layer 'skin_inner', thickness: no value in row 1" in str(error.value)
    assert "layer 'spar_cap_ss', thickness: no grid position in row 2" in str(error.value)


def test_a_reader_of_one_part_of_the_structure_refuses_the_gap_it_meets():
    """These take a bare ``structure`` and read only some of its tables."""
    gap = {"grid": [0.0, 0.5, 1.0], "values": [0.3, None, 0.3]}
    web = {"name": "w", "start_nd_arc": gap, "end_nd_arc": _inline(0.7)}
    with pytest.raises(ValueError, match=r"no value in row 2 \(grid 0.5\)"):
        web_position_table_from_windio_structure({"webs": [web]})
    with pytest.raises(ValueError, match=r"no value in row 2 \(grid 0.5\)"):
        transverse_members_from_windio({"ribs": [{"name": "r", "nd_span": 0.5, "thickness_table": gap}]})


def test_a_table_the_reader_does_not_take_may_have_gaps_and_a_table_may_be_empty(doc):
    layers = _blade(doc)["structure"]["layers"]
    _named(layers, "skin_inner")["fiber_orientation"] = {"grid": [0.0, 1.0], "values": [None, 0.0]}
    layers.append({"name": "none", "thickness": {"grid": [], "values": []}})
    gauges = windio_gauges(_blade(doc)["structure"], read_windio_outer_shape(doc).z_of_s, skin_id=["skin_inner"])
    assert float(gauges["skin_thickness"](0.0)) > 0.0
