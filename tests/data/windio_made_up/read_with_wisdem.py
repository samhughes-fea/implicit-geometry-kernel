"""Write what WISDEM reads from ``blade.yaml`` to ``wisdem.json``. Not run by the tests: it needs WISDEM.

    pip install wisdem==4.3.0
    python read_with_wisdem.py

WISDEM's own reader (``WindTurbineOntologyPython``) and blade component
(``WindTurbineOntologyOpenMDAO``) are run with the sampled span positions set to rows of the
file's tables, since the two codes differ between rows by design: WISDEM interpolates by PCHIP and
the kernel along straight lines. Two parts that do not touch the shape or the layers are switched
off, because the made-up file has no costs or polars worth reading: the material costs and the
three-dimensional correction of the polars.
"""

import json
import pathlib
import re
import tempfile

import numpy as np
import openmdao.api as om
import wisdem
import wisdem.glue_code.gc_WT_DataStruc as data
import yaml
from wisdem.glue_code.gc_LoadInputs import WindTurbineOntologyPython
from wisdem.glue_code.gc_WT_InitModel import assign_airfoil_values, assign_blade_values, assign_material_values

HERE = pathlib.Path(__file__).parent
ROWS = [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0]


def main():
    data.ComputeMaterialsProperties.compute = lambda *args, **kwargs: None
    data.Airfoil3DCorrection.compute = lambda *args, **kwargs: None
    s = np.array(ROWS)
    off = {"flag": False}
    modelling = {"General": {"verbosity": False},
                 "WISDEM": {"RotorSE": {"flag": True, "n_span": len(s), "n_xy": 600},
                            "DriveSE": off, "TowerSE": off, "BOS": off}}
    with tempfile.TemporaryDirectory() as folder:
        model, analysis = pathlib.Path(folder, "model.yaml"), pathlib.Path(folder, "analysis.yaml")
        model.write_text(yaml.safe_dump(modelling))
        analysis.write_text(yaml.safe_dump({"general": {"folder_output": folder, "fname_output": "x"}}))
        reader = WindTurbineOntologyPython(str(HERE / "blade.yaml"), str(model), str(analysis))
        turbine, options, wanted = reader.get_input_data()
    options["WISDEM"]["RotorSE"]["nd_span"] = s
    problem = om.Problem(
        model=data.WindTurbineOntologyOpenMDAO(modeling_options=options, opt_options=wanted), reports=False)
    problem.setup()
    blade = turbine["components"]["blade"]
    assign_material_values(problem, options, turbine["materials"])
    assign_blade_values(problem, options, wanted["design_variables"]["blade"], blade, False)
    assign_airfoil_values(problem, options, blade["outer_shape"]["airfoils"], turbine["airfoils"])
    problem["configuration.hub_height_user"] = 150.0
    given = "blade.opt_var."
    problem[given + "s_opt_chord"] = problem[given + "s_opt_twist"] = s
    problem[given + "chord_opt"] = problem["blade.outer_shape.chord"]
    problem[given + "twist_opt"] = np.deg2rad(problem["blade.outer_shape.twist"])
    for i in range(len(blade["structure"]["layers"])):
        problem[f"{given}s_opt_layer_{i}"] = s
        problem[f"{given}layer_{i}_opt"] = problem["blade.structure.layer_thickness"][i]
    problem.run_model()

    def table(name):
        return np.round(problem[name], 12).tolist()

    shape, inside = "blade.outer_shape.", "blade.structure."
    out = {"wisdem": wisdem.__version__, "span": ROWS,
           "chord_m": table(shape + "chord"), "twist_deg": table(shape + "twist"),
           "section_offset_y_m": table(shape + "section_offset_y"), "reference_axis_m": table("blade.ref_axis"),
           "layers": {layer["name"]: {"thickness_m": table(inside + "layer_thickness")[i],
                                      "start_nd_arc": table(inside + "layer_start_nd")[i],
                                      "end_nd_arc": table(inside + "layer_end_nd")[i]}
                      for i, layer in enumerate(blade["structure"]["layers"])}}
    (HERE / "wisdem.json").write_text(re.sub(r"(?<=[\d\[\],])\s+(?=[-\d\[\]])", " ", json.dumps(out, indent=1)) + "\n")


if __name__ == "__main__":
    main()
