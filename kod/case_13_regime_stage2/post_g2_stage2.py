"""
post_g2_stage2.py -- G2 test repeated with the rebuilt solver: outlet temperature rise of the sigma(T) runs of electroThermalCHTFoam_v2
against the closed-form adiabatic solutions (criterion 1 %).

Outlet rise from the advected power of the last iteration in log.run divided by rho c_p U H dz, and from the
last-column cell values of final/T (+ half-cell extrapolation). Writes g2_results.json.
"""
import json
import math
import os
import re

import numpy as np

import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "case_12_regime_stage1"))
from compare_g1 import read_internal  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
res = {}
for model in ("exponential", "linear"):
    d = os.path.join(HERE, "runs", f"g2_{model}")
    p = json.load(open(os.path.join(d, "case_params.json")))
    a, th = p["alpha"], p["Theta_b"]
    exact = -math.log(1 - a * th) / a if model == "exponential" else (math.exp(a * th) - 1) / a
    log = open(os.path.join(d, "log.run")).read()
    adv = float(re.findall(r"advected out-in = ([0-9.eE+-]+)", log)[-1])
    jou = float(re.findall(r"Joule = ([0-9.eE+-]+)", log)[-1])
    cap = 1000.0 * 4184.0 * p["U"] * p["H"] * 1e-5
    T = read_internal(os.path.join(d, "final", "T")).reshape(p["ny"], p["nx"]) - p["T0"]
    dx = p["L"] / p["nx"]
    t_last = T[:, -1].mean() + 0.5 * (T[:, -1].mean() - T[:, -2].mean())
    q0 = p["q0"]
    # exact Joule power: int q0 f(T(x)) dx dy dz = cap * T_out (all heat advected)
    res[model] = dict(exact_K=exact, from_advected_K=adv / cap, from_cells_K=float(t_last),
                      err_advected=adv / cap / exact - 1, err_cells=float(t_last) / exact - 1,
                      joule_W=jou, joule_exact_W=cap * exact, const_sigma_K=th,
                      depth_variation_K=float(np.ptp(T[:, -1])), pass_1pct=abs(adv / cap / exact - 1) <= 0.01)
    print(model, res[model])
json.dump(res, open(os.path.join(HERE, "g2_results_stage2.json"), "w"), indent=1)
