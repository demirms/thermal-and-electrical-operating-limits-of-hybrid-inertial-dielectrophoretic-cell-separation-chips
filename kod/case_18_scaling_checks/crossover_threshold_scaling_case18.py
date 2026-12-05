"""Crossover conductivity for heating thresholds other than 5 K: proper solution of r g(Theta_b*) Theta_b* = dT*
against the linear rescaling sigma_x(dT*) = sigma_x(5 K) * dT*/5 stated in the manuscript (external check
item H-6.1). Existing results only (no new run).

Inputs: kod/case_15_result_map/result_map_case15.json (r2D, gain points g(Theta_b) of the exponential and linear
conductivity runs, curves dT5K, sigma_cross_field_vs_dT5K), same construction as map_result_case15.py (C1):
g interpolated linearly in (Theta_b, ln g) through g(0) = 1, extrapolated with the last slope; Q = 600 uses the
Q = 300 gain (assumption of the paper).
sigma_x = Theta_b* rho c_p Q lambda / (J W L_e V_lim^2) is proportional to Theta_b*(dT*), so
  sigma_x(dT*) / sigma_x(5 K) = Theta_b*(dT*) / Theta_b*(5 K).
Output: crossover_threshold_scaling_case18.json
"""
import json
import os

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
RM = json.load(open(os.path.join(HERE, "..", "case_15_result_map", "result_map_case15.json")))
R2D = {int(k): v for k, v in RM["r2D"].items()}


def gain(theta, model, q):
    pts = RM["gain_points"][f"{model}_{q}"]   # Q = 600 has its own gain
    th = np.array([p[0] for p in pts]); lg = np.log([p[1] for p in pts])
    if theta <= th[-1]:
        return float(np.exp(np.interp(theta, th, lg)))
    s = (lg[-1] - lg[-2]) / (th[-1] - th[-2])
    return float(np.exp(lg[-1] + s * (theta - th[-1])))


def theta_for(target, q, model):
    return brentq(lambda t: R2D[q] * gain(t, model, q) * t - target, 1e-6, 200.0)


out = {"check_5K_vs_map": {}, "cases": {}}
for q in (100, 300, 600):
    out["check_5K_vs_map"][str(q)] = theta_for(5.0, q, "exp") / RM["curves"]["dT5K"][str(q)] - 1.0
    sx5 = RM["sigma_cross_field_vs_dT5K"][str(q)]
    for model in ("exp", "lin"):
        th5 = theta_for(5.0, q, model)
        rows = {}
        for dts in (2.5, 10.0):
            th = theta_for(dts, q, model)
            ratio = th / th5
            lin = dts / 5.0
            rows[f"{dts}K"] = dict(Theta_b_star=th, g=gain(th, model, q), ratio_exact=ratio, ratio_linear=lin,
                                   error_linear_pct=100.0 * (lin / ratio - 1.0),
                                   sigma_x_rms_exact=sx5["rms"] * ratio if model == "exp" else None,
                                   sigma_x_peak_exact=sx5["peak"] * ratio if model == "exp" else None,
                                   sigma_x_rms_linear=sx5["rms"] * lin, sigma_x_peak_linear=sx5["peak"] * lin)
        out["cases"][f"{q}_{model}"] = dict(Theta_b_star_5K=th5, g_5K=gain(th5, model, q), **rows)
json.dump(out, open(os.path.join(HERE, "crossover_threshold_scaling_case18.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
