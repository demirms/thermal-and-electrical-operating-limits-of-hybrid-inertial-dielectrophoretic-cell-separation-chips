"""Symbolic check of the adiabatic 1D outlet rise with temperature-dependent conductivity for the two conductivity laws of the manuscript (Eq. (3): exponential; linear as second option), and the
adiabatic gain compared with the simulated peak gain g on the 5 K line (result_map_case15.json).
Model: rho c_p Q dT/dx = q' sigma0 f(T) (fixed field), Theta_b(x) = q' sigma0 x/(rho c_p Q); T(0) = 0.
Output: adiabatic_closed_form_check_case18.json
"""
import json
import math
import os

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
a, th, T = sp.symbols("alpha Theta T", positive=True)
res = {}
for name, f, cand in (("exponential", sp.exp(a * T), -sp.log(1 - a * th) / a),
                      ("linear", 1 + a * T, (sp.exp(a * th) - 1) / a)):
    # separation of variables: int_0^T dT'/f(T') = Theta
    lhs = sp.integrate(1 / f.subs(T, sp.Symbol("s", positive=True)), (sp.Symbol("s", positive=True), 0, T))
    resid = sp.simplify(lhs.subs(T, cand) - th)
    res[name] = dict(closed_form=str(cand), residual_simplified=str(resid), identical=bool(resid == 0))
RM = json.load(open(os.path.join(HERE, "..", "case_15_result_map", "result_map_case15.json")))
gains = {}
for q in ("100", "300"):
    thb = RM["curves"]["dT5K"][q]
    g_ad = (-math.log(1 - 0.02 * thb) / 0.02) / thb
    gp = 5.0 / (RM["r2D"][q] * thb)
    gains[q] = dict(Theta_b_5K=thb, g_adiabatic_exp=g_ad, g_peak_map=gp, ratio_of_excess=(gp - 1) / (g_ad - 1))
res["gain_on_5K_line"] = gains
json.dump(res, open(os.path.join(HERE, "adiabatic_closed_form_check_case18.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
