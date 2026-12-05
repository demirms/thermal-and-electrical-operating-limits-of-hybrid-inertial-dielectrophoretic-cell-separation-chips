"""
j11_ambient_offset.py -- inlet 37 C with ambient 25 C. In the model the ambient
equals the inlet temperature (Tamb = T0). With constant sigma and constant outer coefficients the conjugate problem
is linear in T, so the field with an ambient offset is the Joule field plus the field of a run with the Joule
source off and Tamb - T0 = -12 K (superposition; with sigma(T) the coupling of the two parts is of second order,
through sigma(T) acting on the offset field).
Outputs per Q (100, 300, 600) and heat path (nominal, high): temperature shift (K) at the location of the Joule
peak and of the outlet mixing-cup temperature, maximum of the combined field; effect of the peak shift on the
37 C-inlet lines of Table III (5 K, dose, validity) in Theta_b (map construction with all gain points:
Theta_b solving r g Theta_b = target - shift).
Superposition check: Joule on + offset (one run) = Joule run + offset run, relative < 1e-6 (Q = 300, 100 nominal).
Output: j11_ambient_offset.json, kod/params/j11_ambient_offset.json
"""
import json
import os

import numpy as np

from j11_common import HERE, OLD, rd, run, field_T, write_params, pc, T0
from j11_map import Map, PLAN
from j11_q600_sigmaT import build

DT_AMB = -12.0
JOULE = {("100", "nom"): rd("v_Q100_nom_const_fix"), ("300", "nom"): rd("v_Q300_nom_const_fix"),
         ("600", "nom"): rd("v_Q600_nom_const_fix"), ("300", "high"): rd("v_Q300_high_const_fix"),
         ("100", "high"): os.path.join(OLD["A"], "A_Q100_high_M1"), ("600", "high"): os.path.join(OLD["A"], "A_Q600_high_M1")}


def shift(q, path):
    d_off = rd(f"amb_Q{q}_{path}_off12")
    d_on = JOULE[(q, path)]
    c = np.load(os.path.join(d_off, "cells.npy"))
    Toff, Ton = field_T(d_off) - T0, field_T(d_on) - T0
    fluid = c[:, 4] == 1
    i = int(np.argmax(np.where(fluid, Ton, -1e9)))
    # outlet mixing-cup shift (same weighting as post_case10.macro: plane Poiseuille u, last cell column)
    xc, yc = 0.5 * (c[:, 0] + c[:, 1]), 0.5 * (c[:, 2] + c[:, 3])
    eta = (yc - pc.T_GLASS) / pc.H
    u = np.where(fluid, eta * (1 - eta), 0.0)
    xr = np.round(xc, 12)
    s_out = fluid & (xr == xr[fluid].max())
    dy = c[:, 3] - c[:, 2]
    b_off = float(np.sum(u[s_out] * Toff[s_out] * dy[s_out]) / np.sum(u[s_out] * dy[s_out]))
    r_on = run(d_on)
    comb = Ton + Toff
    return dict(shift_at_peak=float(Toff[i]), shift_outlet=b_off, peak_x_mm=float(0.5 * (c[i, 0] + c[i, 1]) * 1e3),
                dTmax_joule=r_on["dTmax"], dTmax_combined=float(comb[fluid].max()), shift_min_fluid=float(Toff[fluid].min()),
                shift_max_fluid=float(Toff[fluid].max()), Theta_b_joule=r_on["Theta_b"])


if __name__ == "__main__":
    _, aug, _ = build()
    m = Map(aug, q600_own=True)
    thr = PLAN["thresholds"]
    out = dict(dT_amb=DT_AMB, shifts={}, lines_in37={}, superposition={})
    for q in ("100", "300", "600"):
        for path in ("nom", "high"):
            out["shifts"][f"{q}_{path}"] = shift(q, path)
        s = out["shifts"][f"{q}_nom"]["shift_at_peak"]
        tg = {"dT5K": 5.0, "CEM43_1min_in37": thr[f"Q{q}"]["dT_CEM1min_inlet37"], "valid_in37_exp": 23.0}
        row = {}
        for k, t in tg.items():
            a, b = m.theta_for(t, int(q)), m.theta_for(t - s, int(q))
            row[k] = dict(Theta_b_amb_eq_inlet=a, Theta_b_amb_25C=b, shift_K=b - a)
        a, b = m.theta_for(23.0, int(q), "lin"), m.theta_for(23.0 - s, int(q), "lin")
        row["valid_in37_lin"] = dict(Theta_b_amb_eq_inlet=a, Theta_b_amb_25C=b, shift_K=b - a)
        out["lines_in37"][q] = row
    for q in ("300", "100"):
        d_sup, d_on, d_off = rd(f"sup_Q{q}_nom_const_off12"), rd(f"v_Q{q}_nom_const_fix"), rd(f"amb_Q{q}_nom_off12")
        Ts, Ton, Toff = field_T(d_sup) - T0, field_T(d_on) - T0, field_T(d_off) - T0
        out["superposition"][q] = dict(max_rel=float(np.max(np.abs(Ts - Ton - Toff)) / np.max(np.abs(Ts))),
                                       dTmax_sup_run=run(d_sup)["dTmax"])
    out["superposition_ok"] = all(v["max_rel"] < 1e-6 for v in out["superposition"].values())
    json.dump(out, open(os.path.join(HERE, "j11_ambient_offset.json"), "w"), indent=1)
    write_params("j11_ambient_offset", dict(dT_amb=DT_AMB, Q=[100, 300, 600], paths=["nom", "high"], sigma_off=0.0,
                                            solver="electroThermalCHTFoam_v3", cap="fix"))
    for k, v in out["shifts"].items():
        print(k, {a: round(b, 4) for a, b in v.items()})
    for q, r in out["lines_in37"].items():
        print(q, {k: (round(v["Theta_b_amb_eq_inlet"], 3), round(v["Theta_b_amb_25C"], 3)) for k, v in r.items()})
    print("superposition", out["superposition"], out["superposition_ok"])
