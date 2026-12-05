"""
j11_map.py -- the threshold lines of the result map (construction C1/C5 of
kod/case_15_result_map/map_result_case15.py, reproduced line by line) for a given set of sigma(T) gain points,
so that the effect of the new runs on Table III can be computed without changing the map script.

  Delta T_max(Theta_b, Q) = r2D(Q) * f3d * g(Theta_b, Q) * Theta_b, r2D from blockA_results.json (as the map);
  g interpolated linearly in (Theta_b, ln g) through g(0) = 1 and the sigma(T) points at the same Q; beyond the last
  point extrapolated with the last slope (as the map). 'q600_own' = False reproduces the map (Q = 600 uses Q = 300).
New gain points (v3, PDMS cap): g = dTmax(sigma(T) run) / (dTmax_const of the v3 constant-sigma anchor at the same Q
scaled by sigma V^2) -- the constant-sigma problem is linear in sigma V^2.
"""
import json
import os

import numpy as np
from scipy.optimize import brentq

from j11_common import K, rd, run

PLAN = json.load(open(os.path.join(K, "case_11_regime_plan", "plan_regime_case11.json")))
A = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockA_results.json")))["runs"]
B = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockB_results.json")))["runs"]
QS = (100, 300, 600)
R2D = {q: A[f"A_Q{q}_nom_M1" if q != 300 else "P_Q300_nom_M1"]["dTmax"] /
       A[f"A_Q{q}_nom_M1" if q != 300 else "P_Q300_nom_M1"]["Theta_b"] for q in QS}
BAND3D = {100: (0.675, 0.982), 300: (0.85, 1.01)}
ANCHOR_V3 = {100: "v_Q100_nom_const_fix", 300: "v_Q300_nom_const_fix", 600: "v_Q600_nom_const_fix"}


def old_points():
    pts = {(m, q): [] for m in ("exp", "lin") for q in (100, 300)}
    for k, v in B.items():
        if k.endswith("_M2"):
            continue
        m = "exp" if v["sigmaModel"] == "exponential" else "lin"
        pts[(m, int(v["Q"]))].append((v["Theta_b"], v["dTmax"] / v["dTmax_const"], k, "v2"))
    return pts


def new_point(name):
    r = run(rd(name))
    a = run(rd(ANCHOR_V3[int(round(r["Q"]))]))
    f = r["sigma"] * r["Vpp"] ** 2
    const = a["dTmax_per_sigmaV2"] * f
    th = a["Theta_b"] / (a["sigma"] * a["Vpp"] ** 2) * f
    m = "exp" if r["sigmaModel"] == "exponential" else "lin"
    return m, int(round(r["Q"])), dict(name=name, Theta_b=th, g=r["dTmax"] / const, dTmax=r["dTmax"], dTmax_const=const,
                                       dTb_out=r["dTb_out"], g_out=r["dTb_out"] / (a["dTb_out_per_sigmaV2"] * f),
                                       residual_rel=r["balance_residual_rel"], sigma=r["sigma"], Vpp=r["Vpp"])


class Map:
    def __init__(self, pts, q600_own):
        self.pts = {}
        for key, lst in pts.items():
            self.pts[key] = sorted([(0.0, 1.0)] + [(p[0], p[1]) for p in lst])
        self.q600_own = q600_own

    def gain(self, theta, model, q):
        qq = q if (q != 600 or self.q600_own) else 300
        pts = self.pts[(model, qq)]
        th = np.array([p[0] for p in pts])
        lg = np.log([p[1] for p in pts])
        if theta <= th[-1]:
            return float(np.exp(np.interp(theta, th, lg)))
        s = (lg[-1] - lg[-2]) / (th[-1] - th[-2])
        return float(np.exp(lg[-1] + s * (theta - th[-1])))

    def dTmax(self, theta, q, model="exp", f3d=1.0):
        return R2D[q] * f3d * self.gain(theta, model, q) * theta

    def theta_for(self, target, q, model="exp", f3d=1.0):
        return brentq(lambda t: self.dTmax(t, q, model, f3d) - target, 1e-6, 200.0)

    def last_point(self, model, q):
        qq = q if (q != 600 or self.q600_own) else 300
        return self.pts[(model, qq)][-1][0]

    def table(self):
        thr = PLAN["thresholds"]
        rows = {}
        for q in QS:
            r = {}
            r["dT5K_exp"] = self.theta_for(5.0, q)
            r["CEM43_1min_in37"] = self.theta_for(thr[f"Q{q}"]["dT_CEM1min_inlet37"], q)
            r["CEM43_1min_in25"] = self.theta_for(thr[f"Q{q}"]["dT_CEM1min_inlet25"], q)
            for model in ("exp", "lin"):
                for inlet, lim in ((25, 35.0), (37, 23.0)):
                    th = self.theta_for(lim, q, model)
                    r[f"valid_in{inlet}_{model}"] = th
                    r[f"valid_in{inlet}_{model}_extrapolated"] = bool(th > self.last_point(model, q))
            r["CEM43_1min_in25_extrapolated"] = bool(r["CEM43_1min_in25"] > self.last_point("exp", q))
            r["g_on_5K_line"] = self.gain(r["dT5K_exp"], "exp", q)
            if q in BAND3D:
                r["dT5K_3Dbar"] = [self.theta_for(5.0, q, f3d=BAND3D[q][1]), self.theta_for(5.0, q, f3d=BAND3D[q][0])]
            rows[str(q)] = r
        return rows

    def grid_flags(self):
        out = []
        for p in PLAN["zhang_points"]:
            q, th = int(p["Q_uLmin"]), p["Theta_b_K"]
            if th < 60:
                de, dl = self.dTmax(th, q, "exp"), self.dTmax(th, q, "lin")
            else:
                de = dl = R2D[q] * th
            dmax = max(de, dl)
            out.append(dict(sigma=p["sigma"], Vpp=p["Vpp"], Q=q, Theta_b=th, dTmax_exp=de, dTmax_lin=dl,
                            flag="valid_both" if dmax <= 23 else ("valid_25_only" if dmax <= 35 else "not_applicable")))
        return out
