"""
post_stage2_macro.py -- post-processing of the 2D macro runs of the regime-map stage 2: max fluid temperature rise, mixing-cup outlet rise, heat-balance fractions, Theta_b,
phi = dTb_out/Theta_b, mesh checks (M1 vs M2), and the 36-point table (6 media x 2 voltages x 3 flow
rates) obtained by sigma V^2 scaling of the constant-sigma anchors (the constant-sigma macro problem is
linear in sigma V^2). Pilot runs at Q = 300 uL/min (kod/case_10_thermal_pilot/runs/mac_*) are reused.
Validity: property correlations up to 60 C -> dTmax <= 35 K (25 C inlet) / 23 K (37 C inlet).
Output: blockA_results.json, blockB_results.json (if B runs exist)
"""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PIL = os.path.join(HERE, "..", "case_10_thermal_pilot")
sys.path.insert(0, PIL)
import post_case10 as pc  # noqa: E402
from params_case10 import W, H, RHO, CP, vrms  # noqa: E402


def run(path):
    d = os.path.dirname(path) if path.endswith(".json") else path
    p = json.load(open(os.path.join(d, "case_params.json")))
    um = p.get("U_mean", 0.625)
    pc.U_MEAN = um
    pc.RUNS = os.path.dirname(d)
    r, _ = pc.macro(os.path.basename(d))
    bal = pc.last_balance(os.path.join(d, "log.run"))
    theta_const = p["P_joule_per_m_depth"] / (RHO * CP * um * H)
    r.update(Q=p.get("Q_uL_min", 300.0), Le_mm=p.get("L_e", 13.5e-3) * 1e3, hBot=p["hBot"], level=p["level"],
             sigma=p["sigma"], Vpp=p["Vpp"], sigmaModel=p.get("sigmaModel", "constant"),
             Theta_b=theta_const, Theta_b_effective=bal["Joule"] / (RHO * CP * um * H * 1e-5),
             phi=r["dTb_out"] / theta_const, Pe=um * H / (0.6 / (RHO * CP)))
    for k in ("dTmax", "dTb_out"):
        r[k + "_per_sigmaV2"] = r[k] / (p["sigma"] * p["Vpp"] ** 2)
    return r


def main():
    res = {}
    for name, d in [("P_Q300_" + s + "_M1", os.path.join(PIL, "runs", f"mac_{s}_M1")) for s in ("low", "nom", "high")] + \
                   [("P_Q300_nom_M2", os.path.join(PIL, "runs", "mac_nom_M2"))] + \
                   [(os.path.basename(x), x) for x in sorted(glob.glob(os.path.join(HERE, "runs", "A_*")))]:
        res[name] = run(d)
    mesh = {}
    for q, a, b in ((100, "A_Q100_nom_M1", "A_Q100_nom_M2"), (600, "A_Q600_nom_M1", "A_Q600_nom_M2"),
                    (300, "P_Q300_nom_M1", "P_Q300_nom_M2")):
        if a in res and b in res:
            mesh[q] = {k: (res[a][k] - res[b][k]) / res[b][k] for k in ("dTmax", "dTb_out")}
    media = {"1.5e-4 (DI+Tween)": 1.5e-4, "0.015": 0.015, "0.04": 0.04, "0.14": 0.14, "0.4": 0.4, "1.54 (PBS)": 1.54}
    table = []
    for q in (100, 300, 600):
        for sc in ("low", "nom", "high"):
            key = f"A_Q{q}_{sc}_M1" if q != 300 else f"P_Q300_{sc}_M1"
            if key not in res:
                continue
            for mn, s in media.items():
                for v in (27.0, 48.0):
                    f = s * v ** 2
                    dTm, dTb = res[key]["dTmax_per_sigmaV2"] * f, res[key]["dTb_out_per_sigmaV2"] * f
                    th = res[key]["Theta_b"] / (res[key]["sigma"] * res[key]["Vpp"] ** 2) * f
                    table.append(dict(Q=q, scenario=sc, medium=mn, sigma=s, Vpp=v, Theta_b=th, dTmax=dTm, dTb_out=dTb,
                                      flag25=("uygulanamaz" if dTm > 35 else "gecerli"),
                                      flag37=("uygulanamaz" if dTm > 23 else "gecerli")))
    out = dict(runs=res, mesh=mesh, table=table)
    json.dump(out, open(os.path.join(HERE, "blockA_results.json"), "w"), indent=1)
    for k, r in res.items():
        print(f"{k:22s} Q={r['Q']:5.0f} Le={r['Le_mm']:5.1f} h={r['hBot']:8.2f} Th={r['Theta_b']:7.3f} "
              f"dTmax={r['dTmax']:7.3f} dTb={r['dTb_out']:7.3f} phi={r['phi']:.4f} adv={r['frac_advected']:.4f} "
              f"bot={r['frac_bottom']:.4f} res={r['balance_residual_rel']:.1e}")
    print("mesh", json.dumps(mesh))


if __name__ == "__main__":
    main()
