"""
post_stage2_sigmaT.py -- block B of the regime-map stage 2: 2D macro runs with the sigma(T)
feedback of the Joule source (exponential / linear, alpha = 0.02 1/K) against the constant-sigma anchors of
block A scaled by sigma V^2 (same Q, nominal heat path), and against the adiabatic closed forms
    exponential: -ln(1 - a Th)/a,  linear: (exp(a Th) - 1)/a   (Th = phi * Theta_b of the constant run).
Validity: dTmax <= 35 K (25 C inlet) / 23 K (37 C inlet). Mesh check M1 vs M2 at the strongest point.
Output: blockB_results.json
"""
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from post_stage2_macro import run  # noqa: E402

A = json.load(open(os.path.join(HERE, "blockA_results.json")))["runs"]
anchor = {100: A["A_Q100_nom_M1"], 300: A["P_Q300_nom_M1"], 600: A["A_Q600_nom_M1"]}
res = {}
for d in sorted(glob.glob(os.path.join(HERE, "runs", "B_*"))):
    r = run(d)
    a = anchor[int(round(r["Q"]))]
    f = r["sigma"] * r["Vpp"] ** 2
    c_max, c_b = a["dTmax_per_sigmaV2"] * f, a["dTb_out_per_sigmaV2"] * f
    th = a["phi"] * a["Theta_b"] / (a["sigma"] * a["Vpp"] ** 2) * f
    al = 0.02
    closed = (-math.log(1 - al * th) / al if al * th < 1 else float("inf")) if r["sigmaModel"] == "exponential" \
        else (math.exp(al * th) - 1) / al
    r.update(dTmax_const=c_max, dTb_const=c_b, gain_dTmax=r["dTmax"] / c_max - 1, gain_dTb=r["dTb_out"] / c_b - 1,
             closed_adiabatic_dTb=closed, gain_closed=closed / th - 1, Theta_b_const=th / a["phi"],
             flag25="uygulanamaz" if r["dTmax"] > 35 else "gecerli",
             flag37="uygulanamaz" if r["dTmax"] > 23 else "gecerli",
             joule_gain=r["Theta_b_effective"] / r["Theta_b"] - 1)
    res[os.path.basename(d)] = r
    print(f"{os.path.basename(d):28s} Th={th / a['phi']:6.2f} const dTmax={c_max:6.2f} -> {r['dTmax']:6.2f} "
          f"(+{100 * r['gain_dTmax']:5.1f} %), dTb {c_b:6.2f} -> {r['dTb_out']:6.2f} (+{100 * r['gain_dTb']:5.1f} %), "
          f"closed +{100 * r['gain_closed']:5.1f} %, Joule +{100 * r['joule_gain']:5.1f} %  {r['flag25']}/{r['flag37']}")
m1, m2 = res.get("B_Q100_s0.015_V48_exp"), res.get("B_Q100_s0.015_V48_exp_M2")
mesh = {k: (m1[k] - m2[k]) / m2[k] for k in ("dTmax", "dTb_out")} if m1 and m2 else None
print("mesh", mesh)
json.dump(dict(runs=res, mesh=mesh), open(os.path.join(HERE, "blockB_results.json"), "w"), indent=1)
