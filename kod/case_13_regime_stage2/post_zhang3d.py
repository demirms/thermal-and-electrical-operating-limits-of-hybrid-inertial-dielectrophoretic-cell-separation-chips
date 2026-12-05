"""
post_zhang3d.py -- block C of the regime-map stage 2: 3D conjugate runs of the Zhang chip
(setup_zhang3d.py) against the 2D macro runs with the same load (sigma V^2), Q and heat-path scenario.
Quantities: max fluid temperature rise dTmax, outlet mixing-cup rise dTb_out = advected power /
(rho c_p Q/2) (half domain), heat-balance fractions; ratios dT_3D/dT_2D (rule G3:
< 0.8 -> the Q = 100 anchors are also run in 3D). Mesh check M1 vs M2 (lateral and depth x2).
Output: blockC_results.json
"""
import glob
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "case_12_regime_stage1"))
from compare_g1 import read_internal  # noqa: E402

A = json.load(open(os.path.join(HERE, "blockA_results.json")))["runs"]
twoD = {(300, "low"): A["P_Q300_low_M1"], (300, "nom"): A["P_Q300_nom_M1"], (300, "high"): A["P_Q300_high_M1"],
        (100, "low"): A["A_Q100_low_M1"], (100, "nom"): A["A_Q100_nom_M1"], (100, "high"): A["A_Q100_high_M1"]}
HSC = {61.27: "low", 63.53: "nom", 1236.0: "high"}


def balance(logp):
    l = [x for x in open(logp) if "balance [W]" in x][-1]
    v = list(map(float, re.findall(r"=\s*([-\d.eE+]+)", l)))
    return dict(zip(["Joule", "advected", "cond_inlet", "loss_bottom", "loss_top", "residual"], v))


res = {}
for d in sorted(glob.glob(os.path.join(HERE, "runs", "C_*"))):
    p = json.load(open(os.path.join(d, "case_params.json")))
    c = np.load(os.path.join(d, "cells.npy"))
    T = read_internal(os.path.join(d, "final", "T")) - p["T0"]
    fluid = (c[:, 7] == 1) & (c[:, 8] == 0)
    i = int(np.argmax(np.where(fluid, T, -1e9)))
    bal = balance(os.path.join(d, "log.run"))
    Q = p["Q_uL_min"] * 1e-9 / 60
    dTb = bal["advected"] / (1000.0 * 4184.0 * Q / 2)
    sc = HSC[p["hBot"]]
    ref = twoD[(int(p["Q_uL_min"]), sc)]
    f = p["sigma"] * p["Vpp"] ** 2
    t2max, t2b = ref["dTmax_per_sigmaV2"] * f, ref["dTb_out_per_sigmaV2"] * f
    glass_top = (c[:, 7] == 0) & np.isclose(c[:, 3], c[:, 3][c[:, 7] == 0].max())
    r = dict(config=p["config"], level=p["level"], cells=p["cells"], Q=p["Q_uL_min"], scenario=sc,
             Theta_b=p["Theta_b"], dTmax=float(T[i]), x_max_mm=float((c[i, 0] + c[i, 1]) / 2 * 1e3),
             dTb_out=dTb, phi=dTb / p["Theta_b"], frac_advected=bal["advected"] / bal["Joule"],
             frac_bottom=bal["loss_bottom"] / bal["Joule"], frac_top=bal["loss_top"] / bal["Joule"],
             balance_residual_rel=bal["residual"] / bal["Joule"], joule_W_half=bal["Joule"],
             joule_setup_W_half=p["P_full_W"] / 2,
             glass_top_dT_at_zmax=float(T[glass_top & np.isclose(c[:, 5], c[:, 5].max())].max()),
             dTmax_2D=t2max, dTb_2D=t2b, ratio_dTmax=float(T[i]) / t2max, ratio_dTb=dTb / t2b)
    res[os.path.basename(d)] = r
    print(f"{os.path.basename(d):24s} cells={r['cells']:7d} dTmax={r['dTmax']:6.3f} (2D {t2max:6.3f}, ratio {r['ratio_dTmax']:.3f}) "
          f"dTb={dTb:6.3f} (2D {t2b:6.3f}, ratio {r['ratio_dTb']:.3f}) adv={r['frac_advected']:.3f} "
          f"bot={r['frac_bottom']:.3f} top={r['frac_top']:.4f} res={r['balance_residual_rel']:.1e} "
          f"Tglass(zmax)={r['glass_top_dT_at_zmax']:.3f}")
mesh = None
if "C_a_nom_M1" in res and "C_a_nom_M2" in res:
    mesh = {k: (res["C_a_nom_M1"][k] - res["C_a_nom_M2"][k]) / res["C_a_nom_M2"][k] for k in ("dTmax", "dTb_out")}
print("mesh", mesh)
g3 = res.get("C_a_nom_M1", {}).get("ratio_dTmax")
print("G3 ratio (dTmax, a, nominal, M1):", g3, "-> 3D Q=100 runs" if g3 is not None and g3 < 0.8 else "")
json.dump(dict(runs=res, mesh=mesh, G3_ratio=g3), open(os.path.join(HERE, "blockC_results.json"), "w"), indent=1)
