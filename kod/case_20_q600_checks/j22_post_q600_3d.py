"""
j22_post_q600_3d.py -- Q = 600 uL/min 3D runs of the Zhang chip (same set as the
100 and 300 uL/min sets): single channel (a) 6 and 25 mm glass half width (nominal heat path), (b) side-by-side
legs, (a) low / high heat path. Same definitions as kod/case_14_regime_stage2b/post_stage2b_3d.py (one());
2D anchors A_Q600_{low,nom,high}_M1 of blockA_results.json (scaled by sigma V^2).
Output: j22_q600_3d.json
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
S2B = os.path.join(HERE, "..", "case_14_regime_stage2b")
sys.path.insert(0, S2B)
import post_stage2b_3d as P  # noqa: E402

A = json.load(open(os.path.join(HERE, "..", "case_13_regime_stage2", "blockA_results.json")))["runs"]
P.REF2D = {"low": A["A_Q600_low_M1"], "nom": A["A_Q600_nom_M1"], "high": A["A_Q600_high_M1"]}

names = ["C_a_low_Q600_M1", "C_a_nom_Q600_M1", "C_a_high_Q600_M1", "C_b_nom_Q600_M1", "C_a25_nom_Q600_M1"]
res = {n: P.one(os.path.join(HERE, "runs", n)) for n in names}
for k, r in res.items():
    r["Q_check"] = json.load(open(os.path.join(HERE, "runs", k, "case_params.json")))["Q_check"]
    print(f"{k:22s} zhalf={r['zhalf_mm']:5.1f} dTmax={r['dTmax']:7.3f} r={r['ratio_dTmax']:.4f} dTb={r['dTb_out']:7.3f} "
          f"r={r['ratio_dTb']:.4f} phi={r['phi']:.4f} adv={r['frac_advected']:.4f} bot={r['frac_bottom']:.4f} "
          f"top={r['frac_top']:.5f} res={r['balance_residual_rel']:.1e} Qchk={r['Q_check']}")
nom = [res["C_a_nom_Q600_M1"], res["C_a25_nom_Q600_M1"], res["C_b_nom_Q600_M1"]]
band = dict(
    nominal_ratio_dTmax=[min(r["ratio_dTmax"] for r in nom), max(r["ratio_dTmax"] for r in nom)],
    nominal_ratio_dTb=[min(r["ratio_dTb"] for r in nom), max(r["ratio_dTb"] for r in nom)],
    all_scenarios_ratio_dTmax=[min(r["ratio_dTmax"] for r in res.values()), max(r["ratio_dTmax"] for r in res.values())],
    all_scenarios_ratio_dTb=[min(r["ratio_dTb"] for r in res.values()), max(r["ratio_dTb"] for r in res.values())])
w6, w25 = res["C_a_nom_Q600_M1"], res["C_a25_nom_Q600_M1"]
width = {k: dict(d6_25=(w25[k] - w6[k]) / w6[k]) for k in ("dTmax", "dTb_out")}
print("band", band)
print("width", width)
json.dump(dict(runs=res, band_Q600=band, width_sensitivity=width), open(os.path.join(HERE, "j22_q600_3d.json"), "w"), indent=1)
