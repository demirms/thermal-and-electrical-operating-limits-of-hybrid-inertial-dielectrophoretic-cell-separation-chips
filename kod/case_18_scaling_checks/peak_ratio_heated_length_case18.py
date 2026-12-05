"""Peak-to-bulk ratio r = dT_max / Theta_b of the existing 2D conjugate-section runs at Q = 300 uL/min for the heated
lengths 13.5 mm and 50 mm.
Existing results only: kod/case_13_regime_stage2/blockA_results.json (constant conductivity, nominal heat path).
Effect on the 50 mm crossover band of the manuscript, which holds r at its 13.5 mm value: sigma_x is proportional
to 1/r at fixed Theta_b*, so the band changes by r(13.5)/r(50) (g held fixed; g at 50 mm not computed).
Output: peak_ratio_heated_length_case18.json
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
A = json.load(open(os.path.join(HERE, "..", "case_13_regime_stage2", "blockA_results.json")))["runs"]
r = {k: A[k]["dTmax"] / A[k]["Theta_b"] for k in ("P_Q300_nom_M1", "A_Q300_Le50_nom_M1")}
out = dict(r_Le13p5=r["P_Q300_nom_M1"], r_Le50=r["A_Q300_Le50_nom_M1"],
           factor_sigma_x_50mm=r["P_Q300_nom_M1"] / r["A_Q300_Le50_nom_M1"])
json.dump(out, open(os.path.join(HERE, "peak_ratio_heated_length_case18.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
