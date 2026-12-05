"""check_closure_values.py -- small checks for the closure checks of the manuscript values (no new simulation).

1. Fluid properties used by the solvers and post-processing (water: rho 1000 kg/m3, c_p 4184 J/(kg K),
   k 0.6 W/(m K); params_case10.py, crossover_band.py) against Seki & Tada (2024), Table 3 (20 C, 1 atm:
   k 0.603, rho 997, c_p 4190). Prints the relative deviations.
2. Share of the Joule power leaving through the PDMS lid (frac_top) in the nominal conjugate run at
   300 uL/min, 0.04 S/m, 27 Vpp (case_10_thermal_pilot/results_case10.json, mac_nom_M1).
3. Effective lid coefficient h_top for k_PDMS = 0.15 (used) and 0.2-0.27 W/(m K) (range compiled by
   Lima 2025, Fluids 10, 41, Table 1), lid 5 mm, h_P = 10.576 W/(m2 K).
4. Electrothermal-to-DEP 0.1 line of 13 um particles: map value (ratio rounded to 0.015 in
   case_11_regime_plan) against the unit-cell ratio 0.0151 (blockD_results.json, D_P2_48_full).
Output: check_closure_values.json
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")

out = {}
ours = dict(rho=1000.0, cp=4184.0, k=0.6)
seki = dict(rho=997.0, cp=4190.0, k=0.603)
out["water_rel_dev_vs_seki"] = {q: ours[q] / seki[q] - 1.0 for q in ours}
out["water_max_abs_rel_dev"] = max(abs(v) for v in out["water_rel_dev_vs_seki"].values())

r10 = json.load(open(os.path.join(K, "case_10_thermal_pilot", "results_case10.json")))
m = r10["macro"]["mac_nom_M1"]
out["lid_share_nominal_300"] = m["frac_top"]
out["glass_share_nominal_300"] = m["frac_bottom"]

hP, t = 10.576, 5.0e-3
out["h_top"] = {f"{kp:g}": 1.0 / (t / kp + 1.0 / hP) for kp in (0.15, 0.2, 0.27)}

rm = json.load(open(os.path.join(K, "case_15_result_map", "result_map_case15.json")))
bd = json.load(open(os.path.join(K, "case_14_regime_stage2b", "blockD_results.json")))
ratio13 = bd["runs"]["D_P2_48_full"]["uy16_over_uDEP_13um"]
out["ratio13_P2_48"] = ratio13
out["line13_map"] = rm["curves"]["ACET01_13um"]
out["line13_with_ratio"] = {q: v * 0.015 / ratio13 for q, v in rm["curves"]["ACET01_13um"].items()}
out["line13_rel_change"] = 0.015 / ratio13 - 1.0

json.dump(out, open(os.path.join(HERE, "check_closure_values.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
