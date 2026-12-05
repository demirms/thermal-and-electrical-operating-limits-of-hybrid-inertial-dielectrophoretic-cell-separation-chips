"""Parameter records of Tables I-III of the paper (no computation; the values are read from the research outputs
named below and written to kod/params/Table_N.json together with their sources).
Table I  : device, media, properties, omega*tau (kod/sympy_check/omega_tau_table.py; case_11 plan JSON)
Table II : mesh dependence and energy balance (case_10, case_13, case_14 results JSON)
Table III: thresholds of the regime map (kod/case_15_result_map/result_map_case15.json)"""
import os
import json
from _common import kaydet, KOD

R = json.load(open(os.path.join(KOD, "case_15_result_map", "result_map_case15.json")))
C = R["curves"]
qs = ("100", "300", "600")
t3 = {k: [C[k][q] for q in qs] for k in ("dT5K", "CEM43_1min_in37", "CEM43_1min_in25", "ACET01_5um",
                                         "ACET01_5um_muMult", "ACET01_13um") if k in C}
kaydet("Table I", parametreler={"W_um": 200, "H_um": 40, "electrode_um": [20, 20], "L_e_mm": [13.5, 50],
                                "Q_uLmin": [100, 300, 600], "glass_mm": 1, "k_glass": 1.05, "PDMS_mm": 5,
                                "k_PDMS": 0.15, "h_P": 7.82, "alpha_sigma": 0.02, "alpha_eps": -0.004, "J": 0.4979,
                                "E_lim_kV_cm": 2.0, "f_Hz": 1e6},
       alan="sources: kod/case_11_regime_plan/plan_regime_case11.json; kod/sympy_check/omega_tau_table.py")
kaydet("Table II", parametreler={"sources": ["kod/case_13_regime_stage2/blockA_results.json",
                                             "kod/case_14_regime_stage2b/stage2b_3d_results.json",
                                             "kod/case_14_regime_stage2b/blockD_M2.json",
                                             "kod/case_03_acet_wedge/acet_wedge_summary.csv"]},
       alan="mesh pairs M1/M2 of the conjugate section, three-dimensional section and unit cell")
kaydet("Table III", parametreler={"thresholds_K": t3, "Pe": [R["Pe"][q] for q in qs]},
       alan="Q = 600 uL/min column: conductivity gain of Q = 300, not checked")
print("ok", t3)
