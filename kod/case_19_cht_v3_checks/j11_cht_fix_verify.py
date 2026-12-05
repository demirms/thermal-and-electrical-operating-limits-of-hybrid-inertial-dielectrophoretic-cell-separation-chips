"""
j11_cht_fix_verify.py -- effect of modelling the 10 um solid cap under the lid as PDMS
(electroThermalCHTFoam_v3, kCap = 0.15 W/(m K)) instead of glass (k = 1.05, versions 1 and 2) in the 2D conjugate
section of the Zhang et al. (2018) chip.

Checks
  (1) identity: v3 with the cap switch off against the recorded v2 runs (A_Q100_nom_M1, B_Q300_s0.04_V48_exp):
      whole temperature field and dTmax / dTb_out, relative < 1e-10;
  (2) series resistance at the outer top face: h (T_w - T_amb) = (T_P - T_amb)/(1/h + delta/k_cap), relative < 1e-6;
  (3) energy residual of every run (solver balance, relative to the Joule power);
  (4) verification table old (recorded v1/v2 runs, glass cap) vs new (v3, PDMS cap): dTmax, outlet mixing-cup rise,
      fraction of the Joule power lost through the top path; decision rule |rel. diff| <= 5e-4 for all -> recorded
      outputs kept.
Inputs: runs/id_*, runs/v_* (j11_run.sh), recorded runs in case_10_thermal_pilot/runs, case_13_regime_stage2/runs.
Output: j11_cht_fix_verify.json, kod/params/j11_cht_fix_verify.json
"""
import json
import os

import numpy as np

from j11_common import HERE, OLD, rd, run, field_T, top_series_check, write_params, T0

PAIRS = [  # new (v3, PDMS cap)            old (recorded, glass cap)
    ("v_Q100_nom_const_fix", os.path.join(OLD["A"], "A_Q100_nom_M1"), "Q=100, 0.04 S/m, 27 Vpp, nominal, const"),
    ("v_Q300_nom_const_fix", os.path.join(OLD["P"], "mac_nom_M1"), "Q=300, 0.04 S/m, 27 Vpp, nominal, const"),
    ("v_Q600_nom_const_fix", os.path.join(OLD["A"], "A_Q600_nom_M1"), "Q=600, 0.04 S/m, 27 Vpp, nominal, const"),
    ("v_Q300_high_const_fix", os.path.join(OLD["P"], "mac_high_M1"), "Q=300, 0.04 S/m, 27 Vpp, high path, const"),
    ("v_Q300_s0.04_V48_exp_fix", os.path.join(OLD["A"], "B_Q300_s0.04_V48_exp"),
     "Q=300, 0.04 S/m, 48 Vpp, nominal, exponential sigma(T)"),
    ("v_Q300_nom_const_fixfull", os.path.join(OLD["P"], "mac_nom_M1"),
     "Q=300 nominal const, PDMS cap without subtracting the cap from the 5 mm lid (sensitivity)"),
]
IDENT = [("id_Q100_nom_const_off", os.path.join(OLD["A"], "A_Q100_nom_M1")),
         ("id_Q300_s0.04_V48_exp_off", os.path.join(OLD["A"], "B_Q300_s0.04_V48_exp"))]
KEYS = ("dTmax", "dTb_out", "frac_top", "frac_bottom", "frac_advected")

out = dict(identity={}, verify={}, series={})
for new, old in IDENT:
    a, b = run(rd(new)), run(old)
    Ta, Tb = field_T(rd(new)), field_T(old)
    out["identity"][new] = dict(old=os.path.relpath(old, HERE).replace("\\", "/"),
                                max_rel_field=float(np.max(np.abs(Ta - Tb)) / np.max(np.abs(Tb - T0))),
                                **{f"rel_{k}": abs(a[k] - b[k]) / abs(b[k]) for k in ("dTmax", "dTb_out")})
for new, old, lab in PAIRS:
    a, b = run(rd(new)), run(old)
    row = dict(case=lab, old=os.path.relpath(old, HERE).replace("\\", "/"))
    for k in KEYS:
        row[k + "_old"], row[k + "_new"] = b[k], a[k]
    for k in ("dTmax", "dTb_out"):
        row["rel_" + k] = (a[k] - b[k]) / b[k]
    row["residual_rel_new"], row["residual_rel_old"] = a["balance_residual_rel"], b["balance_residual_rel"]
    out["verify"][new] = row
    out["series"][new] = top_series_check(rd(new))
for new, _ in IDENT:
    out["series"][new] = top_series_check(rd(new))

vmax = max(max(abs(r["rel_dTmax"]), abs(r["rel_dTb_out"])) for k, r in out["verify"].items() if not k.endswith("fixfull"))
out["criteria"] = dict(
    identity_ok=all(max(v["max_rel_field"], v["rel_dTmax"], v["rel_dTb_out"]) < 1e-10 for v in out["identity"].values()),
    series_ok=all(v["max_rel_face"] < 1e-6 for v in out["series"].values()),
    residual_max=max(abs(r["residual_rel_new"]) for r in out["verify"].values()),
    max_abs_rel_change=vmax, threshold=5e-4, decision="keep recorded outputs" if vmax <= 5e-4 else "re-run dependent runs")
json.dump(out, open(os.path.join(HERE, "j11_cht_fix_verify.json"), "w"), indent=1)
write_params("j11_cht_fix_verify", dict(pairs=[(a, b, c) for a, b, c in [(p[0], os.path.basename(p[1]), p[2]) for p in PAIRS]],
                                        identity=[(a, os.path.basename(b)) for a, b in IDENT], threshold=5e-4))
for k, v in out["identity"].items():
    print("identity", k, v)
for k, r in out["verify"].items():
    print(f"{k:28s} dTmax {r['dTmax_old']:.6f} -> {r['dTmax_new']:.6f} ({r['rel_dTmax']:+.2e})  dTb {r['dTb_out_old']:.6f} -> "
          f"{r['dTb_out_new']:.6f} ({r['rel_dTb_out']:+.2e})  top {r['frac_top_old']:.2e} -> {r['frac_top_new']:.2e}  "
          f"res {r['residual_rel_new']:.1e}")
for k, s in out["series"].items():
    print("series", k, f"{s['max_rel_face']:.2e} sum-vs-solver {s['rel_sum_vs_solver']:.2e} h={s['h_top']:.6f} k={s['k_cell_top']}")
print(out["criteria"])
