"""
phi_collapse_case15.py -- phi = Delta T / Theta_b versus the inverse Graetz number L_e / (Pe H). EXISTING results only.

Two definitions of phi are kept apart (they are not the same quantity):
  phi_mix   = (mixing-cup outlet rise) / Theta_b = advected share of the Joule power   (models only)
  phi_local = (local temperature rise at a probe point) / Theta_b                      (measurements and the
              matching model value at the same point)
Data:
  Zhang device, 2D:  kod/case_13_regime_stage2/blockA_results.json (phi = dTb_out / Theta_b), H = 40 um,
                     L_e = 13.5 mm (and the 50 mm anchor)
  Zhang device, 3D:  kod/case_13_regime_stage2/blockC_results.json (Q = 300) and
                     kod/case_14_regime_stage2b/stage2b_3d_results.json (Q = 100); phi = dTb_out / Theta_b
  Seki & Tada (2024): kod/case_02b_seki2024_cht/runs/HP_*/log.run (last energy balance: advected / Joule),
                     log.fields (U_m, strip flow); results_heat_path.csv (model wall rise at the channel end,
                     measured end value ref_end of Fig. 10a / 11b); H = 500 um, L_e = 36 mm
  del Rosal et al. (2013), qualitative: kod/case_12_regime_stage1/audit_delrosal_scaling.json (Fig. 4, 500 V/cm:
                     measured and authors' model values, adiabatic whole-channel load) and delrosal_results.json
                     (this work's model, 800 V/cm, spot mean); whole channel L = L1 + L2 = 22 mm,
                     wide-section Pe with H = 67 um (named choice: most of the power, 65 %, is released there).
Output: phi_collapse_case15.json, sekil/fig20_phi_collapse.(png|pdf)
"""
import csv
import json
import os
import re

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")
FIG = os.path.join(K, "..", "sekil")
plan = json.load(open(os.path.join(K, "case_11_regime_plan", "plan_regime_case11.json")))
ALPHA = plan["water"]["alpha_T"]
H_Z = 40e-6
out = {}


def gz(Le, Pe, H):
    return Le / (Pe * H)


A = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockA_results.json")))["runs"]
out["zhang2D"] = [dict(run=k, Q=v["Q"], scen=v["hBot"], Le_mm=v["Le_mm"], x=gz(v["Le_mm"] * 1e-3, v["Pe"], H_Z),
                       phi_mix=v["dTb_out"] / v["Theta_b"]) for k, v in A.items() if not k.endswith("M2")]
C = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockC_results.json")))["runs"]
S3 = json.load(open(os.path.join(K, "case_14_regime_stage2b", "stage2b_3d_results.json")))["runs"]
PEQ = {100.0: plan["thresholds"]["Q100"]["Pe"], 300.0: plan["thresholds"]["Q300"]["Pe"], 600.0: plan["thresholds"]["Q600"]["Pe"]}
# Q = 600 3D runs
S600 = json.load(open(os.path.join(K, "case_20_q600_checks", "j22_q600_3d.json")))["runs"]
z3 = []
for src in (C, S3, S600):
    for k, v in src.items():
        if k.endswith("M2") or v["Q"] not in PEQ:
            continue
        z3.append(dict(run=k, Q=v["Q"], config=v["config"], scenario=v["scenario"],
                       x=gz(13.5e-3, PEQ[v["Q"]], H_Z), phi_mix=v["dTb_out"] / v["Theta_b"]))
out["zhang3D"] = z3

RHO_S, CP_S, K_S, H_S, L_S = 997.0, 4190.0, 0.603, 500e-6, 36e-3
hp = {}
with open(os.path.join(K, "case_02b_seki2024_cht", "results_heat_path.csv")) as f:
    for r in csv.DictReader(f):
        if r["run"].endswith("x4"):
            continue
        hp.setdefault(r["run"], r)
seki = []
for run, r in hp.items():
    d = os.path.join(K, "case_02b_seki2024_cht", "runs", run)
    txt = open(os.path.join(d, "log.run")).read()
    bal = re.findall(r"Joule = ([0-9.eE+-]+)\s+advected out-in = ([0-9.eE+-]+)", txt)[-1]
    fl = open(os.path.join(d, "log.fields")).read()
    um = float(re.search(r"Um = ([0-9.eE+-]+)", fl).group(1))
    qs = float(re.search(r"strip flow = ([0-9.eE+-]+)", fl).group(1))
    Pj, adv = float(bal[0]), float(bal[1])
    th = Pj / (RHO_S * CP_S * qs)
    pe = um * H_S / (K_S / (RHO_S * CP_S))
    seki.append(dict(run=run, scenario=r["scenario"], Theta_b=th, Pe=pe, x=gz(L_S, pe, H_S), phi_mix=adv / Pj,
                     phi_local_model=float(r["dTw_end"]) / th, phi_local_meas=float(r["ref_end"]) / th,
                     ref=r["ref"]))
out["seki2024"] = seki

au = json.load(open(os.path.join(K, "case_12_regime_stage1", "audit_delrosal_scaling.json")))
pe_w = plan["delRosal"]["E500_Q2.13"]["Pe_wide"] / 2.13
dr = [dict(Q=f4["Q"], x=gz(22e-3, pe_w * f4["Q"], 67e-6), Theta_b=f4["adiabatic_outlet"],
           phi_local_meas=f4["exp"] / f4["adiabatic_outlet"], phi_local_authors_model=f4["sim"] / f4["adiabatic_outlet"])
      for f4 in au["fig4"]]
drr = json.load(open(os.path.join(K, "case_12_regime_stage1", "delrosal_results.json")))
own = [dict(run=k, t_glass=v["params"]["t_glass"], x=gz(22e-3, pe_w * 2.13, 67e-6),
            phi_local_model=v["spot_mean_K"] / v["Theta_total_K"], phi_mix=v["balance"]["advected_share"])
       for k, v in drr.items()]
out["delrosal2013_qualitative"] = dict(fig4_500Vcm=dr, this_model_800Vcm=own)
json.dump(out, open(os.path.join(HERE, "phi_collapse_case15.json"), "w"), indent=1)

# ---------------- figure (black and white)
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6})
fig, ax = plt.subplots(figsize=(5.2, 3.9))
mk2 = {100.0: "o", 300.0: "s", 600.0: "D"}
for p in out["zhang2D"]:
    ax.plot(p["x"], p["phi_mix"], marker=mk2[p["Q"]] if p["Le_mm"] == 13.5 else "P", ms=4, mfc="k", mec="k", ls="none")
for p in z3:
    ax.plot(p["x"] * (1.06 if p["config"] == "b" else 1.0), p["phi_mix"], marker=mk2[p["Q"]], ms=4,
            mfc="white" if p["config"] == "a" else "0.6", mec="k", ls="none")
for s in seki:
    ax.plot(s["x"], s["phi_mix"], marker="X", ms=5, mfc="k", mec="k", ls="none")
    ax.plot(s["x"] * 1.06, s["phi_local_model"], marker="X", ms=5, mfc="white", mec="k", ls="none")
sm = {}
for s in seki:
    sm.setdefault(s["run"].split("_")[-1], s)
for s in sm.values():
    ax.plot(s["x"] * 0.94, s["phi_local_meas"], marker="x", ms=6, color="k", ls="none")
ax.plot([d["x"] for d in dr], [d["phi_local_meas"] for d in dr], marker="h", ms=4, mfc="white", mec="k", ls="-",
        lw=0.5, color="0.5")
ax.plot([d["x"] for d in dr], [d["phi_local_authors_model"] for d in dr], marker="^", ms=3.5, mfc="0.7", mec="k",
        ls=":", lw=0.5, color="0.5")
for o in own:
    ax.plot(o["x"], o["phi_local_model"], marker="h", ms=4, mfc="k", mec="k", ls="none")
L = [("o", "k", "Zhang 2D, Q = 100 (squares 300, diamonds 600)"), ("P", "k", "Zhang 2D, L_e = 50 mm"),
     ("o", "white", "Zhang 3D, single channel (a)"), ("o", "0.6", "Zhang 3D, side-by-side legs (b)"),
     ("X", "k", r"Seki 2024 model, $\varphi_{mix}$ (3 heat paths)"),
     ("X", "white", r"Seki 2024 model, $\varphi_{local}$ (end)"),
     ("x", "k", r"Seki 2024 measured, $\varphi_{local}$ (end)"),
     ("h", "white", r"del Rosal 2013 measured, $\varphi_{local}$ (qualitative)"),
     ("^", "0.7", r"del Rosal 2013 authors' model, $\varphi_{local}$"),
     ("h", "k", r"del Rosal, this model, $\varphi_{local}$ (3 glass)")]
for m, fc, lab in L:
    ax.plot([], [], marker=m, mfc=fc, mec="k", color="k", ls="none", ms=4, label=lab)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel(r"inverse Graetz number $L_e/(Pe\,H)$")
ax.set_ylabel(r"$\varphi = \Delta T/\Theta_b$")
ax.set_ylim(0.01, 2)
ax.legend(fontsize=5.3, frameon=False, loc="lower left")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig20_phi_collapse.png"), dpi=300)
fig.savefig(os.path.join(FIG, "fig20_phi_collapse.pdf"))
print(json.dumps(out, indent=1))
