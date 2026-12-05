"""Number/wording consistency checks from existing outputs. No new field computation; every value is read from existing run outputs or computed from the closed forms.
Output: j13_consistency_checks.json
"""
import json
import math
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")
A = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockA_results.json")))["runs"]
B = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockB_results.json")))["runs"]
C3 = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockC_results.json")))
S2B = json.load(open(os.path.join(K, "case_14_regime_stage2b", "stage2b_3d_results.json")))
BD = json.load(open(os.path.join(K, "case_14_regime_stage2b", "blockD_results.json")))
BDM = json.load(open(os.path.join(K, "case_14_regime_stage2b", "blockD_M2.json")))
R10 = json.load(open(os.path.join(K, "case_10_thermal_pilot", "results_case10.json")))
RM = json.load(open(os.path.join(K, "case_15_result_map", "result_map_case15.json")))
ALPHA = 0.02
out = {}

# ---------------------------------------------------------------- m5: peak gain against adiabatic gain, all sigma(T) runs
def g_ad(theta, model):
    x = ALPHA * theta
    return -math.log(1 - x) / x if model == "exponential" else (math.exp(x) - 1) / x


m5 = {}
for k, v in B.items():
    if k.endswith("_M2"):
        continue
    th = v["Theta_b"]
    gpk = v["dTmax"] / v["dTmax_const"]
    gad = g_ad(th, v["sigmaModel"])
    gad_json = 1 + v["gain_closed"]
    m5[k] = dict(Q=v["Q"], sigmaModel=v["sigmaModel"], Theta_b=th, peak_gain=gpk, adiabatic_gain=gad,
                 ratio_excess=(gpk - 1) / (gad - 1), adiabatic_gain_json_closed=gad_json,
                 ratio_excess_json=v["gain_dTmax"] / v["gain_closed"], peak_over_adiabatic_gain=gpk / gad)
for q in ("100", "300"):
    thb = RM["curves"]["dT5K"][q]
    gp_ = 5.0 / (RM["r2D"][q] * thb)
    m5[f"5K_line_Q{q}"] = dict(Theta_b=thb, peak_gain=gp_, adiabatic_gain=g_ad(thb, "exponential"),
                               ratio_excess=(gp_ - 1) / (g_ad(thb, "exponential") - 1))
rs = [v["ratio_excess"] for v in m5.values()]
out["m5_peak_gain_ratio"] = dict(runs=m5, min=min(rs), max=max(rs),
                                 by_Q={q: [v["ratio_excess"] for k, v in m5.items() if v.get("Q") == float(q)] for q in (100, 300)},
                                 exp_only_min=min(v["ratio_excess"] for v in m5.values() if v.get("sigmaModel") == "exponential"),
                                 exp_only_max=max(v["ratio_excess"] for v in m5.values() if v.get("sigmaModel") == "exponential"))

# ---------------------------------------------------------------- Vogel / NIST (m8, m9, R2-m11)
VA, VB, VC = 2.414e-5, 247.8, 140.0


def mu_vogel(T_C):
    return VA * 10 ** (VB / (T_C + 273.15 - VC))


nist = []
for ln in open(os.path.join(K, "case_10_thermal_pilot", "nist_water_isobar_1atm.tsv")).read().splitlines()[1:]:
    p = ln.split("\t")
    nist.append((float(p[0]), float(p[2]), float(p[11]) * 1e-6))
nist = np.array(nist)


def nist_at(T_C):
    return float(np.interp(T_C, nist[:, 0], nist[:, 1])), float(np.interp(T_C, nist[:, 0], nist[:, 2]))


sel = (nist[:, 0] >= 20) & (nist[:, 0] <= 60)
dev = np.array([mu_vogel(t) / m - 1 for t, m in zip(nist[sel, 0], nist[sel, 2])])
out["r2m11_vogel_vs_nist_20_60C"] = dict(max_abs_rel=float(np.abs(dev).max()), at_T_max=float(nist[sel, 0][np.abs(dev).argmax()]),
                                         mean_abs_rel=float(np.abs(dev).mean()), mean_signed=float(dev.mean()),
                                         mu_vogel_20C=mu_vogel(20.0), mu_nist_20C=nist_at(20.0)[1], n=int(sel.sum()),
                                         slope_per_K={"25C": (math.log(mu_vogel(25.5)) - math.log(mu_vogel(24.5))),
                                                      "37C": (math.log(mu_vogel(37.5)) - math.log(mu_vogel(36.5)))})
W, H = 200e-6, 40e-6
Dh = 2 * W * H / (W + H)
m8 = {}
for q in (100, 300, 600):
    U = q * 1e-9 / 60 / (W * H)
    row = {"U": U, "Re_nu1e-6": U * Dh / 1e-6}
    for T in (20.0, 25.0, 37.0):
        rho, mu_n = nist_at(T)
        row[f"Re_{int(T)}C_Vogel"] = rho * U * Dh / mu_vogel(T)
        row[f"Re_{int(T)}C_NIST"] = rho * U * Dh / mu_n
    m8[str(q)] = row
out["m8_reynolds"] = dict(rows=m8, Dh=Dh, flow_model_rho_mu=dict(rho=1000.0, mu=1.0e-3, nu=1.0e-6,
                                                                  source="params_case10.py line 33; thresholds_case08.py line 37 (particle model); "
                                                                         "plan_regime_case11.py NU = MU/RHO"),
                         nu_vogel_25C=mu_vogel(25.0) / nist_at(25.0)[0], nu_vogel_37C=mu_vogel(37.0) / nist_at(37.0)[0],
                         mu_vogel_25C=mu_vogel(25.0), mu_vogel_37C=mu_vogel(37.0),
                         mu_nist_20C=nist_at(20.0)[1])

# ---------------------------------------------------------------- m9: Vogel viscosity fall at bulk quantities
def fall(T0, dT):
    return mu_vogel(T0 + dT) / mu_vogel(T0) - 1.0


m9 = {}
cases = {"27 Vpp": dict(theta_b=5.8567, mix_const_sim=B["B_Q300_s0.04_V27_exp"]["dTb_const"], peak_v1=6.94),
         "48 Vpp": dict(theta_b=18.51, mix_const_sim=B["B_Q300_s0.04_V48_exp"]["dTb_const"], peak_v1=22.0)}
for lab, c in cases.items():
    m9[lab] = {}
    for T0 in (25.0, 37.0):
        m9[lab][f"T0_{int(T0)}C"] = dict(theta_b=fall(T0, c["theta_b"]), mix_const_sim=fall(T0, c["mix_const_sim"]),
                                          peak_v1_used=fall(T0, c["peak_v1"]))
    m9[lab]["inputs"] = c
    m9[lab]["exp_factor_unitcell_theta_b_25C"] = math.exp(-0.02 * c["theta_b"]) - 1.0
out["m9_vogel_fall"] = m9

# ---------------------------------------------------------------- m10: Table II mesh values and cell sizes
conj = {}
for q, kk, d1, d2 in ((300, "P_Q300_nom", "case_10_thermal_pilot/runs/mac_nom_M1", "case_10_thermal_pilot/runs/mac_nom_M2"),
                      (100, "A_Q100_nom", "case_13_regime_stage2/runs/A_Q100_nom_M1", "case_13_regime_stage2/runs/A_Q100_nom_M2"),
                      (600, "A_Q600_nom", "case_13_regime_stage2/runs/A_Q600_nom_M1", "case_13_regime_stage2/runs/A_Q600_nom_M2")):
    m1, m2 = A[kk + "_M1"], A[kk + "_M2"]
    sizes = {}
    for lab, d in (("M1", d1), ("M2", d2)):
        c = np.load(os.path.join(K, d, "cells.npy"))
        fl = c[:, 4] == 1
        dx, dy = c[:, 1] - c[:, 0], c[:, 3] - c[:, 2]
        sizes[lab] = dict(cells=int(len(c)), fluid_cells=int(fl.sum()), dx_min_um=1e6 * dx.min(), dx_max_um=1e6 * dx.max(),
                          dy_fluid_min_um=1e6 * dy[fl].min(), dy_fluid_max_um=1e6 * dy[fl].max())
    conj[str(q)] = dict(peak_rel=m1["dTmax"] / m2["dTmax"] - 1, outlet_rel=m1["dTb_out"] / m2["dTb_out"] - 1,
                        peak_abs_pct=100 * abs(m1["dTmax"] / m2["dTmax"] - 1), outlet_abs_pct=100 * abs(m1["dTb_out"] / m2["dTb_out"] - 1),
                        sizes=sizes)
mx = max(max(v["peak_abs_pct"], v["outlet_abs_pct"]) for v in conj.values())
d3 = {}
for lab in ("C_a_nom_M1", "C_a_nom_M2"):
    c = np.load(os.path.join(K, "case_13_regime_stage2", "runs", lab, "cells.npy"))
    fl = (c[:, 7] == 1) & (c[:, 8] == 0)
    dx, dy, dz = c[:, 1] - c[:, 0], c[:, 3] - c[:, 2], c[:, 5] - c[:, 4]
    d3[lab] = dict(cells=int(len(c)), fluid_cells=int(fl.sum()), dx_um=[1e6 * dx[fl].min(), 1e6 * dx[fl].max()],
                   dy_um=[1e6 * dy[fl].min(), 1e6 * dy[fl].max()], dz_um=[1e6 * dz[fl].min(), 1e6 * dz[fl].max()])
width = S2B["width_sensitivity"]
# unit cell: cell counts and sizes from the stored centres
sys_path = os.path.join(K, "case_12_regime_stage1")
import sys
sys.path.insert(0, sys_path)
from compare_g1 import read_internal  # noqa: E402

uc = {}
for lab, d in (("M1", "D_P2_48_full"), ("M2", "D_P2_48_full_M2")):
    p = json.load(open(os.path.join(K, "case_14_regime_stage2b", "runs", d, "case_params.json")))
    C = read_internal(os.path.join(K, "case_14_regime_stage2b", "runs", d, "0", "C"))
    xs = np.unique(np.round(C[:, 0], 12))
    ys = np.unique(np.round(C[:, 1], 12))
    uc[lab] = dict(cells=p["cells"], nx=int(len(xs)), ny=int(len(ys)), dx_min_um=1e6 * np.diff(xs).min(), dx_max_um=1e6 * np.diff(xs).max(),
                   dy_min_um=1e6 * np.diff(ys).min(), dy_max_um=1e6 * np.diff(ys).max(),
                   h_edge_x_um=1e6 * p["h_edge_x"], h_wall_y_um=1e6 * p["h_wall_y"])
out["m10_table_II"] = dict(
    conjugate=conj, conjugate_max_abs_pct=mx,
    threeD_mesh=dict(peak_pct=100 * abs(C3["mesh"]["dTmax"]), outlet_pct=100 * abs(C3["mesh"]["dTb_out"]), sizes=d3),
    threeD_width=width,
    unit_cell_rel_M1_minus_M2=BDM["rel_M1_minus_M2"], unit_cell_sizes=uc,
    unit_cell_rows_pct={k: 100 * abs(v) for k, v in BDM["rel_M1_minus_M2"].items()},
    energy_residual_max=max(abs(v["balance_residual_rel"]) for v in A.values()))

# ---------------------------------------------------------------- m2 / R2-m4: M2 stop info and mechanism effects against the mesh change
logp = os.path.join(K, "case_14_regime_stage2b", "runs", "D_P2_48_full_M2", "log.run")
txt = open(logp, errors="replace").read()
times = re.findall(r"^Time = ([\d.]+)s", txt, flags=re.M)
last = txt[txt.rfind("Time = "):]
res_last = {m.group(1): float(m.group(2)) for m in re.finditer(r"Solving for (\w+), Initial residual = ([\d.eE+-]+)", last)}
exec_t = re.findall(r"ExecutionTime = ([\d.]+) s", txt)
fvs = open(os.path.join(K, "case_14_regime_stage2b", "runs", "D_P2_48_full_M2", "system", "fvSolution")).read()
m1_it = BD["runs"]["D_P2_48_full"]["iterations"]
# residual history of Ux over the last 1000 steps to see the trend
ux = [float(x) for x in re.findall(r"Solving for Ux, Initial residual = ([\d.eE+-]+)", txt)]
ux_p = [float(x) for x in re.findall(r"Solving for p, Initial residual = ([\d.eE+-]+)", txt)]
out["m2_M2_stop"] = dict(m1_iterations=m1_it, m1_walltime=BD["runs"]["D_P2_48_full"]["walltime"], m2_walltime=BDM["M2"]["walltime"],
                         m2_last_pseudo_time=int(float(times[-1])) if times else None, m2_execution_time_s=float(exec_t[-1]) if exec_t else None,
                         m2_last_initial_residuals=res_last, tolerances=re.findall(r"residualControl\s*\{[^}]*\}", fvs),
                         Ux_residual_every_500=[ux[i] for i in range(0, len(ux), 500)][:12],
                         Ux_last=ux[-1], p_last=ux_p[-1], Ux_over_tolerance=ux[-1] / 1e-8, p_over_tolerance="no p entry in residualControl",
                         cells=BDM["M2_cells"],
                         M1_M2_rel=BDM["rel_M1_minus_M2"])
dec = BD["decomposition"]
eff = {}
mesh = BDM["rel_M1_minus_M2"]
pairs = (("local rise (sigma-eps coupling)", "noSigEps", "dTmax", "dTmax"), ("vertical DEP force (sigma-eps coupling)", "noSigEps", "FDEP_proxy", "FDEP_proxy"),
         ("vertical velocity 16 um (mu(T))", "noVisc", "uy16", "uy16"), ("temperature change by ET flow", "noACET", "dTmax", "dTmax"))
for lab, case in (("P2_27", "0.04 S/m, 27 Vpp"), ("P2_48", "0.04 S/m, 48 Vpp"), ("S15_48", "0.015 S/m, 48 Vpp")):
    eff[case] = {}
    for name, mech, qty, mq in pairs:
        e = dec[lab]["loo"][mech][qty]
        eff[case][name] = dict(effect_pct=100 * e, mesh_M1_minus_M2_pct=100 * mesh[mq],
                               ratio_effect_over_mesh=abs(e) / abs(mesh[mq]),
                               mesh_value_measured_at="0.04 S/m, 48 Vpp" if lab != "P2_48" else "same case")
out["m2_mechanism_vs_mesh"] = eff

# ---------------------------------------------------------------- m11: 5 and 13 um ratios and their a^-2 scaling
r5, r13 = BD["runs"]["D_P2_48_full"]["uy16_over_uDEP_5um"], BD["runs"]["D_P2_48_full"]["uy16_over_uDEP_13um"]
cv = R10["comparison_velocities"]
a5, a13 = cv["5"]["a"], cv["13"]["a"]
u5, u13 = cv["5"]["uDEP_P2_48_at_zcrit"], cv["13"]["uDEP_P2_48_at_zcrit"]
rek5, rek13 = cv["5"]["ReK_P2"], cv["13"]["ReK_P2"]
grad_factor = (u13 / u5) / ((a13 / a5) ** 2 * (rek13 / rek5))
out["m11_ratio_definition"] = dict(
    ratio_5um=r5, ratio_13um=r13, ratio_5_over_13=r5 / r13,
    a_values_um=dict(five=a5 * 1e6, thirteen=a13 * 1e6),
    a_minus2_scaling_with_model_radii=(a13 / a5) ** 2,
    scaled_13_from_5_model_radii=r5 / (a13 / a5) ** 2, scaled_13_from_5_nominal_5_and_13um=r5 * (5.0 / 13.0) ** 2,
    deviation_of_actual_ratio_from_a_minus2_pct=100 * ((r5 / r13) / (a13 / a5) ** 2 - 1),
    zcrit_um=dict(five=cv["5"]["zcrit_um"], thirteen=cv["13"]["zcrit_um"]),
    ReK_ratio_13_over_5=rek13 / rek5, grad_E2_at_zcrit_ratio_13_over_5=grad_factor,
    explanation="uACET (16 um) is common; uDEP of each size is evaluated at its own critical height zcrit (15.73 and 16.11 um) with its own "
                "Re K (-0.480, -0.490): ratio13/ratio5 = (a5/a13)^2 * (ReK5/ReK13) * (gradE2(zcrit5)/gradE2(zcrit13)).",
    definition="ratio = u_y of the ET flow at 16 um height / u_DEP at the critical height of that bead size, unit cell, 0.04 S/m, 48 Vpp (post_blockD.py)")
# Table III 13 um and 5 um row from unrounded ratios
C5_old, C13_old = RM["C_acet_5um"], RM["C_acet_13um"]
C5_new, C13_new = C5_old * 0.107 / r5, C13_old * 0.015 / r13
out["m11_table_III"] = dict(
    constants_used_in_v1=dict(ratio_5um=0.107, ratio_13um=0.015, source="plan_regime_case11.py (ACET_0p1 lines)"),
    C_5um_old=C5_old, C_5um_exact=C5_new, C_13um_old=C13_old, C_13um_exact=C13_new,
    Pe={q: RM["Pe"][q] for q in ("100", "300", "600")},
    theta_0p1_5um_old={q: C5_old / RM["Pe"][q] for q in RM["Pe"]}, theta_0p1_5um_exact={q: C5_new / RM["Pe"][q] for q in RM["Pe"]},
    theta_0p1_13um_old={q: C13_old / RM["Pe"][q] for q in RM["Pe"]}, theta_0p1_13um_exact={q: C13_new / RM["Pe"][q] for q in RM["Pe"]},
    check_text_0p118=r5 * (0.14 * 27 ** 2) / (0.04 * 48 ** 2), check_text_0p118_with_0p107=0.107 * (0.14 * 27 ** 2) / (0.04 * 48 ** 2),
    check_ratio_27Vpp_5um=BD["runs"]["D_P2_27_full"]["uy16_over_uDEP_5um"])

# ---------------------------------------------------------------- R2-m10: residence spans
U300 = 300e-9 / 60 / (W * H)
span = {}
for q in (100, 300, 600):
    U = q * 1e-9 / 60 / (W * H)
    for h in (16e-6, 10e-6):
        z = h / H
        u = 6 * U * z * (1 - z)
        span[f"Q{q}_h{int(h * 1e6)}um"] = dict(u=u, electrodes_13p5mm_ms=1e3 * 13.5e-3 / u, domain_21p5mm_ms=1e3 * 21.5e-3 / u,
                                              ratio=21.5 / 13.5)
out["r2m10_spans"] = span

json.dump(out, open(os.path.join(HERE, "j13_consistency_checks.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
