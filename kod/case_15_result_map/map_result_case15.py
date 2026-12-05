"""
map_result_case15.py -- result map of the regime study. EXISTING results only, no new OpenFOAM run.

Axes: bulk thermal load Theta_b = P_J / (rho c_p Q) [K] (x, log) and thermal Peclet number Pe = U H / alpha (y, log).
Device of the threshold curves: Zhang et al. (2018) serpentine, 200 x 40 um, IDE 20/20 um, L_e = 13.5 mm, 1 MHz;
curves are drawn only over the computed Pe range (Q = 100 / 300 / 600 uL/min -> Pe = 58 / 174 / 349) and
interpolated linearly in log Pe between the three levels.

Inputs (all existing):
  kod/case_11_regime_plan/plan_regime_case11.json   Zhang grid points (Theta_b, Pe), CEM43 1-min Delta T at
                                                    25 / 37 C inlet, validity Delta T (35 / 23 K for T <= 60 C),
                                                    ACET 0.1 constants (sigma Vpp^2) for 5 and 13 um,
                                                    electrical boundary 2 kV/cm in Vpp (rms / peak reading),
                                                    del Rosal power and Pe values
  kod/case_13_regime_stage2/blockA_results.json     2D macro anchors: r(Pe) = Delta T_max / Theta_b (nominal heat
                                                    path, constant sigma), L_e = 50 mm anchor
  kod/case_13_regime_stage2/blockB_results.json     sigma(T) feedback runs: gain g = Delta T_max(sigma(T)) /
                                                    Delta T_max(const) for the exponential and linear models
  kod/case_14_regime_stage2b/stage2b_3d_results.json, case_13_regime_stage2/blockC_results.json
                                                    3D / 2D bands: Q = 100: 0.675-0.982, Q = 300: 0.85-1.01
                                                    (Delta T_max ratio, nominal heat path)
  kod/case_02b_seki2024_cht/runs/HP_*/log.run, log.fields   Seki & Tada (2024) Joule power and strip flow

Named modelling / construction choices (stated):
  C1 Delta T_max(Theta_b, Pe) = r(Pe) * g(Theta_b, Pe) * Theta_b, with r from the 2D anchors (upper end of the 3D
     band, conservative for thresholds and g interpolated linearly in (Theta_b, ln g) through g(0) = 1 and the
     sigma(T) runs at the same Q; beyond the last run g is extrapolated with the last slope (marked in the report);
     Q = 600 uses its own sigma(T) runs (earlier versions used the Q = 300 gain).
  C2 ACET/DEP ratio in the Coulomb regime: R = 0.1 * (Theta_b Pe) / C_d, C_d = Theta_b,0.1 * Pe (Q-independent; d = 5 or 13 um).
  C3: bulk viscosity drop multiplier on the ACET velocity, m = mu0 / mu(T_b) = exp(0.02 Delta T_b), with
     Delta T_b = Delta T_max of C1 (conservative); curve R * m = 0.1. Assumption, no run.
  C4 electrical limit 2 kV/cm -> V_lim = 22.44 Vpp (peak reading) ... 31.74 Vpp (rms reading), independent
     of sigma and Q; in the map one line Theta_b Pe = const per medium.
  C5 validity ("not applicable"): Delta T_max with sigma(T) (exponential OR linear) above 35 K (25 C inlet) or 23 K
     (37 C inlet), i.e. T > 60 C (property-fit limit of the solver).
  C6 electrode-length uncertainty: L_e = 13.5 -> 50 mm multiplies Theta_b by 50/13.5 (horizontal bar).
Output: result_map_case15.json, sekil/fig19_result_map.(png|pdf)
"""
import glob
import json
import os
import re

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")
ROOT = os.path.join(K, "..")
FIG = os.path.join(ROOT, "sekil")
plan = json.load(open(os.path.join(K, "case_11_regime_plan", "plan_regime_case11.json")))
A = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockA_results.json")))["runs"]
B = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockB_results.json")))["runs"]

QS = (100, 300, 600)
PE = {q: plan["thresholds"][f"Q{q}"]["Pe"] for q in QS}
R2D = {q: A[f"A_Q{q}_nom_M1" if q != 300 else "P_Q300_nom_M1"]["dTmax"] /
       A[f"A_Q{q}_nom_M1" if q != 300 else "P_Q300_nom_M1"]["Theta_b"] for q in QS}
BAND3D = {100: (0.675, 0.982), 300: (0.85, 1.01)}   # Delta T_max 3D/2D
# Q = 600 3D band read from the 3D runs of kod/case_20_q600_checks (nominal heat path:
# single channel 6 and 25 mm glass half width and side-by-side legs; not typed by hand)
_J22 = json.load(open(os.path.join(K, "case_20_q600_checks", "j22_q600_3d.json")))["band_Q600"]["nominal_ratio_dTmax"]
BAND3D[600] = (_J22[0], _J22[1])

# ---- sigma(T) gain tables (C1)
gain_pts = {("exp", 100): [], ("exp", 300): [], ("lin", 100): [], ("lin", 300): []}
for k, v in B.items():
    if k.endswith("_M2"):
        continue
    m = "exp" if v["sigmaModel"] == "exponential" else "lin"
    gain_pts[(m, int(v["Q"]))].append((v["Theta_b"], v["dTmax"] / v["dTmax_const"]))
# v3 conjugate-section sigma(T) runs that extend the gain table at 100 and
# 300 uL/min beyond Theta_b = 20.5 / 20.8 K and give Q = 600 its own gain. The B points are
# already above; only the new runs (labels g_*, q6_*) are added.
J11 = json.load(open(os.path.join(K, "case_19_cht_v3_checks", "j11_q600_sigmaT.json")))["gain_points"]
for key, lst in J11.items():
    m, q = key.split("_")
    gain_pts.setdefault((m, int(q)), [])
    for th, gv, lab in lst:
        if lab.startswith("g_") or lab.startswith("q6_"):
            gain_pts[(m, int(q))].append((th, gv))
for key in gain_pts:
    gain_pts[key] = sorted([(0.0, 1.0)] + gain_pts[key])


def gain(theta, model, q):
    pts = gain_pts[(model, q)]
    th = np.array([p[0] for p in pts])
    lg = np.log([p[1] for p in pts])
    if theta <= th[-1]:
        return float(np.exp(np.interp(theta, th, lg)))
    s = (lg[-1] - lg[-2]) / (th[-1] - th[-2])
    return float(np.exp(lg[-1] + s * (theta - th[-1])))


def dTmax(theta, q, model="exp", f3d=1.0):
    return R2D[q] * f3d * gain(theta, model, q) * theta


def theta_for(target, q, model="exp", f3d=1.0):
    return brentq(lambda t: dTmax(t, q, model, f3d) - target, 1e-6, 200.0)


thr = plan["thresholds"]
# the flow-ratio lines use the unrounded unit-cell ratios (0.10655 for 5 um,
# 0.015118 for 13 um at 0.04 S/m, 48 Vpp) instead of the rounded 0.107 / 0.015 of the plan.
M11 = json.load(open(os.path.join(K, "case_19_cht_v3_checks", "j13_consistency_checks.json")))["m11_table_III"]
C5 = M11["C_5um_exact"]
C13 = M11["C_13um_exact"]
out = dict(Pe=PE, r2D=R2D, band3D=BAND3D, gain_points={f"{a}_{b}": v for (a, b), v in gain_pts.items()},
           C_acet_5um=C5, C_acet_13um=C13, curves={}, points={})


def curve(name, fn):
    out["curves"][name] = {str(q): fn(q) for q in QS}


# thermal thresholds (exp sigma(T), 2D = upper end of the 3D band) and their 3D bars
targets = {"dT5K": {q: 5.0 for q in QS},
           "CEM43_1min_in37": {q: thr[f"Q{q}"]["dT_CEM1min_inlet37"] for q in QS},
           "CEM43_1min_in25": {q: thr[f"Q{q}"]["dT_CEM1min_inlet25"] for q in QS}}
for nm, tg in targets.items():
    curve(nm, lambda q, tg=tg: theta_for(tg[q], q))
    out["curves"][nm + "_3Dbar"] = {str(q): [theta_for(tg[q], q, f3d=BAND3D[q][1]),
                                              theta_for(tg[q], q, f3d=BAND3D[q][0])] for q in BAND3D}
    out["curves"][nm + "_constSigma"] = {str(q): tg[q] / R2D[q] for q in QS}
for model in ("exp", "lin"):
    for inlet, lim in ((25, 35.0), (37, 23.0)):
        curve(f"valid_in{inlet}_{model}", lambda q, lim=lim, model=model: theta_for(lim, q, model))
# ACET 0.1 without / with the viscosity multiplier (C2, C3)
curve("ACET01_5um", lambda q: C5 / PE[q])
curve("ACET01_5um_muMult", lambda q: brentq(
    lambda t: t * PE[q] * np.exp(0.02 * dTmax(t, q)) - C5, 1e-6, C5 / PE[q]))
curve("ACET01_13um", lambda q: C13 / PE[q])
out["curves"]["ACET01_5um_muMult_factor"] = {
    str(q): float(np.exp(0.02 * dTmax(out["curves"]["ACET01_5um_muMult"][str(q)], q))) for q in QS}

# ---- Zhang grid points (36) with validity flags (C5)
media = {0.00015: "DI+Tween 1.5e-4", 0.015: "15 mS/m", 0.04: "40 mS/m", 0.14: "140 mS/m", 0.4: "400 mS/m",
         1.54: "PBS 1.54"}
pts = []
for p in plan["zhang_points"]:
    q = int(p["Q_uLmin"])
    th = p["Theta_b_K"]
    if th < 60:
        de, dl = dTmax(th, q, "exp"), dTmax(th, q, "lin")
    else:
        de = dl = R2D[q] * th   # far beyond the limit even with g = 1
    dmax = max(de, dl)
    flag = "valid_both" if dmax <= 23 else ("valid_25_only" if dmax <= 35 else "not_applicable")
    R5 = 0.1 * th * p["Pe"] / C5
    pts.append(dict(sigma=p["sigma"], Vpp=p["Vpp"], Q=q, Theta_b=th, Pe=p["Pe"], dTmax_exp=de, dTmax_lin=dl,
                    flag=flag, R_acet_5um=R5, omega_tau=p["omega_tau"]))
out["points"]["zhang_grid"] = pts

# ---- electrical limit per medium (C4): Theta_b Pe at V_lim
# one definition of V_lim, the x-average rms field (sqrt of the x-mean of |E|^2)
# at 11 um per Vpp on the finest unit-cell mesh; rms reading 2 kV/cm, peak reading 2 kV/cm / sqrt 2.
J12V = json.load(open(os.path.join(K, "case_19_cht_v3_checks", "j12_field_height_crossover.json")))["V_lim_Vpp"]["11"]["avg"]
Vpk_1, Vrms_1 = J12V["peak_reading"], J12V["rms_reading"]
out["V_lim_Vpp"] = dict(peak_reading=Vpk_1, rms_reading=Vrms_1, source="j12_field_height_crossover.json, 11 um avg")
elec = {}
for p in pts:
    if p["Q"] == 300 and p["Vpp"] == 27.0:
        k27 = p["Theta_b"] * p["Pe"] / 27.0 ** 2
        elec[str(p["sigma"])] = dict(ThetaPe_peak=k27 * Vpk_1 ** 2, ThetaPe_rms=k27 * Vrms_1 ** 2)
out["curves"]["electric_ThetaPe"] = elec
# medium conductivity at which the 2 kV/cm limit and the Delta T_max = 5 K line meet (field limit first below it)
out["sigma_cross_field_vs_dT5K"] = {str(q): dict(
    peak=0.04 * out["curves"]["dT5K"][str(q)] * PE[q] / elec["0.04"]["ThetaPe_peak"],
    rms=0.04 * out["curves"]["dT5K"][str(q)] * PE[q] / elec["0.04"]["ThetaPe_rms"]) for q in QS}

# ---- published operating points
LE_FAC = 50.0 / 13.5
pub = dict(zhang2018=[dict(Vpp=p["Vpp"], Theta_b=p["Theta_b"], Pe=p["Pe"], Theta_b_Le50=p["Theta_b"] * LE_FAC)
                      for p in pts if p["sigma"] == 0.00015 and p["Q"] == 300])
RHO_S, CP_S, K_S, H_S = 997.0, 4190.0, 0.603, 500e-6   # Seki & Tada (2024) Table 3, channel 500 um
seki = []
for d in sorted(glob.glob(os.path.join(K, "case_02b_seki2024_cht", "runs", "HP_nom_s1e-2_Q*"))):
    Pj = float(re.search(r"Total Joule power in domain \[W\] = ([0-9.eE+-]+)", open(os.path.join(d, "log.run")).read()).group(1))
    f = open(os.path.join(d, "log.fields")).read()
    um = float(re.search(r"Um = ([0-9.eE+-]+)", f).group(1))
    qs = float(re.search(r"strip flow = ([0-9.eE+-]+)", f).group(1))
    th = Pj / (RHO_S * CP_S * qs)
    pe = um * H_S / (K_S / (RHO_S * CP_S))
    seki.append(dict(run=os.path.basename(d), sigma=0.01, Theta_b=th, Pe=pe))
    if d.endswith("Q5"):
        seki.append(dict(run=os.path.basename(d) + " x4 (0.04 S/m, Fig. 16)", sigma=0.04, Theta_b=4 * th, Pe=pe))
pub["seki2024"] = seki
dr = plan["delRosal"]
rcp = 4.184e6
P500 = dr["E500_Q2.13"]["P_total_W"]
pe_w = dr["E500_Q2.13"]["Pe_wide"] / 2.13
pub["delrosal2013_qualitative"] = [dict(E=500, Q=q, Theta_b=P500 / (rcp * q * 1e-9 / 60), Pe_wide=pe_w * q)
                                   for q in (2.13, 4.2, 5.3, 21.3, 30.4, 35.5, 53.0)] + \
    [dict(E=800, Q=2.13, Theta_b=P500 * (800 / 500) ** 2 / (rcp * 2.13e-9 / 60), Pe_wide=pe_w * 2.13)]
out["points"]["published"] = pub
print("sigma_cross", json.dumps(out["sigma_cross_field_vs_dT5K"]))
json.dump(out, open(os.path.join(HERE, "result_map_case15.json"), "w"), indent=1)

# =========================== figure (black and white)
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6})
fig = plt.figure(figsize=(7.0, 5.4))
ax = fig.add_axes([0.09, 0.36, 0.62, 0.59])
axb = fig.add_axes([0.76, 0.36, 0.22, 0.59])
pe = np.array([PE[q] for q in QS])


def line(name, **kw):
    x = np.array([out["curves"][name][str(q)] for q in QS])
    ax.plot(x, pe, **kw)
    return x


# validity region (grey): right of min(exp, lin) limit
xe37 = np.array([out["curves"]["valid_in37_exp"][str(q)] for q in QS])
xl37 = np.array([out["curves"]["valid_in37_lin"][str(q)] for q in QS])
xe25 = np.array([out["curves"]["valid_in25_exp"][str(q)] for q in QS])
xl25 = np.array([out["curves"]["valid_in25_lin"][str(q)] for q in QS])
ax.fill_betweenx(pe, np.minimum(xe25, xl25), 1e4, color="0.82", lw=0, zorder=0,
                 label="not applicable, 25 °C inlet (T > 60 °C)")
ax.fill_betweenx(pe, np.minimum(xe37, xl37), np.minimum(xe25, xl25), color="0.93", lw=0, zorder=0,
                 label="not applicable, 37 °C inlet only")
for x, ls in ((xe37, "-"), (xl37, "--"), (xe25, "-"), (xl25, "--")):
    ax.plot(x, pe, color="0.55", lw=0.6, ls=ls, zorder=1)
line("dT5K", color="k", lw=1.5, ls="-", label=r"$\Delta T_{max}$ = 5 K")
line("CEM43_1min_in37", color="k", lw=1.0, ls="--", label="CEM43 = 1 min, 37 °C inlet")
line("CEM43_1min_in25", color="k", lw=1.0, ls=(0, (6, 2, 1, 2)), label="CEM43 = 1 min, 25 °C inlet")
line("ACET01_5um", color="0.3", lw=1.3, ls=":", label=r"$u_{ACET}/u_{DEP}$ = 0.1, 5 µm")
line("ACET01_5um_muMult", color="0.3", lw=1.0, ls=(0, (3, 1, 1, 1, 1, 1)),
     label=r"same, $\times\ \mu_0/\mu(T_b)$ (assumption)")
line("ACET01_13um", color="0.55", lw=1.0, ls=":", label=r"$u_{ACET}/u_{DEP}$ = 0.1, 13 µm")
for q in BAND3D:
    for nm in ("dT5K", "CEM43_1min_in37", "CEM43_1min_in25"):
        lo, hi = out["curves"][nm + "_3Dbar"][str(q)]
        ax.plot([lo, hi], [PE[q]] * 2, color="0.45", lw=3.5, alpha=0.6, solid_capstyle="butt", zorder=2)
ax.plot([], [], color="0.45", lw=3.5, alpha=0.6, label="3D range of the threshold")
# electrical limit per medium: Theta_b Pe = const; thin lines for the peak (solid) and rms (dashed) readings
pe_line = np.array([45.0, 450.0])
for s, lab in (("0.00015", "DI"), ("0.015", "15"), ("0.04", "40"), ("0.14", "140")):
    e = elec[s]
    ax.plot(e["ThetaPe_peak"] / pe_line, pe_line, color="k", lw=0.5, ls="-")
    ax.plot(e["ThetaPe_rms"] / pe_line, pe_line, color="k", lw=0.5, ls=(0, (2, 2)))
    ax.text(e["ThetaPe_peak"] / pe_line[1], pe_line[1] * 1.02, lab, fontsize=5.5, ha="center", va="bottom")
ax.plot([], [], color="k", lw=0.5, label="2 kV/cm, peak reading (medium in mS/m on top)")
ax.plot([], [], color="k", lw=0.5, ls=(0, (2, 2)), label="2 kV/cm, rms reading")
# Zhang grid points
mk = {0.00015: "o", 0.015: "s", 0.04: "D", 0.14: "^", 0.4: "v", 1.54: "p"}
for p in pts:
    fc = {"valid_both": "k", "valid_25_only": "0.6", "not_applicable": "white"}[p["flag"]]
    ax.plot(p["Theta_b"], p["Pe"] * (1.0 if p["Vpp"] == 27 else 1.08), marker=mk[p["sigma"]], ms=4.0, mfc=fc,
            mec="k", mew=0.6, ls="none", zorder=5)
hand = []
for s_, m in mk.items():
    hand.append(ax.plot([], [], marker=m, ls="none", mfc="0.5", mec="k", ms=4, label=f"{media[s_]} S/m"
                        if s_ in (0.00015, 1.54) else f"{media[s_]}")[0])
ax.plot([], [], marker="o", ls="none", mfc="k", mec="k", ms=4, label="valid (25 and 37 °C inlet)")
ax.plot([], [], marker="o", ls="none", mfc="0.6", mec="k", ms=4, label="valid at 25 °C inlet only")
ax.plot([], [], marker="o", ls="none", mfc="white", mec="k", ms=4, label=r"not applicable ($\sigma(T)$ exp or lin)")
for z in pub["zhang2018"]:
    ax.errorbar(z["Theta_b"], z["Pe"] * 0.86, xerr=[[0], [z["Theta_b_Le50"] - z["Theta_b"]]], fmt="*", ms=7,
                mfc="k", mec="k", ecolor="k", elinewidth=0.7, capsize=2, zorder=6)
ax.plot([], [], marker="*", ls="none", mfc="k", mec="k", ms=7, label=r"Zhang 2018 bead runs, 27 / 48 Vpp ($L_e$ bar)")
ax.text(0.0062, 47, "upper / lower symbol of a pair: 48 / 27 Vpp", fontsize=5.5)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(6e-3, 3e3)
ax.set_ylim(42, 560)
ax.set_xlabel(r"bulk thermal load $\Theta_b = P_J/(\rho c_p Q)$ [K]")
ax.set_ylabel(r"thermal Péclet number $Pe = U H/\alpha$")
ax.set_title("(a) Zhang et al. (2018) device, Q = 100 / 300 / 600 µL/min", fontsize=8)
ax.legend(loc="upper left", bbox_to_anchor=(-0.12, -0.12), fontsize=5.8, frameon=False, ncol=3)
# panel (b): published devices on the same axes (positions only)
for z in pub["zhang2018"]:
    axb.errorbar(z["Theta_b"], z["Pe"], xerr=[[0], [z["Theta_b_Le50"] - z["Theta_b"]]], fmt="*", ms=6,
                 mfc="k", mec="k", ecolor="k", elinewidth=0.7, capsize=2)
for s_ in seki:
    axb.plot(s_["Theta_b"], s_["Pe"], marker="X", ms=5, mfc="0.6" if s_["sigma"] == 0.04 else "k", mec="k", ls="none")
d5 = [d for d in pub["delrosal2013_qualitative"] if d["E"] == 500]
d8 = [d for d in pub["delrosal2013_qualitative"] if d["E"] == 800]
axb.plot([d["Theta_b"] for d in d5], [d["Pe_wide"] for d in d5], marker="h", ms=3.5, mfc="white", mec="k",
         ls="-", lw=0.5, color="0.5")
axb.plot([d["Theta_b"] for d in d8], [d["Pe_wide"] for d in d8], marker="h", ms=4, mfc="0.6", mec="k", ls="none")
axb.add_patch(plt.Rectangle((6e-3, 58.1), 3e3, 349 - 58.1, color="0.9", lw=0, zorder=0))
axb.text(0.01, 25, "panel (a)\nPe range", fontsize=5.5)
axb.text(0.03, 200, "Zhang 2018", fontsize=5.5)
axb.text(1.5, 2.6, "Seki 2024", fontsize=5.5)
axb.text(0.012, 0.6, "del Rosal 2013\n(qualitative;\nwide-section Pe)", fontsize=5.5)
axb.set_xscale("log")
axb.set_yscale("log")
axb.set_xlim(6e-3, 3e3)
axb.set_ylim(0.2, 600)
axb.set_xlabel(r"$\Theta_b$ [K]")
axb.set_title("(b) published devices", fontsize=8)
os.makedirs(FIG, exist_ok=True)
fig.savefig(os.path.join(FIG, "fig19_result_map.png"), dpi=300)
fig.savefig(os.path.join(FIG, "fig19_result_map.pdf"))
print(json.dumps({k: v for k, v in out["curves"].items()}, indent=1))
print("seki", json.dumps(seki, indent=1))
print("flags", [(p["sigma"], p["Vpp"], p["Q"], round(p["Theta_b"], 2), p["flag"]) for p in pts])
