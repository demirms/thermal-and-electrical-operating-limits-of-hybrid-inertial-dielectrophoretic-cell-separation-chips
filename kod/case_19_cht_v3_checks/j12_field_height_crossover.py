"""j12_field_height_crossover.py -- evaluation height of the 2 kV/cm field limit and the crossover conductivity.

Field above the 20/20 um electrode array in the 40 um channel (two-phase, insulating lid):
  numerical: electroThermalDEPFoam_v2 unit cell, finest mesh kod/case_08_zhang2018/runs/ideM4 (160 000 cells,
             electrode potentials +-0.5 V, i.e. 1 V potential difference; x in [0, 40 um] = one pitch);
  analytic : Schwarz-Christoffel solution of Sun, Green & Morgan (2008), kod/case_09_ide_analytic/sc_ide_published.py.
The micro sections of the paper set the electrode potentials to +-V_rms/2 with V_rms = Vpp/(2 sqrt 2)
(kod/case_10_thermal_pilot/setup_case10_micro.py, line 107), so E_rms per Vpp = E(1 V difference)/(2 sqrt 2).

Two readings over x at a height y: mean ("avg": sqrt of the x-mean of |E|^2, the reading of E2_11 in
kod/case_14_regime_stage2b/post_blockD.py; the x-mean of |E| is reported alongside) and maximum over x ("max").
V_lim(y) = E_lim / (E_rms per Vpp at y); rms reading E_lim,rms = 2e5 V/m, peak reading E_lim,rms = 2e5/sqrt 2.
sigma_x(y) from the closed form, Eq. (8) of the paper (same r, g, J as kod/case_17_paper_figures/crossover_band.py).

Outputs: j12_field_height_crossover.json, j12_field_height_table.md (this folder).
"""
import json
import math
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KOD = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(KOD, "case_09_ide_analytic"))
from sc_ide_published import SunIDE  # noqa: E402

um = 1e-6
RUN = os.path.join(KOD, "case_08_zhang2018", "runs", "ideM4")
RM = json.load(open(os.path.join(KOD, "case_15_result_map", "result_map_case15.json")))
PL = json.load(open(os.path.join(KOD, "case_11_regime_plan", "plan_regime_case11.json")))
CB = json.load(open(os.path.join(KOD, "case_17_paper_figures", "crossover_band_eskiyukseklik.json")))  # frozen v1 copy
TH = json.load(open(os.path.join(KOD, "case_08_zhang2018", "thresholds_case08.json")))
RHO, CP, H, W, LE, J = 1000.0, 4184.0, 40e-6, 200e-6, 13.5e-3, 0.4979372732812598
DT_STAR = 5.0
E_LIM = 2.0e5


def read_internal(path):
    txt = open(path).read()
    s = txt[txt.index("internalField"):].split(None, 1)[1]
    s = s.split(None, 2)[2]
    n = int(s.split(None, 1)[0])
    body = s[s.index("(") + 1:]
    vals = []
    for line in body.splitlines():
        line = line.strip()
        if not line:
            continue
        if line == ")" or len(vals) == n:
            break
        vals.append([float(x) for x in line.strip("()").split()] if line.startswith("(") else float(line))
    return np.array(vals)


# ---- numerical field, structured rows -------------------------------------------------------------------
C = read_internal(os.path.join(RUN, "0", "C"))
vol = read_internal(os.path.join(RUN, "0", "Vc"))
E2n = read_internal(os.path.join(RUN, "final", "E2"))
x, y = C[:, 0], C[:, 1]
yr = np.round(y, 13)
rows = np.unique(yr)


def num_row(h):
    """x-readings of the numerical field at height h, linear interpolation between the two bracketing rows"""
    i = np.searchsorted(rows, h)
    i = min(max(i, 1), len(rows) - 1)
    y0, y1 = rows[i - 1], rows[i]
    res = []
    for yy in (y0, y1):
        m = yr == yy
        o = np.argsort(x[m])
        xs, e2, dx = x[m][o], E2n[m][o], vol[m][o]
        dx = dx / dx.sum()
        res.append((math.sqrt(np.sum(dx * e2)), np.sum(dx * np.sqrt(e2)), math.sqrt(e2.max())))
    t = (h - y0) / (y1 - y0)
    return [(1 - t) * a + t * b for a, b in zip(*res)]


# ---- analytic field ---------------------------------------------------------------------------------------
S = SunIDE(20 * um, 20 * um, 40 * um, 0.5)


def ana_row(h, n=4001):
    xs = np.linspace(0.0, 40 * um, n)
    Y = np.abs(xs - 20 * um)          # lateral distance from the gap centre (x = 20 um)
    Y = np.clip(Y, 1e-12, 20 * um - 1e-12)
    E2, _, _ = S.E2_and_grad(np.full_like(xs, h), Y)
    wts = np.full(n, 1.0); wts[0] = wts[-1] = 0.5; wts /= wts.sum()   # trapezoid over one pitch
    return [math.sqrt(np.sum(wts * E2)), np.sum(wts * np.sqrt(E2)), math.sqrt(E2.max())]


zA0 = {k: TH["balance"]["centre"][k]["zA0_um"] for k in ("5", "8", "13")}
heights = {"2.5": 2.5, "4": 4.0, "5": 5.0, "6.5": 6.5, "8": 8.0, "11": 11.0, "16": 16.0,
           "zA0_5um": zA0["5"], "zA0_8um": zA0["8"], "zA0_13um": zA0["13"]}
labels = {"2.5": "centre of a 5 um cell on the floor", "4": "centre of an 8 um particle on the floor",
          "5": "centre of a 10 um cell on the floor", "6.5": "centre of a 13 um bead on the floor",
          "8": "", "11": "v1 evaluation height", "16": "residence-time streamline of the dose line",
          "zA0_5um": "no-field equilibrium, 5 um (particle model)",
          "zA0_8um": "no-field equilibrium, 8 um (particle model)",
          "zA0_13um": "no-field equilibrium, 13 um (particle model)"}
F = 1.0 / (2.0 * math.sqrt(2.0))      # E_rms per Vpp = F * E(1 V difference)
out = dict(heights_um=heights, labels=labels, field={}, V_lim_Vpp={}, sigma_x={}, factor_vs_v1={},
           side={}, checks={})
for key, h in heights.items():
    nr = num_row(h * um)
    ar = ana_row(h * um)
    out["field"][key] = dict(
        num_rms_avg_per_Vpp=F * nr[0], num_absE_avg_per_Vpp=F * nr[1], num_max_per_Vpp=F * nr[2],
        ana_rms_avg_per_Vpp=F * ar[0], ana_absE_avg_per_Vpp=F * ar[1], ana_max_per_Vpp=F * ar[2],
        rel_num_ana_avg=nr[0] / ar[0] - 1, rel_num_ana_max=nr[2] / ar[2] - 1)
ref = out["field"]["11"]["num_rms_avg_per_Vpp"]
for key in heights:
    f = out["field"][key]
    f["ratio_avg_to_11avg"] = f["num_rms_avg_per_Vpp"] / ref
    f["ratio_absE_avg_to_11absE"] = f["num_absE_avg_per_Vpp"] / out["field"]["11"]["num_absE_avg_per_Vpp"]
    f["ratio_max_to_11avg"] = f["num_max_per_Vpp"] / ref
    f["ratio_max_to_11max"] = f["num_max_per_Vpp"] / out["field"]["11"]["num_max_per_Vpp"]
    f["ana_ratio_avg_to_11avg"] = f["ana_rms_avg_per_Vpp"] / out["field"]["11"]["ana_rms_avg_per_Vpp"]
    f["ana_ratio_max_to_11max"] = f["ana_max_per_Vpp"] / out["field"]["11"]["ana_max_per_Vpp"]

# ---- V_lim, single definition ---------------------------------------------------------------------------
for key in heights:
    f = out["field"][key]
    out["V_lim_Vpp"][key] = {}
    for rd, e in (("avg", f["num_rms_avg_per_Vpp"]), ("max", f["num_max_per_Vpp"])):
        out["V_lim_Vpp"][key][rd] = dict(rms_reading=E_LIM / e, peak_reading=E_LIM / math.sqrt(2) / e)

# v1 values and their origin (plan_regime_case11.py lines 109-114: two rounded pilot fields)
eb = PL["electrical_boundary_Vpp"]
out["v1_origin"] = dict(
    used_in_crossover_band=dict(peak=CB["V_lim_Vpp"]["peak_reading"], rms=CB["V_lim_Vpp"]["rms_reading"]),
    plan_case11=eb,
    calibration_27Vpp_E_rms_per_Vpp=0.17e6 / 27.0, calibration_48Vpp_E_rms_per_Vpp=0.30e6 / 48.0,
    note="peak value from the 27 Vpp calibration (0.17 MV/m, 2 digits), rms value from the 48 Vpp calibration "
         "(0.30 MV/m, 2 digits); ratio 32.0/22.46 = %.4f instead of sqrt 2" % (
             CB["V_lim_Vpp"]["rms_reading"] / CB["V_lim_Vpp"]["peak_reading"]),
    blockD_E_rms_per_Vpp_11um_level1=dict(
        D_P2_27_noSigEps=math.sqrt(29019128218.871006) / 27.0, D_P2_48_allOff=math.sqrt(91714775599.362) / 48.0))
v11 = out["V_lim_Vpp"]["11"]["avg"]
out["checks"]["Vlim_11_avg_vs_v1"] = dict(
    rms=v11["rms_reading"] / CB["V_lim_Vpp"]["rms_reading"] - 1,
    peak=v11["peak_reading"] / CB["V_lim_Vpp"]["peak_reading"] - 1)


# ---- crossover conductivity --------------------------------------------------------------------------------
def sigma_x(q, vpp):
    Q = q * 1e-9 / 60.0
    th5 = RM["curves"]["dT5K"][str(q)]
    r = RM["r2D"][str(q)]
    g = DT_STAR / (r * th5)
    vr = vpp / (2 * math.sqrt(2))
    return DT_STAR * RHO * CP * Q * H / (r * g * J * W * LE * vr ** 2)


for q in (100, 300, 600):
    # acceptance (3): same inputs as crossover_band.py -> crossover_band.json
    for lab, vpp in (("peak", CB["V_lim_Vpp"]["peak_reading"]), ("rms", CB["V_lim_Vpp"]["rms_reading"])):
        out["checks"][f"sigma_x_v1inputs_{q}_{lab}"] = sigma_x(q, vpp) / CB["closed_form"][str(q)][f"sigma_x_{lab}"] - 1
    out["sigma_x"][str(q)] = {}
    out["factor_vs_v1"][str(q)] = {}
    out["side"][str(q)] = {}
    for key in heights:
        out["sigma_x"][str(q)][key] = {}
        out["factor_vs_v1"][str(q)][key] = {}
        out["side"][str(q)][key] = {}
        for rd in ("avg", "max"):
            V = out["V_lim_Vpp"][key][rd]
            lo, hi = sigma_x(q, V["rms_reading"]), sigma_x(q, V["peak_reading"])
            out["sigma_x"][str(q)][key][rd] = [lo, hi]
            out["factor_vs_v1"][str(q)][key][rd] = [lo / CB["closed_form"][str(q)]["sigma_x_rms"],
                                                    hi / CB["closed_form"][str(q)]["sigma_x_peak"]]
            sd = {}
            for s in (0.015, 0.04):
                sd[str(s)] = ("field limit first" if s < lo else "heating first" if s > hi else "inside band")
            out["side"][str(q)][key][rd] = sd

# factor range relative to the single-definition 11 um band (pure field ratio squared)
out["factor_range_vs_11avg"] = {key: dict(avg=out["field"][key]["ratio_avg_to_11avg"] ** 2,
                                          max=out["field"][key]["ratio_max_to_11avg"] ** 2) for key in heights}
rng = [abs(out["field"][k]["rel_num_ana_avg"]) for k, h in heights.items() if 2.5 <= h <= 16]
rngm = [abs(out["field"][k]["rel_num_ana_max"]) for k, h in heights.items() if 2.5 <= h <= 16]
out["checks"]["num_vs_ana_max_abs_rel_avg_2p5_16"] = max(rng)
out["checks"]["num_vs_ana_max_abs_rel_max_2p5_16"] = max(rngm)
json.dump(out, open(os.path.join(HERE, "j12_field_height_crossover.json"), "w"), indent=1)

# ---- table --------------------------------------------------------------------------------------------------
order = sorted(heights, key=lambda k: heights[k])
L = ["# field-limit evaluation height (generated by j12_field_height_crossover.py)", "",
     "E_rms per Vpp [V/m]; ratios to the x-average (sqrt of x-mean E^2) at 11 um; numerical = ideM4 (160k cells),"
     " analytic = Sun et al. (2008).", "",
     "| y [um] | meaning | E_avg num | E_avg ana | rel | E_max num | rel | avg/avg11 | max/avg11 | V_lim avg rms/peak [Vpp] | V_lim max rms/peak [Vpp] |",
     "|---|---|---|---|---|---|---|---|---|---|---|"]
for k in order:
    f = out["field"][k]; va = out["V_lim_Vpp"][k]["avg"]; vm = out["V_lim_Vpp"][k]["max"]
    L.append(f"| {heights[k]:.2f} | {labels[k]} | {f['num_rms_avg_per_Vpp']:.1f} | {f['ana_rms_avg_per_Vpp']:.1f} | "
             f"{f['rel_num_ana_avg']:+.1e} | {f['num_max_per_Vpp']:.1f} | {f['rel_num_ana_max']:+.1e} | "
             f"{f['ratio_avg_to_11avg']:.3f} | {f['ratio_max_to_11avg']:.3f} | {va['rms_reading']:.2f} / {va['peak_reading']:.2f} | "
             f"{vm['rms_reading']:.2f} / {vm['peak_reading']:.2f} |")
L += ["", "sigma_x [S/m], band rms reading - peak reading, single-definition V_lim at height y", "",
      "| y [um] | reading | 100 uL/min | 300 uL/min | 600 uL/min | factor vs v1 band (300) | 0.015 / 0.04 S/m at 300 |",
      "|---|---|---|---|---|---|---|"]
for k in order:
    for rd in ("avg", "max"):
        c = [out["sigma_x"][str(q)][k][rd] for q in (100, 300, 600)]
        fa = out["factor_vs_v1"]["300"][k][rd]
        sd = out["side"]["300"][k][rd]
        L.append(f"| {heights[k]:.2f} | {rd} | {c[0][0]:.4f}-{c[0][1]:.4f} | {c[1][0]:.4f}-{c[1][1]:.4f} | "
                 f"{c[2][0]:.4f}-{c[2][1]:.4f} | {fa[0]:.3f} / {fa[1]:.3f} | {sd['0.015']} / {sd['0.04']} |")
L += ["", "Checks: " + json.dumps(out["checks"], indent=None)]
open(os.path.join(HERE, "j12_field_height_table.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
print("\n".join(L))
