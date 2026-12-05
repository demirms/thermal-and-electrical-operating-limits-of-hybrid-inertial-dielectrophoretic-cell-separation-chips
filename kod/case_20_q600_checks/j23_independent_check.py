"""
j23_independent_check.py -- independent re-computation of the ambient-offset and cap-conductivity
the earlier results. j11_common / j11_map are NOT imported; fields are read raw (regex) and cells.npy is used for the
geometry. Outputs j23_independent_check.json.
"""
import json, os, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.normpath(os.path.join(HERE, ".."))
R19 = os.path.join(K, "case_19_cht_v3_checks", "runs")
R20 = os.path.join(HERE, "runs")
RA = os.path.join(K, "case_13_regime_stage2", "runs")
RP = os.path.join(K, "case_10_thermal_pilot", "runs")
T0, W, H, RHO, CP = 298.15, 200e-6, 40e-6, 1000.0, 4184.0
K_GLASS, T_GLASS, K_PDMS, T_CAP = 1.05, 1e-3, 0.15, 1e-5
L_TOT, L_E = 21.5e-3, 13.5e-3
JF = 0.4979372732812598


def read_internal(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", txt)
    n = int(m.group(1))
    return np.array(txt[m.end():].split(None, n)[:n], float)


def load(d):
    c = np.load(os.path.join(d, "cells.npy"))
    return c, read_internal(os.path.join(d, "final", "T")) - T0


def outlet_mix(c, dT):
    fluid = c[:, 4] == 1
    xc, yc = 0.5 * (c[:, 0] + c[:, 1]), 0.5 * (c[:, 2] + c[:, 3])
    eta = (yc - T_GLASS) / H
    u = np.where(fluid, eta * (1 - eta), 0.0)
    xr = np.round(xc, 12)
    s = fluid & (xr == xr[fluid].max())
    dy = c[:, 3] - c[:, 2]
    return float(np.sum(u[s] * dT[s] * dy[s]) / np.sum(u[s] * dy[s]))


def metrics(d):
    c, dT = load(d)
    fluid = c[:, 4] == 1
    i = int(np.argmax(np.where(fluid, dT, -1e9)))
    return dict(dTmax=float(dT[fluid].max()), dTb_out=outlet_mix(c, dT), peak_x_mm=float(0.5 * (c[i, 0] + c[i, 1]) * 1e3), i=i)


out = {}
# ---- (1) reproduction
rep = {}
for new, old in (("r23_amb_Q100_nom_off12", os.path.join(R19, "amb_Q100_nom_off12")),
                 ("r23_id_Q100_nom_const_off", os.path.join(R19, "id_Q100_nom_const_off")),
                 ("r23_v_Q100_nom_const_fix", os.path.join(R19, "v_Q100_nom_const_fix"))):
    a, b = read_internal(os.path.join(R20, new, "final", "T")), read_internal(os.path.join(old, "final", "T"))
    rep[new] = dict(old=os.path.relpath(old, K).replace("\\", "/"), n=len(a),
                    max_rel_T_rise=float(np.max(np.abs(a - b)) / np.max(np.abs(b - T0))),
                    max_abs_T=float(np.max(np.abs(a - b))))
out["reproduction"] = rep

# ---- (2) E1-a independent shifts
JOULE = {("100", "nom"): os.path.join(R19, "v_Q100_nom_const_fix"), ("300", "nom"): os.path.join(R19, "v_Q300_nom_const_fix"),
         ("600", "nom"): os.path.join(R19, "v_Q600_nom_const_fix"), ("300", "high"): os.path.join(R19, "v_Q300_high_const_fix"),
         ("100", "high"): os.path.join(RA, "A_Q100_high_M1"), ("600", "high"): os.path.join(RA, "A_Q600_high_M1")}
shifts = {}
for (q, p), dj in JOULE.items():
    doff = os.path.join(R19, f"amb_Q{q}_{p}_off12")
    c, Ton = load(dj)
    c2, Toff = load(doff)
    assert np.allclose(c, c2)
    fluid = c[:, 4] == 1
    i = int(np.argmax(np.where(fluid, Ton, -1e9)))
    jx = np.where(np.isclose(0.5 * (c[:, 0] + c[:, 1]), 16.475e-3, atol=1e-6) & fluid)[0]
    shifts[f"{q}_{p}"] = dict(shift_at_peak=float(Toff[i]), peak_x_mm=float(0.5 * (c[i, 0] + c[i, 1]) * 1e3),
                              peak_y_um=float(0.5 * (c[i, 2] + c[i, 3]) * 1e6),
                              shift_at_x16475_maxT_cell=float(Toff[jx[np.argmax(Ton[jx])]]) if len(jx) else None,
                              shift_outlet=outlet_mix(c, Toff), dTmax_joule=float(Ton[fluid].max()),
                              dTb_out_joule=outlet_mix(c, Ton))
out["shifts"] = shifts

# ---- closed form
cf = {}
for p, hb in (("nom", 63.53), ("high", 1236.0)):
    for q in (100, 300, 600):
        d = os.path.join(R19, f"v_Q{q}_nom_const_fix") if p == "nom" and q != 300 else None
        cp_ = json.load(open(os.path.join(R19, f"v_Q{q}_nom_const_fix", "case_params.json")))
        htop = cp_["hTop"]
        Ubot = 1.0 / (1.0 / hb + T_GLASS / K_GLASS)
        Utop = 1.0 / (1.0 / htop + T_CAP / K_PDMS)
        qdot = q * 1e-9 / 60.0
        ntu = (Ubot + Utop) * L_TOT * W / (RHO * CP * qdot)
        cf[f"{q}_{p}"] = dict(Ubot=Ubot, Utop=Utop, NTU=ntu, dT_out_closed=-12.0 * (1 - np.exp(-ntu)),
                              dT_out_num=shifts[f"{q}_{p}"]["shift_outlet"])
        cf[f"{q}_{p}"]["rel_diff"] = (cf[f"{q}_{p}"]["dT_out_closed"] - cf[f"{q}_{p}"]["dT_out_num"]) / cf[f"{q}_{p}"]["dT_out_num"]
out["closed_form"] = cf

# ---- line shifts (direct linear interpolation of gain_points, no map code)
gp = json.load(open(os.path.join(K, "case_19_cht_v3_checks", "j11_q600_sigmaT.json")))["gain_points"]
plan = json.load(open(os.path.join(K, "case_11_regime_plan", "plan_regime_case11.json")))["thresholds"]
rr = {}
for q in (100, 300, 600):
    m = metrics(os.path.join(R19, f"v_Q{q}_nom_const_fix"))
    sig, vpp, qdot = 0.04, 27.0, q * 1e-9 / 60.0
    th = sig * (vpp / (2 * np.sqrt(2))) ** 2 * JF / 40e-6 * W * L_E / (RHO * CP * qdot)
    rr[q] = m["dTmax"] / th
out["r2D_from_v3_fields"] = rr
out["Theta_b_27Vpp_closed"] = {q: float(0.04 * (27 / (2 * np.sqrt(2))) ** 2 * JF / 40e-6 * W * L_E / (RHO * CP * q * 1e-9 / 60)) for q in (100, 300, 600)}


def gfun(theta, pts, mode):
    t = np.array([0.0] + [p[0] for p in pts]); g = np.array([1.0] + [p[1] for p in pts])
    if mode == "log":
        g = np.log(g)
    def f(x):
        if x <= t[-1]:
            return np.interp(x, t, g)
        return g[-1] + (g[-1] - g[-2]) / (t[-1] - t[-2]) * (x - t[-1])
    v = f(theta)
    return float(np.exp(v)) if mode == "log" else float(v)


def solve(target, q, model, shift, mode):
    pts = sorted(gp[f"{model}_{q}"], key=lambda p: p[0])
    f = lambda th: rr[q] * gfun(th, pts, mode) * th + shift - target
    lo, hi = 1e-6, 200.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0: hi = mid
        else: lo = mid
    return 0.5 * (lo + hi)


lines = {}
for q in (100, 300, 600):
    s = shifts[f"{q}_nom"]["shift_at_peak"]
    tg = {"dT5K_exp": (5.0, "exp"), "CEM43_1min_in37_exp": (plan[f"Q{q}"]["dT_CEM1min_inlet37"], "exp"),
          "valid_in37_exp": (23.0, "exp"), "valid_in37_lin": (23.0, "lin")}
    lines[str(q)] = {}
    for k, (t, mod) in tg.items():
        d = {}
        for mode in ("lin", "log"):
            a, b = solve(t, q, mod, 0.0, mode), solve(t, q, mod, s, mode)
            d[mode] = dict(Theta_b_amb_eq_inlet=a, Theta_b_amb_25C=b, shift_K=b - a)
        lines[str(q)][k] = d
out["lines_in37"] = lines
j11 = json.load(open(os.path.join(K, "case_19_cht_v3_checks", "j11_ambient_offset.json")))["lines_in37"]
cmp_ = {}
for q in lines:
    for k, jk in (("dT5K_exp", "dT5K"), ("CEM43_1min_in37_exp", "CEM43_1min_in37"), ("valid_in37_exp", "valid_in37_exp"), ("valid_in37_lin", "valid_in37_lin")):
        cmp_[f"{q}_{k}"] = dict(j11=j11[q][jk]["shift_K"], lin_g=lines[q][k]["lin"]["shift_K"], log_g=lines[q][k]["log"]["shift_K"])
out["lines_compare_j11"] = cmp_
out["max_line_shift_K"] = {m: max(v["shift_K"] for q in lines.values() for kk, v0 in q.items() for mm, v in v0.items() if mm == m) for m in ("lin", "log")}

# ---- E1-b
def pair(newd, oldd, lab):
    a, b = metrics(newd), metrics(oldd)
    return dict(case=lab, dTmax_old=b["dTmax"], dTmax_new=a["dTmax"], rel_dTmax=(a["dTmax"] - b["dTmax"]) / b["dTmax"],
                dTb_old=b["dTb_out"], dTb_new=a["dTb_out"], rel_dTb=(a["dTb_out"] - b["dTb_out"]) / b["dTb_out"])
pairs = {
 "fresh_v_Q100_vs_old_A_Q100_nom_M1": pair(os.path.join(R20, "r23_v_Q100_nom_const_fix"), os.path.join(RA, "A_Q100_nom_M1"), "Q100 nom const (fresh)"),
 "recorded_v_Q100": pair(os.path.join(R19, "v_Q100_nom_const_fix"), os.path.join(RA, "A_Q100_nom_M1"), "Q100 nom const"),
 "recorded_v_Q300": pair(os.path.join(R19, "v_Q300_nom_const_fix"), os.path.join(RP, "mac_nom_M1"), "Q300 nom const"),
 "recorded_v_Q600": pair(os.path.join(R19, "v_Q600_nom_const_fix"), os.path.join(RA, "A_Q600_nom_M1"), "Q600 nom const"),
 "recorded_v_Q300_high": pair(os.path.join(R19, "v_Q300_high_const_fix"), os.path.join(RP, "mac_high_M1"), "Q300 high const"),
 "recorded_v_Q300_V48_exp": pair(os.path.join(R19, "v_Q300_s0.04_V48_exp_fix"), os.path.join(RA, "B_Q300_s0.04_V48_exp"), "Q300 48V exp"),
}
out["cap_pairs"] = pairs
out["cap_max_abs_rel"] = max(max(abs(v["rel_dTmax"]), abs(v["rel_dTb"])) for v in pairs.values())
# series-resistance estimates
h_new = json.load(open(os.path.join(R19, "v_Q100_nom_const_fix", "case_params.json")))["hTop"]
h_old = json.load(open(os.path.join(RA, "A_Q100_nom_M1", "case_params.json"))).get("hTop")
est = dict(h_top_new=h_new, h_top_old=h_old)
d_plan = T_CAP * (1 / K_PDMS - 1 / K_GLASS)
est["d_invU_plan_formula"] = d_plan
est["rel_U_plan_formula"] = -d_plan * h_new
est["share_top_Q100"] = 2.55e-3
est["order_plan_formula"] = est["rel_U_plan_formula"] * 2.55e-3
if h_old:
    inv_new = 1 / h_new + T_CAP / K_PDMS
    inv_old = 1 / h_old + T_CAP / K_GLASS
    est["d_invU_full"] = inv_new - inv_old
    est["rel_U_full"] = -(inv_new - inv_old) / inv_old
    est["order_full"] = est["rel_U_full"] * 2.55e-3
out["cap_estimate"] = est
json.dump(out, open(os.path.join(HERE, "j23_independent_check.json"), "w"), indent=1)
for k, v in out.items():
    print(k, json.dumps(v, default=float)[:1800])
