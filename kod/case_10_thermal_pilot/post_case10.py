"""
post_case10.py -- post-processing of the thermal pilot (case_10): macro CHT runs (mac_*) and coupled
micro unit-cell runs (mic_*), scaling to the operating points P1-P3, comparison velocities (DEP, lift),
property changes, CEM43 dose, control checks (omega tau, buoyancy, particle self-heating) and
regime-map lines.  Output: results_case10.json (and printout).

Scaling rules used (exact or labelled):
  * macro: constant sigma, constant h, prescribed flow -> the energy equation is linear in T - T0 with
    a source proportional to sigma V_rms^2: Delta T(x, y) scales exactly with sigma V^2;
  * micro: Coulomb-regime ACET velocity ~ sigma V^4 (weak coupling); checked with the 27 / 48 Vpp runs;
    local temperature excess ~ sigma V^2 (checked likewise).
"""
import json
import os
import re
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "case_08_zhang2018"))
from params_case10 import (POINTS, VPP, T0, RHO, CP, KW, MU, EPS_M, OMEGA, U_MEAN, L_E, L_E_BRACKET,
                           H, W, Q, T_GLASS, q_area, dT_bulk_adiabatic, vrms, ALPHA_SIG, ALPHA_EPS)
import thresholds_case08 as th

RUNS = os.path.join(HERE, "runs")


def read_field(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(", txt)
    if m is None:
        u = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
        return None if u is None else u.group(1)
    n = int(m.group(2))
    body = txt[m.end():]
    if m.group(1) == "vector":
        vals = re.findall(r"\(([^()]+)\)", body[: body.find("\n)\n") + 3])
        arr = np.array([[float(x) for x in v.split()] for v in vals[:n]])
    else:
        arr = np.array([float(x) for x in body[: body.find(")")].split()])
    assert len(arr) == n, (path, len(arr), n)
    return arr


def last_balance(logp):
    lines = [l for l in open(logp) if "balance [W]" in l]
    nums = re.findall(r"=\s*([-\d.eE+]+)", lines[-1])
    keys = ["Joule", "advected", "cond_inlet", "loss_bottom", "loss_top", "residual"]
    return dict(zip(keys, map(float, nums)))


# ------------------------------------------------------------------ macro
def macro(name):
    d = os.path.join(RUNS, name)
    c = np.load(os.path.join(d, "cells.npy"))
    C = read_field(os.path.join(d, "0", "C"))
    xc, yc = 0.5 * (c[:, 0] + c[:, 1]), 0.5 * (c[:, 2] + c[:, 3])
    order_err = float(max(np.max(np.abs(C[:, 0] - xc)), np.max(np.abs(C[:, 1] - yc))))
    T = read_field(os.path.join(d, "final", "T"))
    dT = T - T0
    fluid = c[:, 4] == 1
    i = int(np.argmax(dT))
    # wall row (first fluid row) and mixing-cup bulk temperature along x
    yf = yc[fluid]
    ywall = yf.min()
    row = fluid & np.isclose(yc, ywall)
    xs = np.unique(np.round(xc[fluid], 12))
    eta = (yc - T_GLASS) / H
    u = np.where(fluid, 6 * U_MEAN * eta * (1 - eta), 0.0)
    dy = c[:, 3] - c[:, 2]
    xr = np.round(xc, 12)
    Tb = []
    for x in xs:
        s = fluid & (xr == x)
        Tb.append(np.sum(u[s] * dT[s] * dy[s]) / np.sum(u[s] * dy[s]))
    Tb = np.array(Tb)
    wallx = xc[row]; wallT = dT[row]; o = np.argsort(wallx)
    bal = last_balance(os.path.join(d, "log.run"))
    # streamline temperatures at particle heights (above the wall)
    lines = {}
    for hp in (10e-6, 16e-6):
        yy = T_GLASS + hp
        vals = []
        for x in xs:
            s = fluid & (xr == x)
            vals.append(np.interp(yy, yc[s], dT[s]))
        lines[f"{hp*1e6:.0f}"] = np.array(vals)
    return dict(name=name, dTmax=float(dT[i]), x_at_max_mm=float(xc[i] * 1e3),
                y_at_max_um=float((yc[i] - T_GLASS) * 1e6), in_fluid=bool(fluid[i]),
                dTb_out=float(Tb[-1]), dTwall_max=float(wallT.max()),
                frac_advected=bal["advected"] / bal["Joule"], frac_bottom=bal["loss_bottom"] / bal["Joule"],
                frac_top=bal["loss_top"] / bal["Joule"], balance_residual_rel=bal["residual"] / bal["Joule"],
                order_check_m=order_err), dict(xs=xs, Tb=Tb, wallx=wallx[o], wallT=wallT[o], lines=lines,
                                              xc=xc, yc=yc, dT=dT, fluid=fluid)


# ------------------------------------------------------------------ micro
def micro(name):
    d = os.path.join(RUNS, name)
    C = read_field(os.path.join(d, "0", "C"))
    T = read_field(os.path.join(d, "final", "T"))
    U = read_field(os.path.join(d, "final", "U"))
    E2 = read_field(os.path.join(d, "final", "E2"))
    x, y = C[:, 0], C[:, 1]
    dT = T - T0
    i = int(np.argmax(dT))
    um = np.linalg.norm(U[:, :2], axis=1)
    j = int(np.argmax(um))
    out = dict(name=name, dTloc_max=float(dT[i]), x_at_max_um=float(x[i] * 1e6), y_at_max_um=float(y[i] * 1e6),
               Umax=float(um[j]), x_Umax_um=float(x[j] * 1e6), y_Umax_um=float(y[j] * 1e6))
    ys = np.unique(np.round(y, 13))
    for hp in (3e-6, 8e-6, 10e-6, 13e-6, 16e-6, 20e-6):
        k = ys[np.argmin(np.abs(ys - hp))]
        s = np.round(y, 13) == k
        out[f"uy_max_{hp*1e6:.0f}um"] = float(np.max(np.abs(U[s, 1])))
        out[f"umag_max_{hp*1e6:.0f}um"] = float(np.max(um[s]))
        out[f"dT_mean_{hp*1e6:.0f}um"] = float(np.mean(dT[s]))
        out[f"dT_max_{hp*1e6:.0f}um"] = float(np.max(dT[s]))
        out[f"E2_mean_{hp*1e6:.0f}um"] = float(np.mean(E2[s]))
    log = open(os.path.join(d, "log.run")).read()
    m = re.search(r"converged in (\d+) iterations", log)
    out["iterations"] = int(m.group(1)) if m else None
    out["warnings"] = log.count("leaves the validity range")
    return out, dict(x=x, y=y, dT=dT, U=U)


def reK_bead(sig_m, a):
    th.SIG_M = sig_m
    return float(th.reK(1e6, a, 1.0044328560312566e-09))


def vogel_mu(Tk):
    """water viscosity, Vogel form mu = A 10^(B/(T - C)) (A = 2.414e-5 Pa s, B = 247.8 K, C = 140 K)"""
    return 2.414e-5 * 10 ** (247.8 / (Tk - 140.0))


def cem43(T_c, dt):
    R = np.where(T_c >= 43.0, 0.5, 0.25)
    return float(np.sum(dt * R ** (43.0 - T_c)) / 60.0)


def main():
    res = dict()
    mac = {}
    for n in ("mac_nom_M1", "mac_nom_M2", "mac_low_M1", "mac_high_M1"):
        if os.path.isdir(os.path.join(RUNS, n)):
            mac[n] = macro(n)
    res["macro"] = {k: v[0] for k, v in mac.items()}
    ref_sig, ref_v = 0.04, 27.0
    mic = {}
    for n in sorted(os.listdir(RUNS)):
        if n.startswith("mic_") and os.path.exists(os.path.join(RUNS, n, "final", "U")):
            mic[n] = micro(n)
    res["micro"] = {k: v[0] for k, v in mic.items()}
    base_mac = res["macro"]["mac_nom_M1"]
    base_mic = res["micro"].get("mic_P2_27_M1")

    # comparison velocities: DEP (period average, Stokes) at the lift-balance heights; lift at z = H/4
    zp, dE2 = th.load_dep("ideM4", "dE2")
    comp = {}
    for key, dd in th.DIAM.items():
        a = dd / 2
        bal = res.setdefault("_bal", {})
        zc = {"5": 15.73e-6, "8": 15.94e-6, "13": 16.11e-6}[key]
        zA0 = {"5": 9.19e-6, "8": 10.01e-6, "13": 11.04e-6}[key]
        comp[key] = dict(a=a, zA0_um=zA0 * 1e6, zcrit_um=zc * 1e6)
        for pk, p in POINTS.items():
            rk = reK_bead(p["sigma"], a)
            comp[key][f"ReK_{pk}"] = rk
            for v in VPP:
                f1 = 2 * np.pi * EPS_M * a ** 3 * rk * vrms(v) ** 2
                comp[key][f"uDEP_{pk}_{v:.0f}_at_zcrit"] = float(abs(f1 * np.interp(zc, zp, dE2)) / (6 * np.pi * MU * a))
                comp[key][f"uDEP_{pk}_{v:.0f}_at_zA0"] = float(abs(f1 * np.interp(zA0, zp, dE2)) / (6 * np.pi * MU * a))
        comp[key]["uLift_at_H/4"] = float(th.lift(np.array([H / 4]), a, th.duct()["U_max"])[0] / (6 * np.pi * MU * a))
    res.pop("_bal", None)
    res["comparison_velocities"] = comp

    # per-point table
    table = {}
    tres = {}
    for pk, p in POINTS.items():
        for v in VPP:
            s = p["sigma"] * vrms(v) ** 2 / (ref_sig * vrms(ref_v) ** 2)
            row = dict(sigma=p["sigma"], Vpp=v, scale_sigmaV2=s,
                       q_area=q_area(p["sigma"], v), dTbulk_adiab=dT_bulk_adiabatic(p["sigma"], v),
                       dTbulk_adiab_Le50=dT_bulk_adiabatic(p["sigma"], v, L_E_BRACKET),
                       omega_tau=OMEGA * EPS_M / p["sigma"])
            for hk in ("low", "nom", "high"):
                mk = f"mac_{hk}_M1"
                if mk in res["macro"]:
                    row[f"dTmax_macro_{hk}"] = res["macro"][mk]["dTmax"] * s
                    row[f"dTb_out_{hk}"] = res["macro"][mk]["dTb_out"] * s
            # local excess and ACET from the micro runs: run at the same sigma (level 1) scaled with
            # dT ~ V^2, u ~ V^4 (fixed sigma); direct run when the voltage matches
            cand = [(n, mm) for n, mm in res["micro"].items() if n.endswith("_M1")
                    and abs(json.load(open(os.path.join(RUNS, n, "case_params.json")))["sigma"] - p["sigma"]) < 1e-12]
            if cand:
                cand.sort(key=lambda t: abs(json.load(open(os.path.join(RUNS, t[0], "case_params.json")))["Vpp"] - v))
                n, mm = cand[0]
                vr = json.load(open(os.path.join(RUNS, n, "case_params.json")))["Vpp"]
                f2, f4 = (v / vr) ** 2, (v / vr) ** 4
                row["micro_source"] = n if abs(vr - v) < 1e-9 else f"{n} scaled (V/{vr:g})^2, ^4"
                row["dTloc"] = mm["dTloc_max"] * f2
                row["uACET_max"] = mm["Umax"] * f4
                row["uACET_y_10um"] = mm["uy_max_10um"] * f4
                row["uACET_y_16um"] = mm["uy_max_16um"] * f4
                row["_dTmax16_loc"] = mm["dT_max_16um"] * f2
                row["_dTmax10_loc"] = mm["dT_max_10um"] * f2
            row["dT_total_nom"] = row.get("dTmax_macro_nom", np.nan) + row.get("dTloc", np.nan)
            dTt = row["dT_total_nom"]
            row["dsigma_rel"] = float(np.exp(ALPHA_SIG * dTt) - 1)
            row["dmu_rel_exp"] = float(np.exp(-0.02 * dTt) - 1)
            row["dmu_rel_vogel"] = float(vogel_mu(T0 + dTt) / vogel_mu(T0) - 1) if dTt < 150 else None
            row["dRe_rel_vogel"] = (1 / (1 + row["dmu_rel_vogel"]) - 1) if row["dmu_rel_vogel"] is not None else None
            # DEP force change: eps_m(T) and Re K(sigma_m(T)) for the 13 um bead
            a13 = 6.5e-6
            rk0 = reK_bead(p["sigma"], a13)
            rk1 = reK_bead(p["sigma"] * np.exp(ALPHA_SIG * dTt), a13) if dTt < 150 else np.nan
            row["dFDEP_rel_13um"] = float(np.exp(ALPHA_EPS * dTt) * rk1 / rk0 - 1) if dTt < 150 else None
            row["ratio_uACET_uDEP_13um_zcrit"] = row["uACET_y_16um"] / comp["13"][f"uDEP_{pk}_{v:.0f}_at_zcrit"]
            row["ratio_uACET_uDEP_5um_zcrit"] = row["uACET_y_16um"] / comp["5"][f"uDEP_{pk}_{v:.0f}_at_zcrit"]
            row["ratio_uACET_Umean"] = row["uACET_max"] / U_MEAN
            table[f"{pk}_{v:.0f}"] = row
    res["points"] = table

    # CEM43 along particle streamlines (macro nominal field scaled + local excess at that height)
    xs = mac["mac_nom_M1"][1]["xs"]
    lines = mac["mac_nom_M1"][1]["lines"]
    dx = np.gradient(xs)
    cem = {}
    for key, row in table.items():
        s = row["scale_sigmaV2"]
        for hp in ("10", "16"):
            uz = 6 * U_MEAN * (float(hp) * 1e-6 / H) * (1 - float(hp) * 1e-6 / H)
            dt = dx / uz
            loc = row.get(f"_dTmax{hp}_loc", 0.0)
            for Tamb in (25.0, 37.0):
                Tc = Tamb + lines[hp] * s + loc
                cem[f"{key}_h{hp}_Tamb{Tamb:.0f}"] = dict(CEM43_min=cem43(Tc, dt), Tmax_C=float(Tc.max()),
                                                         t_res_s=float(np.sum(dt)))
    res["cem43"] = cem
    t_heated = L_E / (6 * U_MEAN * 0.25 * 0.75)
    res["T_for_CEM43_1min_over_heated_length_C"] = float(43 + np.log2(60.0 / t_heated))
    res["t_heated_10um_s"] = float(L_E / (6 * U_MEAN * 0.25 * 0.75))

    # controls
    beta_w = 2.57e-4          # 1/K, water at 25 C (handbook order, to be verified)
    ctrl = {}
    for key, row in table.items():
        dTl = row["dTloc"]
        ctrl[key] = dict(u_buoy=RHO * beta_w * 9.81 * dTl * (40e-6) ** 2 / MU,
                         u_buoy_over_uACET=(RHO * beta_w * 9.81 * dTl * (40e-6) ** 2 / MU) / max(row["uACET_max"], 1e-30))
    # particle self-heating, upper bounds at the 13 um bead height z = 11 um
    E2_11 = np.interp(11e-6, th.load_dep("ideM4", "E2")[0], th.load_dep("ideM4", "E2")[1])
    for key, row in table.items():
        E2 = E2_11 * vrms(row["Vpp"]) ** 2
        a = 6.5e-6
        q_ps = OMEGA * 2.6 * 8.8541878128e-12 * 3e-4 * E2 * (3 * 78 / (2.6 + 2 * 78)) ** 2   # PS, tan d = 3e-4
        q_cell = 0.5 * E2                                                                  # cytoplasm 0.5 S/m, unshielded
        ctrl[key].update(E_rms_at_11um=float(np.sqrt(E2)),
                         dT_bead_self=float(q_ps * a ** 2 / (3 * KW)),
                         dT_cell_self_upper=float(q_cell * a ** 2 / (3 * KW)),
                         dT_medium_local=row["dTloc"])
    res["controls"] = ctrl
    # dimensionless groups
    alpha = KW / (RHO * CP)
    res["groups"] = dict(Pe=U_MEAN * H / alpha, Gz_inv=L_E / (U_MEAN * H / alpha * H),
                         Re_Dh=RHO * U_MEAN * (2 * W * H / (W + H)) / MU)
    for key, row in table.items():
        row["Theta_local_sigmaV2_over_k"] = row["sigma"] * vrms(row["Vpp"]) ** 2 / KW
    # mesh check
    if "mac_nom_M2" in res["macro"]:
        a1, a2 = res["macro"]["mac_nom_M1"], res["macro"]["mac_nom_M2"]
        res["mesh_macro"] = dict(dTmax_rel=(a1["dTmax"] - a2["dTmax"]) / a2["dTmax"],
                                 dTb_rel=(a1["dTb_out"] - a2["dTb_out"]) / a2["dTb_out"])
    if "mic_P2_27_M2" in res["micro"] and base_mic:
        b2 = res["micro"]["mic_P2_27_M2"]
        res["mesh_micro"] = {k: (base_mic[k] - b2[k]) / b2[k] for k in
                             ("dTloc_max", "Umax", "uy_max_10um", "uy_max_16um", "uy_max_8um")}
    # thresholds: voltage at which each criterion is reached, per sigma (sigma V^2 scaling)
    crit = {}
    for pk, p in POINTS.items():
        r27 = table[f"{pk}_27"]
        sV = lambda val, lim: 27.0 * np.sqrt(lim / val) if val > 0 else np.inf
        crit[pk] = dict(V_dT5K=sV(r27["dT_total_nom"], 5.0), V_dT12K_to37C=sV(r27["dT_total_nom"], 12.0),
                        V_dT18K_to43C=sV(r27["dT_total_nom"], 18.0),
                        V_ACET10pct_13um=sV(r27["ratio_uACET_uDEP_13um_zcrit"], 0.1),
                        V_ACET10pct_5um=sV(r27["ratio_uACET_uDEP_5um_zcrit"], 0.1))
    res["critical_Vpp"] = crit
    json.dump(res, open(os.path.join(HERE, "results_case10.json"), "w"), indent=1, default=float)
    np.savez(os.path.join(HERE, "profiles_case10.npz"), xs=xs, Tb=mac["mac_nom_M1"][1]["Tb"],
             wallx=mac["mac_nom_M1"][1]["wallx"], wallT=mac["mac_nom_M1"][1]["wallT"],
             line10=lines["10"], line16=lines["16"])
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
