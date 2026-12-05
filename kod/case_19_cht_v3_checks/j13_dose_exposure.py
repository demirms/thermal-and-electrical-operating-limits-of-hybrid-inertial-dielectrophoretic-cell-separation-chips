"""dose line against the total hot-exposure time t.

Model (closed forms of the paper; no new field computation):
  peak rise on a hot cell      dT_pk(Theta) = r * g(Theta) * Theta           (Eq. (7); r, g as in map_result_case15.py)
  mixed-mean rise of the stream dT_mix(Theta) = phi0 * g_ad(Theta) * Theta     (phi0 = advected fraction of the 2D runs,
                                                g_ad = adiabatic closed form of the exponential law, alpha = 0.02 1/K)
  dose (Sapareto-Dewey)         t43 = sum dt R^(43-T), R = 0.5 (T >= 43), 0.25 (T < 43), line t43 = 60 s.
Two limits of the total hot-exposure time t (a cell at 16 um height, plane Poiseuille):
  (i)  rise held at the PEAK value for all of t (alternative estimate; worst case, an upper bound of the temperature);
  (ii) peak rise during the electrode residence t_el, afterwards the mixed-mean rise of the stream with no cooling
       (the heat leaves the stream only slowly into the walls, so this is the no-cooling limit downstream).
For each limit the dose line Theta_b,dose(t) is found by root search; t* is the time at which the dose line meets the
5 K heating line (Theta_b = result_map_case15.json curves.dT5K), closed form.
Inputs: kod/case_13_regime_stage2/blockA_results.json, blockB_results.json, kod/case_15_result_map/result_map_case15.json,
        kod/case_18_scaling_checks/dose_outlet_region_case18.json (consistency).
Outputs: j13_dose_exposure.json, j13_dose_exposure_table.md
"""
import json
import math
import os

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")
A = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockA_results.json")))["runs"]
B = json.load(open(os.path.join(K, "case_13_regime_stage2", "blockB_results.json")))["runs"]
RM = json.load(open(os.path.join(K, "case_15_result_map", "result_map_case15.json")))
C18 = json.load(open(os.path.join(K, "case_18_scaling_checks", "dose_outlet_region_case18.json")))

W, H, LE, XE_OUT, XDOM = 200e-6, 40e-6, 13.5e-3, 5.0e-3, 21.5e-3
ALPHA = 0.02
QS = (100, 300, 600)
KEY = {100: "A_Q100_nom_M1", 300: "P_Q300_nom_M1", 600: "A_Q600_nom_M1"}
R2D = {q: A[KEY[q]]["dTmax"] / A[KEY[q]]["Theta_b"] for q in QS}
PHI0 = {q: A[KEY[q]]["frac_advected"] for q in QS}      # advected fraction of the Joule power (nominal heat path)
PE = {q: RM["Pe"][str(q)] for q in QS}
TH5 = {q: RM["curves"]["dT5K"][str(q)] for q in QS}      # 5 K line, exponential law
CEM37 = {q: RM["curves"]["CEM43_1min_in37"][str(q)] for q in QS}   # dose line of the paper, Delta T required (peak)
CEM25 = {q: RM["curves"]["CEM43_1min_in25"][str(q)] for q in QS}

# gain table of map_result_case15.py (log-linear interpolation; last-slope extrapolation)
# the exponential gain table is taken from the map itself (result_map_case15.json
# gain_points), which holds the extended 100/300 runs and the Q = 600 runs of its own.
gp = {q: sorted((float(a), float(b)) for a, b in RM["gain_points"][f"exp_{q}"]) for q in QS}
THMAX = {q: gp[q][-1][0] for q in QS}


def gain(theta, q):
    pts = gp[q]
    th = np.array([p[0] for p in pts])
    lg = np.log([p[1] for p in pts])
    if theta <= th[-1]:
        return float(np.exp(np.interp(theta, th, lg)))
    s = (lg[-1] - lg[-2]) / (th[-1] - th[-2])
    return float(np.exp(lg[-1] + s * (theta - th[-1])))


def g_ad(theta):
    x = ALPHA * theta
    if x >= 1.0:
        return float("inf")
    return -math.log(1.0 - x) / x if x > 1e-12 else 1.0


def dT_pk(theta, q):
    return R2D[q] * gain(theta, q) * theta


def dT_mix(theta, q):
    return PHI0[q] * g_ad(theta) * theta


def rate(T_C):
    """equivalent minutes at 43 C per second of exposure: R^(43-T)"""
    try:
        return (0.5 if T_C >= 43.0 else 0.25) ** (43.0 - T_C)
    except OverflowError:
        return float("inf")


def times(q):
    U = q * 1e-9 / 60.0 / (W * H)
    zeta = 16e-6 / H
    u16 = 6 * U * zeta * (1 - zeta)
    return dict(U=U, u16=u16, t_el=LE / u16, t_out=XE_OUT / u16, t_dom=XDOM / u16)


def dose_i(theta, q, Tin, t):
    return t * rate(Tin + dT_pk(theta, q))


def dose_ii(theta, q, Tin, t, t_el):
    if t <= t_el:
        return dose_i(theta, q, Tin, t)
    return t_el * rate(Tin + dT_pk(theta, q)) + (t - t_el) * rate(Tin + dT_mix(theta, q))


def solve(f, lo=1e-4, hi=45.0):
    if f(hi) < 60.0:
        return float("nan")
    if f(lo) > 60.0:
        return lo
    return brentq(lambda th: f(th) - 60.0, lo, hi, xtol=1e-10)


def Treq_closed(t):
    """closed-form peak temperature (C) giving t43 = 60 s when held for time t: 43 + log2(60/t) above 43, 43 - log4(t/60) below"""
    return 43.0 + math.log2(60.0 / t) if t <= 60.0 else 43.0 - math.log(t / 60.0, 4)


def t_star(q, Tin, branch, t_el):
    """exposure time at which the dose line (t43 = 60 s) meets the 5 K line, Theta_b = TH5[q]"""
    th = TH5[q]
    rp = rate(Tin + dT_pk(th, q))
    if branch == "i":
        return 60.0 / rp
    rm = rate(Tin + dT_mix(th, q))
    rest = 60.0 - t_el * rp
    return t_el + rest / rm if rest > 0 else 60.0 / rp


out = dict(note="Theta_b,dose(t) of the dose line t43 = 60 s against the total hot-exposure time t; branches (i) peak held for all of t, "
                "(ii) peak over the electrodes then the mixed-mean rise without cooling. g is extrapolated beyond the last "
                "sigma(T) run (flag).",
           r2D=R2D, phi0=PHI0, theta5K=TH5, gain_run_limit=THMAX, cases={}, checks={})
rows = []
for q in QS:
    tt = times(q)
    t_el, t_out = tt["t_el"], tt["t_out"]
    grid = [("electrodes (13.5 mm)", t_el), ("electrodes + 5 mm outlet", t_el + t_out), ("0.1 s", 0.1), ("1 s", 1.0),
            ("10 s", 10.0), ("60 s", 60.0), ("240 s", 240.0), ("600 s", 600.0)]
    c = dict(u16=tt["u16"], t_el_ms=1e3 * t_el, t_out_ms=1e3 * t_out, t_dom_ms=1e3 * tt["t_dom"], inlets={})
    for Tin in (37.0, 25.0):
        lst = []
        for lab, t in grid:
            th_i = solve(lambda th: dose_i(th, q, Tin, t))
            th_ii = solve(lambda th: dose_ii(th, q, Tin, t, t_el))
            d = dict(label=lab, t_s=t, Treq_peak_C=Treq_closed(t), dTreq_peak_K=Treq_closed(t) - Tin,
                     theta_i=th_i, theta_ii=th_ii, theta_i_over_5K=th_i / TH5[q], theta_ii_over_5K=th_ii / TH5[q],
                     extrapolated_i=bool(th_i > THMAX[q]), extrapolated_ii=bool(th_ii > THMAX[q]),
                     dT_peak_at_ii=dT_pk(th_ii, q), dT_mix_at_ii=dT_mix(th_ii, q))
            lst.append(d)
            rows.append((q, Tin, lab, t, d))
        ts_i, ts_ii = t_star(q, Tin, "i", t_el), t_star(q, Tin, "ii", t_el)
        c["inlets"][str(int(Tin))] = dict(grid=lst, t_star_i_s=ts_i, t_star_ii_s=ts_ii,
                                          dT5_peak_rate_per_s=rate(Tin + 5.0), T_5K_C=Tin + 5.0)
    out["cases"][str(q)] = c

# ---- check 1: t = t_el reproduces the paper's dose line (v1 Table III) and CEM43 curves of result_map_case15
chk1 = {}
for q in QS:
    t_el = times(q)["t_el"]
    for Tin, ref in ((37.0, CEM37), (25.0, CEM25)):
        th = solve(lambda x: dose_i(x, q, Tin, t_el))
        # the paper's value: Delta T required -> Theta_b through the same r*g root search; here ref is Delta T (peak)
        thr = ref[q]    # the CEM43 curves of the map are already given as Theta_b (bulk load) of the dose line
        chk1[f"Q{q}_in{int(Tin)}"] = dict(theta_dose_this=th, theta_dose_paper=thr,
                                          rel_diff=th / thr - 1.0, dT_req_this=Treq_closed(t_el) - Tin, dT_peak_this=dT_pk(th, q))
out["checks"]["reproduce_paper_dose_line"] = chk1
out["checks"]["reproduce_paper_dose_line_max_abs_rel"] = max(abs(v["rel_diff"]) for v in chk1.values())

# ---- check 2: case_18 5 mm outlet result (constant-peak sums A, B; profile sum D at 16 um) against branches (i), (ii)
chk2 = {}
for q in QS:
    tt = times(q)
    c18 = C18["cases"][str(q)]["h16um"]
    for Tin in (37.0, 25.0):
        a18, b18, d18 = (c18[f"inlet{int(Tin)}"][k] for k in ("A_paper_const_peak_electrodes", "B_const_peak_electrodes_outlet",
                                                             "D_profile_whole_domain"))
        a_this = Treq_closed(tt["t_el"]) - Tin
        b_this = Treq_closed(tt["t_el"] + tt["t_out"]) - Tin
        dom_this = Treq_closed(tt["t_dom"]) - Tin
        # branch (ii) required PEAK rise for the whole 21.5 mm of the domain residence
        t_dom = tt["t_dom"]
        th_ii = solve(lambda th: dose_ii(th, q, Tin, t_dom, tt["t_el"]))
        chk2[f"Q{q}_in{int(Tin)}"] = dict(
            A_case18=a18, A_this=a_this, B_case18=b18, B_this=b_this,
            D_profile_case18=d18, const_peak_whole_domain_this=dom_this,
            peak_held_over_whole_domain_minus_D=dom_this - d18,
            branch_ii_required_peak_for_domain_residence=dT_pk(th_ii, q),
            branch_ii_minus_D=dT_pk(th_ii, q) - d18)
out["checks"]["case18"] = chk2
out["checks"]["case18_max_abs_diff_A_B"] = max(max(abs(v["A_case18"] - v["A_this"]), abs(v["B_case18"] - v["B_this"])) for v in chk2.values())

# ---- check 3: continuity of the two branches at t = 60 s (no jump) and monotone decrease with t
chk3 = {}
for q in QS:
    for Tin in (37.0, 25.0):
        L = out["cases"][str(q)]["inlets"][str(int(Tin))]["grid"]
        th_i = [d["theta_i"] for d in L]
        th_ii = [d["theta_ii"] for d in L]
        ts = np.array([d["t_s"] for d in L])
        o = np.argsort(ts)
        ti, tii = np.array(th_i)[o], np.array(th_ii)[o]
        # fine scan around 60 s
        scan = [solve(lambda th, t=t: dose_ii(th, q, Tin, t, times(q)["t_el"])) for t in (50.0, 59.9, 60.0, 60.1, 70.0)]
        chk3[f"Q{q}_in{int(Tin)}"] = dict(monotone_i=bool(np.all(np.diff(ti) < 0)), monotone_ii=bool(np.all(np.diff(tii) < 0)),
                                           scan_ii_t50_59p9_60_60p1_70=scan,
                                           max_step_60s=max(abs(scan[2] - scan[1]), abs(scan[3] - scan[2])))
out["checks"]["continuity_monotone"] = chk3

# ---- check 4: mixed-mean model against the simulated outlet mixing-cup rise (blockB sigma(T) runs and constant runs)
chk4 = {}
for k, v in B.items():
    if v["sigmaModel"] != "exponential" or k.endswith("_M2"):
        continue
    q = int(v["Q"])
    th = v["Theta_b"]
    chk4[k] = dict(Theta_b=th, mix_sim=v["dTb_out"], mix_model=PHI0[q] * g_ad(th) * th, rel=PHI0[q] * g_ad(th) * th / v["dTb_out"] - 1.0,
                   peak_sim=v["dTmax"], peak_model=dT_pk(th, q), peak_rel=dT_pk(th, q) / v["dTmax"] - 1.0)
out["checks"]["mixed_mean_model_vs_sim"] = chk4

# ---- closed forms for the text
out["closed_forms"] = dict(
    Treq_above43="T_req = 43 + log2(60 s / t)   (t <= 60 s, T >= 43 C)",
    Treq_below43="T_req = 43 - log4(t / 60 s)   (t >= 60 s, T < 43 C)",
    dose_line="r g(Theta_b) Theta_b = T_req(t) - T_in",
    t_star_i="t* = 60 s * R^(T_in + 5 K - 43) with R = 0.25 (T < 43 C): 240 s (37 C inlet), 60 s*4^13 (25 C inlet)",
    t_star_values={f"Q{q}": {f"in{int(Tin)}": dict(i=t_star(q, Tin, "i", times(q)["t_el"]), ii=t_star(q, Tin, "ii", times(q)["t_el"]))
                              for Tin in (37.0, 25.0)} for q in QS})
json.dump(out, open(os.path.join(HERE, "j13_dose_exposure.json"), "w"), indent=1)

# ---- markdown table
L = ["# dose line against the total hot-exposure time", "",
     "Theta_b,dose (K) of t43 = 60 s; (i) peak rise held for all of t; (ii) peak rise over the electrodes, then the mixed-mean rise of the stream (no cooling). "
     "`*` = r g extrapolated beyond the last sigma(T) run. 5 K line (exp. law): " +
     ", ".join(f"Q{q}: {TH5[q]:.3f} K" for q in QS), ""]
for Tin in (37.0, 25.0):
    L += [f"## Inlet {int(Tin)} C", "", "| Q (uL/min) | exposure | t (s) | T_req,peak (C) | Theta(i) | Theta(ii) | (i)/5K | (ii)/5K | dT_pk at (ii) | dT_mix at (ii) |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for (q, ti, lab, t, d) in rows:
        if ti != Tin:
            continue
        L.append(f"| {q} | {lab} | {t:.4g} | {d['Treq_peak_C']:.2f} | {d['theta_i']:.2f}{'*' if d['extrapolated_i'] else ''} | "
                 f"{d['theta_ii']:.2f}{'*' if d['extrapolated_ii'] else ''} | {d['theta_i_over_5K']:.2f} | {d['theta_ii_over_5K']:.2f} | "
                 f"{d['dT_peak_at_ii']:.2f} | {d['dT_mix_at_ii']:.2f} |")
    L += ["", "t* (dose line meets the 5 K line):", ""]
    for q in QS:
        I = out["cases"][str(q)]["inlets"][str(int(Tin))]
        L.append(f"- Q = {q}: (i) {I['t_star_i_s']:.4g} s, (ii) {I['t_star_ii_s']:.4g} s")
    L.append("")
open(os.path.join(HERE, "j13_dose_exposure_table.md"), "w").write("\n".join(L))
print("\n".join(L))
print(json.dumps({k: out["checks"][k] for k in ("reproduce_paper_dose_line", "reproduce_paper_dose_line_max_abs_rel", "case18_max_abs_diff_A_B")}, indent=1))
