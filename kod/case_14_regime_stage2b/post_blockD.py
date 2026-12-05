"""
post_blockD.py -- block D of the regime-map stage 2: mechanism decomposition in the micro IDE
unit cell (electroThermalDEPFoam_v3, setup_micro_switch.py) at three levels (P2 = 0.04 S/m at 27 / 48 Vpp,
15 mS/m at 48 Vpp).

Mechanisms (switches): buoy (Boussinesq, beta at the mean film temperature, beta_film.py), visc (mu(T)),
sigeps (sigma(T), eps(T); with it off the ACET force vanishes too, by model structure), acet (ACET force).
Full model = all on. Leave-one-out effect of mechanism i on output q: e_i = (q_full - q_-i) / q_full.
Interaction at P2/48: total = (q_full - q_none) / q_full against the sum of the leave-one-out effects;
interaction share = total - sum(e_i). 'onlySigEps' (sigma/eps feedback in the Joule source and field,
no flow) isolates the property feedback on the temperature and the field.
Reference for 'no buoyancy': P2/27 this folder (D_P2_27_nobuoy = G1 regression run), P2/48 the pilot run
mic_P2_48_M1 (electroThermalDEPFoam_v2; v3 with default switches is bit-identical to v2, G1).

Outputs per run: dT_max, volume-mean dT, Joule power (per unit depth), |u|max, max |u_y| at 10 / 16 um,
u_y(16 um)/u_DEP (13 and 5 um beads at the critical height; u_DEP from the pilot comparison velocities,
15 mS/m by the Re K ratio), DEP-force proxy at 11 um: eps(T) * Re K(sigma(T)) * mean_x |d|E|^2/dy|,
mu(T)/mu0 - 1 at 11 um (solver's model mu0 exp(-bVisc dT)), iterations, peak memory.
Output: blockD_results.json
"""
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(K, "case_12_regime_stage1"))
sys.path.insert(0, os.path.join(K, "case_08_zhang2018"))
from compare_g1 import read_internal  # noqa: E402
import thresholds_case08 as th  # noqa: E402

T0 = 298.15
CV = json.load(open(os.path.join(K, "case_10_thermal_pilot", "results_case10.json")))["comparison_velocities"]


def reK(sig, a):
    th.SIG_M = sig
    return float(th.reK(1e6, a, 1.0044328560312566e-09))


def udep(sigma, vpp, key):
    base = CV[key][f"uDEP_P2_{vpp:.0f}_at_zcrit"]
    a = th.DIAM[key] / 2
    return base * reK(sigma, a) / reK(0.04, a)


def one(d):
    p = json.load(open(os.path.join(d, "case_params.json")))
    C = read_internal(os.path.join(d, "0", "C"))
    vfile = os.path.join(d, "0", "Vc") if os.path.exists(os.path.join(d, "0", "Vc")) else os.path.join(d, "0", "V")
    V = read_internal(vfile)
    T = read_internal(os.path.join(d, "final", "T")) - T0
    U = read_internal(os.path.join(d, "final", "U"))
    E2 = read_internal(os.path.join(d, "final", "E2"))
    gE2 = read_internal(os.path.join(d, "final", "gradE2"))
    sig = read_internal(os.path.join(d, "final", "sigma"))
    eps = read_internal(os.path.join(d, "final", "eps"))
    if U.ndim == 1:  # uniform velocity field (no flow: ACET and buoyancy off)
        U = np.tile(U, (T.size, 1))
    if sig.size == 1:
        sig = np.full(T.size, sig[0])
    if eps.size == 1:
        eps = np.full(T.size, eps[0])
    x, y = C[:, 0], C[:, 1]
    um = np.linalg.norm(U[:, :2], axis=1)
    ys = np.unique(np.round(y, 13))
    yr = np.round(y, 13)

    def row(h):
        return yr == ys[np.argmin(np.abs(ys - h))]
    r10, r16, r11 = row(10e-6), row(16e-6), row(11e-6)
    a13 = th.DIAM["13"] / 2
    bvisc = 0.0 if p.get("visc") == "off" else 0.02
    out = dict(sigma=p["sigma"], Vpp=p["Vpp"], level=p["level"], acet=p.get("acet", "on"), buoy=p.get("buoy", "off"),
               visc=p.get("visc", "on"), sigeps=p.get("sigeps", "on"), betaT=p.get("betaT", 0.0),
               dTmax=float(T.max()), dTmean=float(np.sum(T * V) / np.sum(V)),
               P_joule=float(np.sum(sig * E2 * V)), Umax=float(um.max()),
               uy10=float(np.max(np.abs(U[r10, 1]))), uy16=float(np.max(np.abs(U[r16, 1]))),
               FDEP_proxy=float(np.mean(eps[r11]) * reK(float(np.mean(sig[r11])), a13) * np.mean(np.abs(gE2[r11, 1]))),
               E2_11=float(np.mean(E2[r11])), dmu_11=float(np.mean(np.exp(-bvisc * T[r11])) - 1))
    for key in ("13", "5"):
        out[f"uy16_over_uDEP_{key}um"] = out["uy16"] / udep(p["sigma"], p["Vpp"], key)
    log = open(os.path.join(d, "log.run")).read()
    m = re.findall(r"converged in (\d+) iterations", log)
    out["iterations"] = int(m[-1]) if m else None
    out["converged"] = bool(m)
    out["validity_warnings"] = log.count("leaves the validity range")
    lt = os.path.join(d, "log.time")
    if os.path.exists(lt):
        mem = [l for l in open(lt) if "Maximum resident" in l]
        out["peak_rss_GB"] = int(mem[0].split()[-1]) / 1024 ** 2 if mem else None
    lw = os.path.join(d, "log.walltime")
    out["walltime"] = open(lw).read().strip() if os.path.exists(lw) else None
    return out


QTY = ("dTmax", "dTmean", "P_joule", "Umax", "uy10", "uy16", "uy16_over_uDEP_13um", "uy16_over_uDEP_5um",
       "FDEP_proxy")


def main():
    R = os.path.join(HERE, "runs")
    runs = {n: one(os.path.join(R, n)) for n in sorted(os.listdir(R))
            if n.startswith("D_") and os.path.exists(os.path.join(R, n, "final", "U"))}
    runs["mic_P2_48_M1 (pilot, v2)"] = one(os.path.join(K, "case_10_thermal_pilot", "runs", "mic_P2_48_M1"))
    for n, r in runs.items():
        print(f"{n:28s} dTmax={r['dTmax']:.4f} dTmean={r['dTmean']:.4f} P={r['P_joule']:.5e} Umax={r['Umax']*1e6:8.2f}um/s "
              f"uy16={r['uy16']*1e6:8.2f} r13={r['uy16_over_uDEP_13um']:.4f} r5={r['uy16_over_uDEP_5um']:.4f} "
              f"F={r['FDEP_proxy']:.5e} dmu={r['dmu_11']:.4f} it={r['iterations']} mem={r.get('peak_rss_GB')}")
    levels = {"P2_27": dict(full="D_P2_27_full", noBuoy="D_P2_27_nobuoy", noVisc="D_P2_27_noVisc",
                            noSigEps="D_P2_27_noSigEps", noACET="D_P2_27_noACET"),
              "P2_48": dict(full="D_P2_48_full", noBuoy="mic_P2_48_M1 (pilot, v2)", noVisc="D_P2_48_noVisc",
                            noSigEps="D_P2_48_noSigEps", noACET="D_P2_48_noACET"),
              "S15_48": dict(full="D_S15_48_full", noBuoy="D_S15_48_noBuoy", noVisc="D_S15_48_noVisc",
                             noSigEps="D_S15_48_noSigEps", noACET="D_S15_48_noACET")}
    dec = {}
    for lv, m in levels.items():
        if not all(v in runs for v in m.values()):
            print("incomplete level", lv)
            continue
        F = runs[m["full"]]
        e = {}
        for mech in ("noBuoy", "noVisc", "noSigEps", "noACET"):
            r = runs[m[mech]]
            e[mech] = {q: (F[q] - r[q]) / F[q] if F[q] != 0 else None for q in QTY}
            e[mech]["abs_dTmax_K"] = F["dTmax"] - r["dTmax"]
        dec[lv] = dict(full=F, loo=e)
    inter = None
    if "D_P2_48_allOff" in runs and "P2_48" in dec:
        F, N = runs["D_P2_48_full"], runs["D_P2_48_allOff"]
        S = runs.get("D_P2_48_onlySigEps")
        inter = {}
        for q in QTY:
            tot = (F[q] - N[q]) / F[q] if F[q] != 0 else None
            sl = sum(dec["P2_48"]["loo"][k][q] for k in dec["P2_48"]["loo"])
            inter[q] = dict(total=tot, sum_loo=sl, interaction=(tot - sl) if tot is not None else None,
                            only_sigeps=((S[q] - N[q]) / F[q]) if S and F[q] != 0 else None)
    for lv, dd in dec.items():
        print("==", lv)
        for mech, ee in dd["loo"].items():
            print(f"  {mech:9s} " + " ".join(f"{q}={ee[q]:+.4f}" for q in ("dTmax", "P_joule", "Umax", "uy16", "FDEP_proxy")))
    print("interaction P2_48", json.dumps(inter, indent=0))
    json.dump(dict(runs=runs, decomposition=dec, interaction_P2_48=inter), open(os.path.join(HERE, "blockD_results.json"), "w"),
              indent=1, default=float)


if __name__ == "__main__":
    main()
