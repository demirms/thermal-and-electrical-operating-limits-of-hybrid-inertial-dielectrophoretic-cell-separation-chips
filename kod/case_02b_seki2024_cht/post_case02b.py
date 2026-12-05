"""Post-processing of case_02b runs and comparison with Seki & Tada (2024).

Computes for every run in runs/<name>/ :
  - Delta T_w(z): temperature rise of the channel bottom surface (y = 400 um),
    spanwise averaged (Seki Eq. 29). The interface value is reconstructed from
    the adjacent glass and fluid cells with the flux-continuity (harmonic)
    weighting used by the solver: T_i = (kf/df Tf + kg/dg Tg)/(kf/df + kg/dg).
  - Delta T_wm = (1/L) int Delta T_w dz (Seki Eq. 30), Delta T_max (whole domain),
    Delta T_w at z = 18 mm (centre of the device, Fig. 15/16 quantity).
  - RMSE and max |error| against the digitised curves (digitized/*.csv) on the
    digitised z points.
  - electric-field check: int E2 dA on the 1 um and 0.5 um 2D grids.
Writes results_case02b.csv and the figure sekil/fig03_case02b_seki_comparison.(png|pdf).

Run (Windows): py kod/case_02b_seki2024_cht/post_case02b.py
"""
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "runs")
DIG = os.path.join(HERE, "digitized")
FIG = os.path.join(HERE, "..", "..", "sekil")
KF, KG, T0, Y0 = 0.603, 1.05, 293.0, 400.0


def read_field(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(", txt)
    n = int(m.group(2))
    body = txt[m.end():]
    if m.group(1) == "vector":
        vals = re.findall(r"\(([^()]+)\)", body)[:n]
        return np.array([[float(x) for x in v.split()] for v in vals])
    return np.array([float(x) for x in body[: body.find(")")].split()])


def last_time(d):
    t = [x for x in os.listdir(d) if re.fullmatch(r"[0-9.]+", x) and x != "0"]
    return sorted(t, key=float)[-1]


def widths_from_centres(c, x0):
    f = [x0]
    for ci in c:
        f.append(2 * ci - f[-1])
    return np.diff(f)


def wall_profile(run):
    d = os.path.join(RUNS, run)
    C = read_field(os.path.join(d, "C_cellCentres")) * 1e6
    T = read_field(os.path.join(d, last_time(d), "T"))
    x = np.round(C[:, 0], 4)
    y = np.round(C[:, 1], 4)
    z = np.round(C[:, 2], 3)
    yb = y[y < Y0].max()
    ya = y[y > Y0].min()
    zs = np.unique(z)
    xs = np.unique(x)
    Tg = np.zeros((len(zs), len(xs)))
    Tf = np.zeros_like(Tg)
    iz = np.searchsorted(zs, z)
    ix = np.searchsorted(xs, x)
    mb = y == yb
    ma = y == ya
    Tg[iz[mb], ix[mb]] = T[mb]
    Tf[iz[ma], ix[ma]] = T[ma]
    dg = (Y0 - yb) * 1e-6
    df = (ya - Y0) * 1e-6
    Ti = (KF / df * Tf + KG / dg * Tg) / (KF / df + KG / dg)
    dTw = Ti.mean(axis=1) - T0
    zmm = zs * 1e-3
    wz = widths_from_centres(zs, 0.0)
    dTwm = np.sum(dTw * wz) / np.sum(wz)
    return zmm, dTw, dTwm, T.max() - T0, len(T)


def compare(zsim, ysim, ref):
    zr, yr = np.loadtxt(os.path.join(DIG, ref), delimiter=",", skiprows=1, unpack=True)
    # include z = 0 (inlet, Delta T_w = 0) for the interpolation
    ys = np.interp(zr, np.r_[0.0, zsim], np.r_[0.0, ysim])
    err = ys - yr
    return np.sqrt(np.mean(err**2)), np.max(np.abs(err)), yr[-5:].mean()


CASES = [  # run, reference csv, purpose
    ("M1_s1e-2_Q10", "fig10a_t1500.csv", "Seki condition (Fig. 10a), stated h"),
    ("M2_s1e-2_Q10", "fig10a_t1500.csv", "mesh check (M2) of the Fig. 10a condition"),
    ("M1_s4e-2_Q5", None, "Seki experimental condition (Table 4, Fig. 15/16), stated h"),
    ("M1_h60_s1e-2_Q10", "fig10a_t1500.csv", "sensitivity: constant h = 60 W/m2K"),
    ("M1_h60_s1e-2_Q5", "fig11b_Q5.csv", "sensitivity: constant h = 60 W/m2K"),
]


def main():
    rows = []
    prof = {}
    for run, ref, lab in CASES:
        if not os.path.isdir(os.path.join(RUNS, run)):
            print("missing", run)
            continue
        z, y, wm, dmax, ncell = wall_profile(run)
        prof[run] = (z, y)
        y18 = np.interp(18.0, z, y)
        rec = dict(run=run, cells=ncell, dTmax=dmax, dTw_end=y[-1], dTw_18mm=y18, dTwm=wm)
        if ref:
            rmse, emax, yref = compare(z, y, ref)
            rec.update(ref=ref, rmse=rmse, maxerr=emax, ref_end=yref)
        rows.append(rec)
        print(" | ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in rec.items()))
    keys = ["run", "cells", "dTmax", "dTw_end", "dTw_18mm", "dTwm", "ref", "rmse", "maxerr", "ref_end"]
    with open(os.path.join(HERE, "results_case02b.csv"), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(str(r.get(k, "")) for k in keys) + "\n")
    # reference Delta T_wm and Delta T_w(18 mm) from the digitised curves
    for ref in ["fig10a_t1500.csv", "fig11b_Q5.csv"]:
        zr, yr = np.loadtxt(os.path.join(DIG, ref), delimiter=",", skiprows=1, unpack=True)
        zz, yy = np.r_[0.0, zr, 36.0], np.r_[0.0, yr, yr[-1]]
        print(f"{ref}: dTwm = {np.trapezoid(yy, zz)/36:.3f} K, dTw(18 mm) = {np.interp(18, zz, yy):.3f} K")
    # electric-field grid check
    for e in ["elec_d1", "elec_d05"]:
        d = os.path.join(RUNS, e)
        E2 = read_field(os.path.join(d, last_time(d), "E2"))
        dx = 1.0e-6 if e == "elec_d1" else 0.5e-6
        print(f"{e}: int E2 dA = {E2.sum()*dx*dx:.6f} V^2, cells = {len(E2)}")

    # ---- figure (black-and-white line styles)
    plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Serif", "mathtext.fontset": "dejavuserif"})
    fig, ax = plt.subplots(1, 2, figsize=(9.0, 3.4))

    def dig(name):
        return np.loadtxt(os.path.join(DIG, name), delimiter=",", skiprows=1, unpack=True)

    zr, yr = dig("fig10a_t1500.csv")
    ax[0].plot(zr[::6], yr[::6], "ko", mfc="none", ms=4, label="Seki & Tada (2024), Fig. 10a, t = 1500 s")
    if "M1_s1e-2_Q10" in prof:
        ax[0].plot(*prof["M1_s1e-2_Q10"], "k-", lw=1.2, label="present, stated h (Eqs. 7-12), M1")
    if "M2_s1e-2_Q10" in prof:
        ax[0].plot(*prof["M2_s1e-2_Q10"], "k:", lw=1.6, label="present, stated h, M2")
    if "M1_h60_s1e-2_Q10" in prof:
        ax[0].plot(*prof["M1_h60_s1e-2_Q10"], "k--", lw=1.0, label=r"sensitivity: constant $h=60$ W/m$^2$K")
    ax[0].set_xlabel("z [mm]")
    ax[0].set_ylabel(r"$\Delta T_w$ [K]")
    ax[0].set_xlim(0, 36)
    ax[0].set_ylim(0, 25)
    ax[0].set_title(r"(a) $\sigma=10^{-2}$ S/m, $Q=10$ mL/h", fontsize=9)
    ax[0].legend(fontsize=6.5, frameon=False, loc="upper left")
    te, ye = dig("fig16_experiment.csv")
    ts, ys = dig("fig16_simulation.csv")
    ax[1].plot(te, ye, "ks", mfc="none", ms=4, label="experiment (Fig. 16)")
    keep = (ts < 440) | (ts > 500)  # marker at t = 480 s hides the line
    ax[1].plot(ts[keep], ys[keep], "k-.", lw=1.0, label="Seki & Tada simulation (Fig. 16)")
    if "M1_s4e-2_Q5" in prof:
        z, y = prof["M1_s4e-2_Q5"]
        y18 = np.interp(18.0, z, y)
        ax[1].axhline(y18, color="k", lw=1.2, label=f"present steady, stated h: {y18:.1f} K")
    if "M1_h60_s1e-2_Q5" in prof:
        pass
    ax[1].set_xlabel("t [s]")
    ax[1].set_ylabel(r"$\Delta T$ at $z=18$ mm [K]")
    ax[1].set_xlim(0, 720)
    ax[1].set_yscale("log")
    ax[1].set_ylim(1, 200)
    ax[1].set_title(r"(b) $\sigma=4\times10^{-2}$ S/m, $Q=5$ mL/h", fontsize=9)
    ax[1].legend(fontsize=6.5, frameon=False, loc="lower right")
    fig.tight_layout()
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, "fig03_case02b_seki_comparison.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, "fig03_case02b_seki_comparison.png"), dpi=600, bbox_inches="tight")


if __name__ == "__main__":
    main()
