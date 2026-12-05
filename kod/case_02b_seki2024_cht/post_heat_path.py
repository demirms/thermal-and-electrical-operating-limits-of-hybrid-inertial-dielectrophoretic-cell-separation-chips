"""Post-processing of the heat-path runs and figure sekil/fig04_seki_isi_yolu.

For the three scenarios of the heat-path model (low / nominal / high) it computes
Delta T_w(z) at the channel bottom (spanwise averaged, Seki Eq. 29), Delta T_wm
(Eq. 30) and RMSE / max |error| against the digitised curves:
    Fig. 10a (t = 1500 s)  and Fig. 11b Q = 10   <- runs HP_*_s1e-2_Q10
    Fig. 11b Q = 5                                <- runs HP_*_s1e-2_Q5
    Fig. 16 (sigma = 4e-2, Q = 5, z = 18 mm)      <- 4 x run HP_*_s1e-2_Q5
The last line uses linearity: with constant sigma and constant h the energy
equation is linear in T - T0 and the source is proportional to sigma, so
Delta T(sigma = 4e-2) = 4 Delta T(sigma = 1e-2) exactly for the same Q.

Run (Windows): py kod/case_02b_seki2024_cht/post_heat_path.py
Output: results_heat_path.csv, sekil/fig04_seki_isi_yolu.(pdf|png)
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from post_case02b import wall_profile, compare, DIG, HERE, FIG

SCEN = [("low", "HP_low", "-"), ("nominal", "HP_nom", "--"), ("high", "HP_high", ":")]
SIGMA_RATIO_FIG16 = 4.0


def main():
    rows, prof = [], {}
    for name, pre, _ in SCEN:
        for q, refs in [(10, ["fig10a_t1500.csv", "fig11b_Q10.csv"]), (5, ["fig11b_Q5.csv"])]:
            run = f"{pre}_s1e-2_Q{q}"
            z, y, wm, dmax, n = wall_profile(run)
            prof[run] = (z, y)
            for ref in refs:
                rmse, emax, yref = compare(z, y, ref)
                rows.append(dict(scenario=name, run=run, ref=ref, rmse=rmse, maxerr=emax,
                                 dTw_end=y[-1], ref_end=yref, dTwm=wm, dTmax=dmax))
            if q == 5:
                y18 = np.interp(18.0, z, y) * SIGMA_RATIO_FIG16
                rows.append(dict(scenario=name, run=run + " x4", ref="fig16 (t=720 s exp; sim)",
                                 dTw_end=y[-1] * SIGMA_RATIO_FIG16, **{"dT18_sigma4e-2": y18},
                                 dTwm=wm * SIGMA_RATIO_FIG16, dTmax=dmax * SIGMA_RATIO_FIG16))
    te, ye = np.loadtxt(os.path.join(DIG, "fig16_experiment.csv"), delimiter=",", skiprows=1, unpack=True)
    ts, ys = np.loadtxt(os.path.join(DIG, "fig16_simulation.csv"), delimiter=",", skiprows=1, unpack=True)
    print(f"Fig. 16 reference: experiment at t = {te[-1]:.1f} s: {ye[-1]:.2f} K; "
          f"Seki simulation at t ~ 700 s: {ys[-3:].mean():.2f} K")
    keys = ["scenario", "run", "ref", "rmse", "maxerr", "dTw_end", "ref_end", "dT18_sigma4e-2", "dTwm", "dTmax"]
    with open(os.path.join(HERE, "results_heat_path.csv"), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(str(r.get(k, "")) for k in keys) + "\n")
            print(" | ".join(f"{k}={r[k]:.4g}" if isinstance(r.get(k), float) else f"{k}={r.get(k)}"
                             for k in keys if k in r))

    # ---- figure, black-and-white line styles
    plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Serif", "mathtext.fontset": "dejavuserif"})
    fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.4))

    def dig(n):
        return np.loadtxt(os.path.join(DIG, n), delimiter=",", skiprows=1, unpack=True)

    for k, (q, ref, ttl) in enumerate([(10, "fig10a_t1500.csv", r"(a) $Q=10$ mL/h (Fig. 10a)"),
                                       (5, "fig11b_Q5.csv", r"(b) $Q=5$ mL/h (Fig. 11b)")]):
        zr, yr = dig(ref)
        ax[k].plot(zr[::6], yr[::6], "ko", mfc="none", ms=4, label="Seki & Tada (2024)")
        for name, pre, ls in SCEN:
            ax[k].plot(*prof[f"{pre}_s1e-2_Q{q}"], "k" + ls, lw=1.1, label=f"heat path: {name}")
        ax[k].set_xlim(0, 36)
        ax[k].set_ylim(0, 12)
        ax[k].set_xlabel("z [mm]")
        ax[k].set_ylabel(r"$\Delta T_w$ [K]")
        ax[k].set_title(ttl + r", $\sigma=10^{-2}$ S/m", fontsize=9)
    ax[0].legend(fontsize=7, frameon=False, loc="upper left")
    ax[2].plot(te, ye, "ks", mfc="none", ms=4, label="experiment")
    keep = (ts < 440) | (ts > 500)  # marker at t = 480 s hides the line
    ax[2].plot(ts[keep], ys[keep], "k-.", lw=1.0, label="Seki & Tada simulation")
    for name, pre, ls in SCEN:
        z, y = prof[f"{pre}_s1e-2_Q5"]
        v = np.interp(18.0, z, y) * SIGMA_RATIO_FIG16
        ax[2].axhline(v, color="k", ls=ls, lw=1.1, label=f"heat path {name} (steady): {v:.1f} K")
    ax[2].set_xlim(0, 720)
    ax[2].set_ylim(0, 45)
    ax[2].set_xlabel("t [s]")
    ax[2].set_ylabel(r"$\Delta T$ at $z=18$ mm [K]")
    ax[2].set_title(r"(c) $\sigma=4\times10^{-2}$ S/m, $Q=5$ mL/h (Fig. 16)", fontsize=9)
    ax[2].legend(fontsize=6.5, frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.63))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig04_seki_isi_yolu.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, "fig04_seki_isi_yolu.png"), dpi=600, bbox_inches="tight")


if __name__ == "__main__":
    main()
