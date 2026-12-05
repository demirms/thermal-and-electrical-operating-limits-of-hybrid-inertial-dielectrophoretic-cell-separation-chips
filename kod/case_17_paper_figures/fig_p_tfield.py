"""Temperature field of the two-dimensional conjugate section of the reference device, read from existing runs
(no new computation): (a) Q = 300 uL/min (kod/case_10_thermal_pilot/runs/mac_nom_M1), (b) Q = 100 uL/min
(kod/case_13_regime_stage2/runs/A_Q100_nom_M1); both 0.04 S/m, 27 Vpp, constant conductivity, nominal heat path.
The depth axis is piecewise scaled (glass 1 mm and channel 40 um shown with comparable height).
Output: sekil/fig_p_tfield.(pdf|png), kod/params/Fig_4.json"""
import os
import json
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib import cm, colors
from _common import plt, WIDE, save, kaydet, KOD
from _foam import read_field

T0 = 298.15
CASES = [("case_10_thermal_pilot", "mac_nom_M1", 300), ("case_13_regime_stage2", "A_Q100_nom_M1", 100)]
YG, YC = 1.0e-3, 1.04e-3          # glass top, channel top [m]


def ymap(y):
    """glass 0..1 mm -> 0..1; channel 1..1.04 mm -> 1..1.8; cap 1.04..1.05 mm -> 1.8..1.9"""
    y = np.asarray(y, float)
    return np.where(y <= YG, y / YG, np.where(y <= YC, 1 + (y - YG) / 40e-6 * 0.8, 1.8 + (y - YC) / 10e-6 * 0.1))


data, vmax = [], 0.0
for case, run, q in CASES:
    d = os.path.join(KOD, case, "runs", run)
    c = np.load(os.path.join(d, "cells.npy"))
    T = read_field(os.path.join(d, "final", "T"))
    p = json.load(open(os.path.join(d, "case_params.json")))
    data.append((c, T - T0, q, p))
    vmax = max(vmax, float((T - T0).max()))
fig, axs = plt.subplots(2, 1, figsize=(WIDE, 3.6), sharex=True)
norm = colors.Normalize(0.0, vmax)
for ax, (c, dT, q, p), lab in zip(axs, data, ("(a)", "(b)")):
    y0, y1 = ymap(c[:, 2]), ymap(c[:, 3])
    x0, x1 = c[:, 0] * 1e3, c[:, 1] * 1e3
    polys = np.stack([np.c_[x0, y0], np.c_[x1, y0], np.c_[x1, y1], np.c_[x0, y1]], axis=1)
    pc = PolyCollection(polys, array=dT, cmap="jet", norm=norm, edgecolors="face", linewidths=0)
    ax.add_collection(pc)
    for yy in (1.0, 1.8):
        ax.axhline(yy, color="k", lw=0.6)
    ax.axvline(3.0, color="k", lw=0.5, ls="--"); ax.axvline(16.5, color="k", lw=0.5, ls="--")
    ax.set_xlim(0, 21.5); ax.set_ylim(0, 1.9)
    ax.set_yticks([0, 0.5, 1.0, 1.4, 1.8]); ax.set_yticklabels(["0", "500", "1000", "1020", "1040"])
    ax.set_ylabel("height [µm]")
    ax.text(0.2, 0.45, "glass", color="w", fontsize=8)
    ax.text(0.2, 1.3, "channel", color="w", fontsize=8)
    ax.text(0.2, 1.97, "PDMS lid as series resistance", fontsize=8, va="bottom")
    ax.text(21.3, 0.12, f"{lab} Q = {q} µL/min, Pe = {58 if q == 100 else 174}", color="k", fontsize=8, ha="right", bbox=dict(fc="w", ec="none", alpha=0.75, pad=1.0))
axs[-1].set_xlabel("distance along the channel [mm]")
fig.subplots_adjust(left=0.10, right=0.86, top=0.94, bottom=0.12, hspace=0.25)
cax = fig.add_axes([0.88, 0.12, 0.02, 0.82])
cb = fig.colorbar(cm.ScalarMappable(norm=norm, cmap="jet"), cax=cax)
cb.set_label(r"temperature rise $\Delta T$ [K]")
save(fig, "fig_p_tfield")
out = {f"Q{q}": {"dTmax_K": float(dT.max()), "dT_out_fluid_max_K": float(dT[(c[:, 4] == 1) & (c[:, 1] >= 0.0215 - 1e-9)].max())}
       for c, dT, q, p in data}
json.dump(out, open(os.path.join(os.path.dirname(__file__), "tfield_values.json"), "w"), indent=1)
kaydet("Fig. 4", parametreler={"sigma_S_m": 0.04, "Vpp": 27, "Q_uLmin": [300, 100], "h_out_W_m2K": 63.53,
                                    "h_top_W_m2K": 7.8194, "L_e_mm": 13.5, "conductivity": "constant"},
       alan="existing runs case_10 mac_nom_M1 and case_13 A_Q100_nom_M1; no new computation")
print("ok", out)
