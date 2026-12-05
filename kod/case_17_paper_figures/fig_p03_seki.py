"""Fig. 3 of the paper: coverage test of the thermal model against Seki and Tada (2024), redrawn from the
heat-path runs of kod/case_02b_seki2024_cht (functions of post_case02b.py; no new run). Two-column width, 8 pt.
Output: sekil/fig_p03_seki.(pdf|png), params/Fig_3.json"""
import os
import sys
import numpy as np
from _common import plt, WIDE, save, kaydet, KOD, raise_subscript_text, sub_ge_8pt
sub_ge_8pt()   # sub- and superscripts >= 8 pt (9 pt text)

sys.path.insert(0, os.path.join(KOD, "case_02b_seki2024_cht"))
from post_case02b import wall_profile, DIG  # noqa: E402

SCEN = [("low", "HP_low", "-"), ("nominal", "HP_nom", "--"), ("high", "HP_high", ":")]
fig, ax = plt.subplots(1, 3, figsize=(WIDE, 2.9))


def dig(n):
    return np.loadtxt(os.path.join(DIG, n), delimiter=",", skiprows=1, unpack=True)


prof = {}
for name, pre, _ in SCEN:
    for q in (10, 5):
        z, y, wm, dmax, n = wall_profile(f"{pre}_s1e-2_Q{q}")
        prof[(pre, q)] = (z, y)
for k, (q, ref, lab) in enumerate([(10, "fig10a_t1500.csv", "(a)"), (5, "fig11b_Q5.csv", "(b)")]):
    zr, yr = dig(ref)
    ax[k].plot(zr[::6], yr[::6], "ko", mfc="none", ms=3.5, label="measured")
    for name, pre, ls in SCEN:
        ax[k].plot(*prof[(pre, q)], "k" + ls, lw=1.0, label=f"heat path {name}")
    ax[k].set_xlim(0, 36); ax[k].set_ylim(0, 12)
    ax[k].set_xlabel(r"$z$ [mm]"); ax[k].set_ylabel(r"$\Delta T_w$ [K]")
    ax[k].text(1, 11, lab, fontsize=8)
te, ye = dig("fig16_experiment.csv")
ax[2].plot(te, ye, "ks", mfc="none", ms=3.5)
for name, pre, ls in SCEN:
    z, y = prof[(pre, 5)]
    ax[2].axhline(np.interp(18.0, z, y) * 4.0, color="k", ls=ls, lw=1.0)
ax[2].set_xlim(0, 720); ax[2].set_ylim(0, 45)
ax[2].set_xlabel(r"$t$ [s]"); ax[2].set_ylabel(r"$\Delta T$ at $z$ = 18 mm [K]")
ax[2].text(20, 41, "(c)", fontsize=8)
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, frameon=False, fontsize=8)
fig.tight_layout(rect=(0, 0.10, 1, 1))
raise_subscript_text(fig, 9)
save(fig, "fig_p03_seki")
kaydet("Fig. 3", parametreler={"sigma_S_m": [0.01, 0.04], "Q_mL_h": [10, 5], "h_out_W_m2K": [61.27, 63.53, 1236],
                               "channel_length_mm": 36},
       alan="Seki and Tada (2024) device; (c) uses linearity in sigma (x4)")
print("ok")
