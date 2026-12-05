"""Fig. 6 of the paper: leave-one-out decomposition of the thermal mechanisms in the electrode unit cell
(kod/case_14_regime_stage2b/blockD_table.json) against the viscosity change at the bulk temperature (constant conductivity, 25 C inlet)
(kod/case_19_cht_v3_checks/j13_consistency_checks.json, m9_vogel_fall, theta_b at T0_25C: -12.09 %, -31.48 %). Markers (log axis): magnitude in per cent,
sign written next to the marker (bars replaced by markers); the missing 0.015 S/m value of the
last row is marked 'not computed' (no bulk-temperature value at 0.015 S/m); row names state the quantity
('vertical velocity at 16 um height'); tick labels without mathtext superscripts. The plotted arrays are printed below.
Output: sekil/fig_p04_mechanisms.(pdf|png), kod/params/Fig_6.json"""
import json
import os
import numpy as np
from _common import plt, WIDE, save, kaydet, KOD, plain_log_ticks

D = json.load(open(os.path.join(KOD, "case_14_regime_stage2b", "blockD_table.json")))
P = json.load(open(os.path.join(KOD, "case_19_cht_v3_checks", "j13_consistency_checks.json")))["m9_vogel_fall"]
levels = [("P2_27", "0.04 S/m, 27 Vpp"), ("P2_48", "0.04 S/m, 48 Vpp"), ("S15_48", "0.015 S/m, 48 Vpp")]
items = [("noSigEps", "dTmax", "$\\sigma(T),\\varepsilon(T)$: local temperature rise"),
         ("noSigEps", "FDEP_proxy", "$\\sigma(T),\\varepsilon(T)$: vertical DEP force"),
         ("noVisc", "uy16", "$\\mu(T)$: vertical velocity at 16 µm height"),
         ("noACET", "dTmax", "electrothermal flow: local temperature rise"),
         ("noBuoy", "uy16", "buoyancy: vertical velocity at 16 µm height")]
vals = {}
for key, _ in levels:
    vals[key] = [D[key]["loo_pct"][sw][q] for sw, q, _ in items]
# viscosity fall at the bulk temperature (theta_b, 25 C inlet, constant conductivity), recorded output of j13_consistency_checks.py
bulk = {"P2_27": 100 * P["27 Vpp"]["T0_25C"]["theta_b"], "P2_48": 100 * P["48 Vpp"]["T0_25C"]["theta_b"]}
fig, ax = plt.subplots(figsize=(WIDE, 3.9))
n = len(items) + 1
y = np.arange(n)[::-1]
marks = [("o", "k"), ("s", "0.55"), ("^", "white")]
for yy in y:
    ax.axhline(yy, color="0.85", lw=0.5, zorder=0)
plotted = {}
for j, (key, lab) in enumerate(levels):
    v = vals[key] + [bulk.get(key, np.nan)]
    mag = np.abs(np.array(v, float))
    yj = y + (1 - j) * 0.22
    plotted[key] = [float(m) for m in mag]
    ok = np.isfinite(mag) & (mag > 0)
    ax.plot(mag[ok], yj[ok], ls="none", marker=marks[j][0], ms=6, mfc=marks[j][1], mec="k", mew=0.8, label=lab,
            zorder=3)
    for yy, vv in zip(yj, v):
        if np.isfinite(vv):
            ax.text(max(abs(vv), 1.2e-6) * 1.6, yy, "+" if vv > 0 else "−", va="center", fontsize=9)
# no bulk-temperature value at 0.015 S/m: marked, not drawn
ax.text(1.0e-6 * 1.6, y[-1] + (1 - 2) * 0.22, "0.015 S/m: not computed", va="center",
        fontsize=8, style="italic", color="0.3")
ax.set_yticks(y)
ax.set_yticklabels([it[2] for it in items] + ["bulk heating: viscosity at bulk temperature"], fontsize=8)
ax.set_xscale("log")
ax.set_xlim(1e-6, 300)
ax.set_ylim(-0.6, n - 0.4)
plain_log_ticks(ax, which="x")
ax.set_xlabel("change when the mechanism is switched on [%]")
ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.35, 1.0), ncol=3, fontsize=8)
fig.tight_layout()
save(fig, "fig_p04_mechanisms")
kaydet("Fig. 6", parametreler={"levels": [l[1] for l in levels], "unit_cell_um": [40, 40], "particle_height_um": 16,
                               "alpha_sigma": 0.02, "alpha_eps": -0.004, "b_visc": 0.02, "f_Hz": 1e6},
       alan="electrode unit cell, base at the local wall temperature; bulk bar from the viscosity fall at the bulk temperature, Q = 300")
print(json.dumps(plotted, indent=1))
print(json.dumps(vals, indent=1), bulk)
