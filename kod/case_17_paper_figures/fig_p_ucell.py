"""Electrode unit cell at 0.04 S/m and 48 Vpp, electrothermal force on, read from an existing run (no new
computation; kod/case_14_regime_stage2b/runs/D_P2_48_full): (a) velocity magnitude with streamlines,
(b) local temperature rise above the wall value. The run with the electrothermal force off (D_P2_48_noACET) is
read only for its maximum speed (buoyancy only, below 1e-9 m/s, at round-off level; not plotted).
Output: sekil/fig_p_ucell.(pdf|png), kod/params/Fig_5.json, ucell_values.json"""
import os
import json
import numpy as np
from scipy.interpolate import griddata
from _common import plt, WIDE, save, kaydet, KOD
from _foam import read_field

RUNS = os.path.join(KOD, "case_14_regime_stage2b", "runs")
T0 = 298.15
d = os.path.join(RUNS, "D_P2_48_full")
C = read_field(os.path.join(d, "0", "C"))
U = read_field(os.path.join(d, "final", "U"))
T = read_field(os.path.join(d, "final", "T"))
x, y = C[:, 0] * 1e6, C[:, 1] * 1e6
um = np.linalg.norm(U[:, :2], axis=1)
xi = np.linspace(x.min(), x.max(), 200); yi = np.linspace(y.min(), y.max(), 200)
X, Y = np.meshgrid(xi, yi)
UX = griddata((x, y), U[:, 0], (X, Y), method="linear")
UY = griddata((x, y), U[:, 1], (X, Y), method="linear")
TT = griddata((x, y), T - T0, (X, Y), method="linear")
fig, axs = plt.subplots(1, 2, figsize=(WIDE, 3.0))
pcm = axs[0].pcolormesh(X, Y, np.hypot(UX, UY) * 1e6, cmap="jet", shading="auto", rasterized=True)
axs[0].streamplot(xi, yi, np.nan_to_num(UX), np.nan_to_num(UY), color="0.2", linewidth=0.5, density=1.1, arrowsize=0.6)
cb = fig.colorbar(pcm, ax=axs[0], fraction=0.046, pad=0.03); cb.set_label("|u| [µm/s]")
pct = axs[1].pcolormesh(X, Y, TT, cmap="jet", shading="auto", rasterized=True)
cs = axs[1].contour(X, Y, TT, levels=8, colors="k", linewidths=0.4)
cb = fig.colorbar(pct, ax=axs[1], fraction=0.046, pad=0.03); cb.set_label("local rise above the base [K]")
for ax, lab, col in zip(axs, ("(a)", "(b)"), ("w", "w")):
    ax.plot([x.min(), 10], [0.2, 0.2], color="0.75", lw=3, solid_capstyle="butt")
    ax.plot([30, x.max()], [0.2, 0.2], color="0.75", lw=3, solid_capstyle="butt")
    ax.axhline(16, color="k", lw=0.6, ls=":")
    ax.set_xlim(x.min(), x.max()); ax.set_ylim(0, y.max()); ax.set_aspect("equal")
    ax.set_xlabel(r"$x$ [µm]")
    ax.text(0.03, 0.92, lab, transform=ax.transAxes, color=col, fontsize=8)
axs[0].set_ylabel(r"$y$ [µm]")
fig.tight_layout()
save(fig, "fig_p_ucell")
d2 = os.path.join(RUNS, "D_P2_48_noACET")
U2 = read_field(os.path.join(d2, "final", "U"))
vals = {"Umax_acet_on_m_s": float(um.max()), "Umax_acet_off_m_s": float(np.linalg.norm(U2[:, :2], axis=1).max()),
        "dT_min_K": float((T - T0).min()), "dT_max_K": float((T - T0).max())}
json.dump(vals, open(os.path.join(os.path.dirname(__file__), "ucell_values.json"), "w"), indent=1)
kaydet("Fig. 5", parametreler={"sigma_S_m": 0.04, "Vpp": 48, "f_Hz": 1e6, "cell_um": [40, 40], "acet": "on",
                                   "particle_height_um": 16},
       alan="existing run case_14 D_P2_48_full; no new computation")
print("ok", vals)
