"""Fig. 1 of the paper: device and computational domains (schematic, not to scale).
(a) plan view of the serpentine channel over the interdigitated electrode (IDE) array of Zhang et al. (2018);
(b) two-dimensional conjugate domain along the flow (glass slide, channel, PDMS lid as a series resistance);
(c) electrode unit cell across the fingers. Geometry values from kod/case_10_thermal_pilot/params_case10.py.
Output: sekil/fig_p01_schematic.(pdf|png), kod/case_17_paper_figures/params/Fig_1.json"""
import numpy as np
from matplotlib.patches import Rectangle, FancyArrowPatch
from _common import plt, WIDE, save, kaydet, raise_subscript_text, sub_ge_8pt
sub_ge_8pt()   # sub- and superscripts >= 8 pt (9 pt at 10 pt text)

fig = plt.figure(figsize=(WIDE, 5.8))
# (a) plan view
ax = fig.add_axes([0.02, 0.53, 0.44, 0.40])
ax.set_xlim(0, 10); ax.set_ylim(-0.6, 6.6); ax.axis("off")
ax.add_patch(Rectangle((2.2, 0.6), 5.6, 4.6, fc="0.88", ec="k", lw=0.6))           # IDE region
for i in range(14):
    x = 2.4 + 0.38 * i
    ax.add_patch(Rectangle((x, 0.6 if i % 2 else 0.9), 0.17, 4.3, fc="0.55", ec="none"))
xs = np.linspace(1.0, 9.0, 9)
path_x, path_y = [0.2], [5.6]
for i, x in enumerate(xs):
    path_x += [x, x]
    path_y += ([5.6, 0.3] if i % 2 == 0 else [0.3, 5.6])
path_x += [9.8]; path_y += [path_y[-1]]
ax.plot(path_x, path_y, color="k", lw=2.2, solid_capstyle="butt")
ax.annotate("", xy=(1.0, 5.9), xytext=(0.1, 5.9), arrowprops=dict(arrowstyle="->", lw=0.8))
ax.text(0.1, 6.0, "inlet, $Q$", va="bottom", fontsize=10)
ax.text(5.0, -0.25, "electrodes (heated length $L_e$)", ha="center", va="top", fontsize=10)
# (b) 2D conjugate domain along the flow
ax = fig.add_axes([0.52, 0.53, 0.46, 0.40])
ax.set_xlim(0, 10); ax.set_ylim(-0.3, 6.8); ax.axis("off")
ax.add_patch(Rectangle((0.5, 0.8), 9.0, 2.2, fc="0.85", ec="k", lw=0.6))           # glass
ax.add_patch(Rectangle((0.5, 3.0), 9.0, 0.7, fc="white", ec="k", lw=0.6))          # channel
ax.add_patch(Rectangle((2.2, 3.0), 5.2, 0.12, fc="k", ec="none"))                  # heated strip
ax.plot([0.5, 9.5], [4.2, 4.2], "k", lw=0.6, ls=(0, (3, 2)))
ax.text(5.0, 1.3, "glass slide, 1 mm", ha="center", fontsize=10)
ax.text(5.0, 4.3, "PDMS lid: series resistance $h_{top}$", ha="center", fontsize=10)
ax.text(5.0, 0.35, "outer path $h_{out}$: low, nominal, high", ha="center", fontsize=10)
ax.text(4.8, 2.2, "Joule source over $L_e$", ha="center", fontsize=10)
ax.annotate("", xy=(2.0, 3.35), xytext=(0.7, 3.35), arrowprops=dict(arrowstyle="->", lw=0.8))
ax.text(0.6, 5.3, "$x$: flow, $y$: height\nchannel 40 µm (not to scale)", fontsize=10)
ax.text(0.4, 3.1, "$T_0$", ha="right", fontsize=10)   # beside the channel inlet (the 9 pt subscript no longer fits above the box)
ax.annotate("", xy=(2.2, 2.85), xytext=(7.4, 2.85), arrowprops=dict(arrowstyle="<->", lw=0.6))
# (c) unit cell across the fingers
ax = fig.add_axes([0.20, 0.03, 0.60, 0.46])
ax.set_xlim(-1.5, 11.5); ax.set_ylim(-2.4, 11); ax.axis("off")
ax.add_patch(Rectangle((0, 0), 10, 10, fc="white", ec="k", lw=0.8))
ax.add_patch(Rectangle((0, -0.25), 2.5, 0.25, fc="k")); ax.add_patch(Rectangle((7.5, -0.25), 2.5, 0.25, fc="0.5"))
ax.text(1.25, -0.6, r"$\phi = V$", ha="center", va="top", fontsize=10)
ax.text(8.75, -0.6, r"$\phi = 0$", ha="center", va="top", fontsize=10)
ax.text(5.0, -0.6, "insulating gap", ha="center", va="top", fontsize=10)
ax.text(5.0, -2.0, "base at the local wall temperature, no slip", ha="center", va="top", fontsize=10)
ax.text(5.0, 10.3, "PDMS lid: adiabatic, no slip, insulating", ha="center", fontsize=10)
ax.text(-0.3, 5.0, "symmetry", rotation=90, ha="right", va="center", fontsize=10)
ax.text(10.3, 5.0, "symmetry", rotation=270, ha="left", va="center", fontsize=10)
for xx, yy in ((3.0, 2.0), (7.0, 2.0)):
    ax.add_patch(FancyArrowPatch((xx, yy), (5.0 + (xx - 5) * 0.2, 6.5), connectionstyle="arc3,rad=0.4",
                                 arrowstyle="->", mutation_scale=8, lw=0.6))
ax.text(5.0, 7.2, "electrothermal rolls", ha="center", fontsize=10)
ax.plot([0, 10], [4.0, 4.0], color="0.5", lw=0.6, ls=":")
ax.text(0.2, 3.85, "particle\nheight", ha="left", va="top", fontsize=10)
ax.text(0.1, 8.3, "40 µm × 40 µm\nfingers 20 µm, gaps 20 µm", fontsize=10)
for lab, xx, yy in (("(a)", 0.01, 0.985), ("(b)", 0.50, 0.985), ("(c)", 0.19, 0.50)):
    fig.text(xx, yy, lab, fontsize=10, fontweight="bold", va="top")
raise_subscript_text(fig)
save(fig, "fig_p01_schematic")
kaydet("Fig. 1", parametreler={"W_um": 200, "H_um": 40, "finger_um": 20, "gap_um": 20, "L_e_mm": 13.5,
                               "glass_mm": 1.0, "PDMS_mm": 5.0, "upstream_mm": 3.0, "downstream_mm": 5.0},
       alan="schematic, not to scale")
print("ok")
