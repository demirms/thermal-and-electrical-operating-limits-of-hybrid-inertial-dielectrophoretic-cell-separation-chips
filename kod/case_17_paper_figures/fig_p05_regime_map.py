"""Fig. 7 of the paper: regime map in the (bulk thermal load, thermal Peclet number) plane, drawn from
kod/case_15_result_map/result_map_case15.json (no new computation; data-driven: re-run after the map is updated).
Two panels of half the page width each, (a) thresholds, field limits and validity limits, (b) operating points by
electrical conductivity and bead experiments; every marker and the bead stars (Pe = 174) sit at their own Pe. Every
threshold is drawn over 100-600 uL/min in one style, with the 3D range of the threshold as a bar at each flow rate;
the rms field-limit line is dashed (5, 2.5) with its own key entry, in the plot and in the key. Each key sits directly
under its panel in one column; panel letters only inside the plot area; key lettering 8 pt at the printed width of
170 mm (figure width 6.69 in printed 1:1).
Output: sekil/fig_p05_regime_map.(pdf|png), kod/params/Fig_7.json"""
import json
import os
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from _common import plt, WIDE, save, kaydet, KOD, plain_log_ticks, raise_subscript_text, sub_ge_8pt
sub_ge_8pt()   # sub- and superscripts >= 8 pt (9 pt at 10 pt text)

R = json.load(open(os.path.join(KOD, "case_15_result_map", "result_map_case15.json")))
C = R["curves"]
QS = ("100", "300", "600")
PE = np.array([R["Pe"][q] for q in QS])
H = float(os.environ.get('FIG7_H', 3.95))
fig = plt.figure(figsize=(WIDE, H))
PW, PH, TOP = 2.55, 1.52, 0.22        # panel width / height / top margin [in]
XS = (0.46, 3.80)               # left edges of panels (a), (b), (c) [in]


def pan(i, **kw):
    return fig.add_axes([XS[i] / WIDE, 1 - (TOP + PH) / H, PW / WIDE, PH / H], **kw)


ax = pan(0)
axp = pan(1, sharey=ax)
XL = (6e-3, 3e3)
YL = (42, 900)


# the Q = 600 segment is grey only while the map holds no conductivity-gain point of its own for Q = 600
#
G600 = any(k.endswith("_600") for k in R["gain_points"])


def line(name, **kw):
    x = np.array([C[name][q] for q in QS])
    if G600:
        ax.plot(x, PE, **kw)
        return
    ax.plot(x[:2], PE[:2], **kw)
    kw2 = dict(kw)
    kw2["color"] = "0.45"
    ax.plot(x[1:], PE[1:], **kw2)


x37 = np.minimum([C["valid_in37_exp"][q] for q in QS], [C["valid_in37_lin"][q] for q in QS])
x25 = np.minimum([C["valid_in25_exp"][q] for q in QS], [C["valid_in25_lin"][q] for q in QS])
for a in (ax, axp):
    a.fill_betweenx(PE, x25, 1e4, color="0.60", lw=0, zorder=0)
    a.fill_betweenx(PE, x37, x25, color="0.78", lw=0, zorder=0)
# panel (a): thresholds
line("dT5K", color="k", lw=1.6, ls="-")
line("CEM43_1min_in37", color="k", lw=1.0, ls="--")
line("CEM43_1min_in25", color="k", lw=1.0, ls=(0, (6, 2, 1, 2)))
line("ACET01_5um", color="0.25", lw=1.4, ls=":")
line("ACET01_13um", color="0.40", lw=1.2, ls=(0, (1, 3)))
for q in ("100", "300", "600"):
    for nm in ("dT5K", "CEM43_1min_in37", "CEM43_1min_in25"):
        lo, hi = C[nm + "_3Dbar"][q]
        ax.plot([lo, hi], [R["Pe"][q]] * 2, color="0.45", lw=3.5, solid_capstyle="butt", zorder=2)
pe_line = np.array([45.0, 450.0])
RMS_LS = (0, (5, 2.5))   # dashed
E = C["electric_ThetaPe"]
for s in ("0.00015", "0.015", "0.04", "0.14"):
    ax.plot(E[s]["ThetaPe_peak"] / pe_line, pe_line, color="k", lw=0.5, ls="-")
    ax.plot(E[s]["ThetaPe_rms"] / pe_line, pe_line, color="k", lw=0.6, ls=RMS_LS)
# panel (b): working points
mk = {0.00015: "o", 0.015: "s", 0.04: "D", 0.14: "^", 0.4: "v", 1.54: "p"}
fills = {"valid_both": "k", "valid_25_only": "0.45", "not_applicable": "white"}
for z in R["points"]["published"]["zhang2018"]:
    axp.errorbar(z["Theta_b"], z["Pe"], xerr=[[0], [z["Theta_b_Le50"] - z["Theta_b"]]], fmt="*", ms=11,
                 mfc="white", mec="k", mew=0.8, ecolor="k", elinewidth=0.7, capsize=2, zorder=3)
for p in R["points"]["zhang_grid"]:
    axp.plot(p["Theta_b"], p["Pe"], marker=mk[p["sigma"]], ms=4.5, mfc=fills[p["flag"]], mec="k", mew=0.6, ls="none",
             zorder=5)
dT = C["dT5K"]
x5 = np.array([dT[q] for q in QS])
axp.plot(x5, PE, color="0.4", lw=1.0, ls="-", zorder=1)
for a in (ax, axp):
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlim(*XL); a.set_ylim(*YL)
    a.set_yticks([60, 100, 200, 300]); a.yaxis.set_minor_formatter(plt.NullFormatter())
    a.set_yticklabels(["60", "100", "200", "300"])
ax.set_ylabel("thermal Péclet number $Pe$", fontsize=8, labelpad=1)
plain_log_ticks(ax, axp, which="x")
for x_, l in zip(XS, ("(a)", "(b)")):
    fig.text(x_ / WIDE, 1 - (TOP - 0.03) / H, l, fontsize=9, fontweight="bold", va="bottom")

XLAB = r"bulk thermal load $\Theta_b$ [K]"
for x_ in XS:
    fig.text((x_ + PW / 2) / WIDE, 1 - (TOP + PH + 0.27) / H, XLAB, fontsize=8, ha="center", va="top")
KTOP = TOP + PH + 0.47
LK = dict(loc="upper left", fontsize=8, frameon=False, ncol=1, borderaxespad=0, alignment="left",
          title_fontsize=8, handlelength=2.0, handletextpad=0.5, labelspacing=0.08, borderpad=0)


def key(x_in, top_in, handles, labels, title, **kw):
    d = dict(LK)
    d.update(kw)
    fig.add_artist(fig.legend(handles, labels, bbox_to_anchor=(x_in / WIDE, 1 - top_in / H), title=title, **d))


nul = Line2D([], [], lw=0, marker="none")
l1 = ["5 K peak rise", "dose 1 min at 43 °C, 37 °C inlet", "dose 1 min at 43 °C, 25 °C inlet",
      "flow ratio 0.1, 5 µm", "flow ratio 0.1, 13 µm", "3D band",
      "2 kV/cm, peak reading", "2 kV/cm, rms reading",
      "field-limit lines left to right:\n1.5×10⁻⁴, 0.015, 0.04, 0.14 S/m",
      "light shade: beyond validity, 37 °C inlet only", "dark shade: beyond validity, both inlets"]
h1 = [Line2D([], [], color="k", lw=1.6, ls="-"), Line2D([], [], color="k", lw=1.0, ls="--"),
      Line2D([], [], color="k", lw=1.0, ls=(0, (6, 2, 1, 2))), Line2D([], [], color="0.25", lw=1.4, ls=":"),
      Line2D([], [], color="0.40", lw=1.2, ls=(0, (1, 3))), Line2D([], [], color="0.45", lw=3.5),
      Line2D([], [], color="k", lw=0.5, ls="-"), Line2D([], [], color="k", lw=0.6, ls=RMS_LS), nul,
      Patch(fc="0.78", ec="none"), Patch(fc="0.60", ec="none")]
# the Q = 600 segment is grey and 'not checked' as long as the map holds no conductivity-gain point for Q = 600
if not G600:
    h1.insert(5, Line2D([], [], color="0.45", lw=1.6))
    l1.insert(5, "grey: Q = 600 µL/min not checked")
key(0.02, KTOP, h1, l1, "(a) thresholds, field limits, validity")
labs = {0.00015: "1.5×10⁻⁴", 0.015: "0.015", 0.04: "0.04", 0.14: "0.14", 0.4: "0.4", 1.54: "1.54"}
hs = [Line2D([], [], marker=mk[s_], ls="none", mfc="white", mec="k", ms=4.5, label=labs[s_]) for s_ in mk]
key(XS[1] - 0.44, KTOP, hs, [h.get_label() for h in hs], "(b) shape: conductivity [S/m]", ncol=3,
    columnspacing=0.8, handlelength=1.0)
hf = [Line2D([], [], marker="o", ls="none", mfc="k", mec="k", ms=4.5),
      Line2D([], [], marker="o", ls="none", mfc="0.45", mec="k", ms=4.5),
      Line2D([], [], marker="o", ls="none", mfc="white", mec="k", ms=4.5),
      Line2D([], [], marker="*", ls="none", mfc="white", mec="k", ms=10),
      Line2D([], [], color="0.4", lw=1.0)]
lf = ["fill: valid, both inlets", "fill: valid, 25 °C inlet only", "fill: beyond validity limit",
      "bead experiments [1]", "maximum temperature rise 5 K"]
key(XS[1] - 0.44, KTOP + float(os.environ.get('FIG7_DK', 0.46)), hf, lf, None, handlelength=1.4)

raise_subscript_text(fig)
# extent check of the keys (inches from the figure bottom; must stay >= 0) and smallest text size
fig.canvas.draw()
_rr = fig.canvas.get_renderer()
_legs = [a for a in fig.artists if hasattr(a, "get_texts")]
print("key bottoms [in]:", [round(l.get_window_extent(_rr).y0 / fig.dpi, 3) for l in _legs])
print("key tops/bottoms pairs [in]:", [(round(l.get_window_extent(_rr).y1 / fig.dpi, 3), round(l.get_window_extent(_rr).y0 / fig.dpi, 3)) for l in _legs])
print("min key font [pt]:", min(t.get_fontsize() for l in _legs for t in l.get_texts()))
save(fig, "fig_p05_regime_map")
kaydet("Fig. 7", parametreler={"Q_uLmin": [100, 300, 600], "Pe": [R["Pe"][q] for q in QS], "L_e_mm": 13.5,
                               "L_e_bar_mm": 50, "f_Hz": 1e6, "thresholds": "5 K; CEM43 1 min; ratio 0.1; 60 C",
                               "E_lim_kV_cm": 2.0},
       alan="Zhang et al. (2018) device; Pe 58-349; Q = 600 with its own 2D conductivity gain, 3D band at all three flow rates")
print("ok")
