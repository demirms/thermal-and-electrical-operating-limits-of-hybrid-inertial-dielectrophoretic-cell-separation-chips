"""Fig. 9 of the paper: (a) heated fraction phi = Delta T / Theta_b against the inverse Graetz number
Gz^-1 = L_e/(Pe H), with the line phi = 1 (limit of the mixture-mean value; local values may exceed it), and (b) published
devices in the Theta_b-Pe plane. Drawn from kod/case_15_result_map/phi_collapse_case15.json. Two panels side by side
(170 mm), a marker key under each panel naming every marker type; key text "this device, 3D, single channel" / "flanked
leg"; 3D points at Q = 600 uL/min are read from the data file. The small horizontal shifts of the config-b 3D markers
(x 1.04) and of the Seki local-measurement markers (x 1.06) keep coincident markers visible and are stated in the caption.
Output: sekil/fig_p07_phi.(pdf|png), kod/params/Fig_9.json"""
import json
import os
from matplotlib.lines import Line2D
from _common import plt, WIDE, save, kaydet, KOD, plain_log_ticks, raise_subscript_text, sub_ge_8pt
sub_ge_8pt()   # sub- and superscripts >= 8 pt (9 pt at 10 pt text)

D = json.load(open(os.path.join(KOD, "case_15_result_map", "phi_collapse_case15.json")))
H = 3.85  # figure height in inches; key lettering 8 pt (printed 1:1 at 170 mm)
R = json.load(open(os.path.join(KOD, "case_15_result_map", "result_map_case15.json")))
fig = plt.figure(figsize=(WIDE, H))
PH, TOP = 1.62, 0.22
XS = (0.62, 3.95); PW = 2.55
ax = fig.add_axes([XS[0] / WIDE, 1 - (TOP + PH) / H, PW / WIDE, PH / H])
axb = fig.add_axes([XS[1] / WIDE, 1 - (TOP + PH) / H, PW / WIDE, PH / H])
drawn = {"zhang2D": [], "zhang3D": [], "seki_mix": [], "seki_loc": [], "dr_meas": [], "dr_model": []}
for r in D["zhang2D"]:
    m = {100.0: "o", 300.0: "s", 600.0: "D"}[r["Q"]]
    ax.plot(r["x"], r["phi_mix"], marker="P" if r["Le_mm"] == 50.0 else m, ms=4, mfc="k", mec="k", ls="none")
    drawn["zhang2D"].append((r["x"], r["phi_mix"]))
for r in D["zhang3D"]:
    xx = r["x"] * (1.04 if r["config"] == "b" else 1.0)
    ax.plot(xx, r["phi_mix"], marker="o", ms=4, mfc="0.45" if r["config"] == "b" else "white", mec="k", ls="none")
    drawn["zhang3D"].append((xx, r["phi_mix"]))
seen = set()
for r in D["seki2024"]:
    ax.plot(r["x"], r["phi_mix"], marker="X", ms=5, mfc="k", mec="k", ls="none")
    drawn["seki_mix"].append((r["x"], r["phi_mix"]))
    if r["x"] not in seen:
        ax.plot(r["x"] * 1.06, r["phi_local_meas"], marker="x", ms=6, color="k", ls="none")
        drawn["seki_loc"].append((r["x"] * 1.06, r["phi_local_meas"]))
        seen.add(r["x"])
dr = D["delrosal2013_qualitative"]
ax.plot([d["x"] for d in dr["fig4_500Vcm"]], [d["phi_local_meas"] for d in dr["fig4_500Vcm"]], marker="h", ms=4,
        mfc="white", mec="k", ls="-", lw=0.5, color="0.4")
ax.plot([d["x"] for d in dr["this_model_800Vcm"]], [d["phi_local_model"] for d in dr["this_model_800Vcm"]],
        marker="h", ms=4, mfc="k", mec="k", ls="none")
drawn["dr_meas"] = [(d["x"], d["phi_local_meas"]) for d in dr["fig4_500Vcm"]]
drawn["dr_model"] = [(d["x"], d["phi_local_model"]) for d in dr["this_model_800Vcm"]]
ax.axhline(1.0, color="0.4", lw=0.6, ls="--", zorder=0)
ax.text(1.05e3, 1.08, r"$\varphi$ = 1", fontsize=8, ha="right", va="bottom", color="0.25")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(0.7, 1.2e3); ax.set_ylim(1e-2, 2.5)
plain_log_ticks(ax)
ax.set_xlabel(r"$Gz^{-1} = L_e/(Pe\,H)$", fontsize=8)
ax.set_ylabel(r"$\varphi = \Delta T/\Theta_b$")


def k(marker, fc, label, ms=4, **kw):
    return Line2D([], [], ls="none", marker=marker, ms=ms, mfc=fc, mec="k", mew=0.7, label=label, color="k", **kw)


h = [k("o", "k", "this device, 2D, $Q$ = 100 µL/min"), k("s", "k", "this device, 2D, $Q$ = 300 µL/min"),
     k("D", "k", "this device, 2D, $Q$ = 600 µL/min"), k("P", "k", "this device, 2D, 50 mm heated length"),
     k("o", "white", "this device, 3D, single channel"), k("o", "0.45", "this device, 3D, flanked leg"),
     k("X", "k", "Seki and Tada, model, mixed-mean", ms=5), k("x", "k", "Seki and Tada, measured, local", ms=6),
     k("h", "white", "del Rosal et al., measured, local"), k("h", "k", "del Rosal et al., model, 800 V/cm")]
KTOP = TOP + PH + 0.47
LK = dict(loc="upper left", fontsize=8, frameon=False, ncol=1, borderaxespad=0, alignment="left",
          title_fontsize=8, handlelength=1.6, handletextpad=0.5, labelspacing=0.08, borderpad=0)
fig.add_artist(fig.legend(handles=h, bbox_to_anchor=(0.02 / WIDE, 1 - KTOP / H), title="(a) heated fraction", **LK))
XL = (6e-3, 3e3)
# panel (c): published
pub = R["points"]["published"]
for z in pub["zhang2018"]:
    axb.errorbar(z["Theta_b"], z["Pe"], xerr=[[0], [z["Theta_b_Le50"] - z["Theta_b"]]], fmt="*", ms=8,
                 mfc="white", mec="k", ecolor="k", elinewidth=0.7, capsize=2)
for s_ in pub["seki2024"]:
    axb.plot(s_["Theta_b"], s_["Pe"], marker="X", ms=5, mfc="0.45" if s_["sigma"] == 0.04 else "k", mec="k", ls="none")
d5 = [d for d in pub["delrosal2013_qualitative"] if d["E"] == 500]
d8 = [d for d in pub["delrosal2013_qualitative"] if d["E"] == 800]
axb.plot([d["Theta_b"] for d in d5], [d["Pe_wide"] for d in d5], marker="h", ms=3.5, mfc="white", mec="k",
         ls="-", lw=0.5, color="0.4")
axb.plot([d["Theta_b"] for d in d8], [d["Pe_wide"] for d in d8], marker="h", ms=4, mfc="0.45", mec="k", ls="none")
axb.add_patch(plt.Rectangle((XL[0], R["Pe"]["100"]), XL[1], R["Pe"]["600"] - R["Pe"]["100"], color="0.75", lw=0, zorder=0))
axb.set_xscale("log"); axb.set_yscale("log")
axb.set_xlim(*XL); axb.set_ylim(0.15, 600)
plain_log_ticks(axb)
axb.set_ylabel("thermal Péclet number $Pe$", fontsize=8, labelpad=1)
axb.set_xlabel(r"bulk thermal load $\Theta_b$ [K]", fontsize=8)
from matplotlib.patches import Patch
h3 = [Patch(fc="0.75", ec="none"), Line2D([], [], marker="*", ls="none", mfc="white", mec="k", ms=8),
      Line2D([], [], marker="h", ls="-", lw=0.5, color="0.4", mfc="white", mec="k", ms=3.5),
      Line2D([], [], marker="h", ls="none", mfc="0.45", mec="k", ms=4),
      Line2D([], [], marker="X", ls="none", mfc="k", mec="k", ms=5),
      Line2D([], [], marker="X", ls="none", mfc="0.45", mec="k", ms=5)]
l3 = ["range of the present map", "bead experiments [1]", "del Rosal et al., 500 V/cm (qualitative)",
      "del Rosal et al., 800 V/cm (qualitative)", "Seki and Tada, 0.01 S/m", "Seki and Tada, 0.04 S/m"]
fig.add_artist(fig.legend(h3, l3, bbox_to_anchor=((XS[1] - 0.50) / WIDE, 1 - KTOP / H),
                          title="(b) published conditions", **LK))
for x_, l in zip(XS, ("(a)", "(b)")):
    fig.text((x_ - 0.5) / WIDE, 1 - (TOP - 0.03) / H, l, fontsize=9, fontweight="bold", va="bottom")
raise_subscript_text(fig)
fig.canvas.draw()
_rr = fig.canvas.get_renderer()
_legs = [a for a in fig.artists if hasattr(a, "get_texts")]
print("key extents [in] (x0, y0, x1, y1):", [tuple(round(v / fig.dpi, 3) for v in l.get_window_extent(_rr).extents) for l in _legs])
print("min key font [pt]:", min(t.get_fontsize() for l in _legs for t in l.get_texts()))
save(fig, "fig_p07_phi")
kaydet("Fig. 9", parametreler={"H_m": 40e-6, "L_e_mm": [13.5, 50], "heat_paths": "low/nominal/high"},
       alan="this device 2D and 3D (Q = 100, 300, 600); Seki and Tada (2024) model and measurement; "
            "del Rosal et al. (2013) qualitative")
print(json.dumps(drawn))
print("ok")
