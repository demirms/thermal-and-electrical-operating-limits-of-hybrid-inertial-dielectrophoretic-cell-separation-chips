"""Closed form of the field-limit/heating crossover and its electrode-length band (division only, no new run).
Closed form (map construction of kod/case_15_result_map/map_result_case15.py):
  Theta_b = J sigma V_rms^2 W L_e / (H rho c_p Q),  Delta T_max = r(Pe) g(Theta_b) Theta_b
  sigma_x = Delta T* rho c_p Q H / (r g J W L_e V_lim,rms^2),   g evaluated on the 5 K line.
Checks the closed form against result_map_case15.json (sigma_cross_field_vs_dT5K) and divides the band by
50/13.5 for the long-path reading of the heated length (r and g held at their 13.5 mm values).
The field limit V_lim has one definition, the x-average rms field (sqrt of the x-mean
of |E|^2) at 11 um per Vpp on the finest unit-cell mesh, rms reading 2 kV/cm and peak reading 2 kV/cm / sqrt 2
(kod/case_19_cht_v3_checks/j12_field_height_crossover.json). A second band gives the limit at the no-field equilibrium
height of the 5 um particle (thin lines). The map carries the same V_lim and the Q = 600 gain of its own runs, so the map
check uses vpk / vrm. One band is drawn over 100-600 uL/min (Q = 600 has its own 3D runs).
Output: crossover_band.json, sekil/fig_p06_crossover.(pdf|png) (with the height band),
sekil/fig_p06_crossover_tek.(pdf|png) (without it), kod/params/Fig_8.json"""
import json
import math
import os
import numpy as np
from _common import plt, NARROW, save, kaydet, KOD, HERE, raise_subscript_text, sub_ge_8pt
sub_ge_8pt()   # sub- and superscripts >= 8 pt (9 pt text)

RM = json.load(open(os.path.join(KOD, "case_15_result_map", "result_map_case15.json")))
PL = json.load(open(os.path.join(KOD, "case_11_regime_plan", "plan_regime_case11.json")))
RHO, CP, H, W, LE, J = 1000.0, 4184.0, 40e-6, 200e-6, 13.5e-3, 0.4979372732812598
LE_LONG = 50e-3
DT_STAR = 5.0
out = {"closed_form": {}, "band": {}, "check": {}}
J12 = json.load(open(os.path.join(KOD, "case_19_cht_v3_checks", "j12_field_height_crossover.json")))
HB = "zA0_5um"                                         # height of the second band (5 um particle, no field)
vpk = J12["V_lim_Vpp"]["11"]["avg"]["peak_reading"]    # Vpp, peak reading (lower)
vrm = J12["V_lim_Vpp"]["11"]["avg"]["rms_reading"]     # Vpp, rms reading (upper)
vpk_h = J12["V_lim_Vpp"][HB]["avg"]["peak_reading"]
vrm_h = J12["V_lim_Vpp"][HB]["avg"]["rms_reading"]
vpk_v1 = PL["electrical_boundary_Vpp"]["2kVcm_peak"][0]   # v1 voltages, still used by the map
vrm_v1 = PL["electrical_boundary_Vpp"]["2kVcm_rms"][1]
out["band_height"] = {}
for q in (100, 300, 600):
    Q = q * 1e-9 / 60.0
    th5 = RM["curves"]["dT5K"][str(q)]
    r = RM["r2D"][str(q)]
    g = DT_STAR / (r * th5)
    res = {}
    def sxf(vpp):
        vr = vpp / (2 * math.sqrt(2))
        return DT_STAR * RHO * CP * Q * H / (r * g * J * W * LE * vr ** 2)
    for lab, vpp, v1 in (("peak", vpk, vpk_v1), ("rms", vrm, vrm_v1)):
        res[lab] = sxf(vpp)
        out["check"][f"{q}_{lab}"] = sxf(vpp) / RM["sigma_cross_field_vs_dT5K"][str(q)][lab] - 1.0
    out["band_height"][str(q)] = dict(height_um=J12["heights_um"][HB], Le_13p5=[sxf(vrm_h), sxf(vpk_h)])
    out["closed_form"][str(q)] = dict(r=r, g=g, sigma_x_rms=res["rms"], sigma_x_peak=res["peak"])
    out["band"][str(q)] = dict(Le_13p5=[res["rms"], res["peak"]],
                               Le_50=[res["rms"] * LE / LE_LONG, res["peak"] * LE / LE_LONG])
out["Le_factor"] = LE_LONG / LE
out["V_lim_Vpp"] = dict(peak_reading=vpk, rms_reading=vrm, definition="x-average rms field at 11 um, j12")
out["V_lim_Vpp_height_band"] = dict(height_um=J12["heights_um"][HB], peak_reading=vpk_h, rms_reading=vrm_h)
out["V_lim_Vpp_v1"] = dict(peak_reading=vpk_v1, rms_reading=vrm_v1)
json.dump(out, open(os.path.join(HERE, "crossover_band.json"), "w"), indent=1)
print(json.dumps(out, indent=1))

from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter  # noqa: E402
qs = np.array([100, 300, 600])
lo = np.array([out["band"][str(q)]["Le_13p5"][0] for q in qs])
hi = np.array([out["band"][str(q)]["Le_13p5"][1] for q in qs])
lo50 = np.array([out["band"][str(q)]["Le_50"][0] for q in qs])
hi50 = np.array([out["band"][str(q)]["Le_50"][1] for q in qs])
loh = np.array([out["band_height"][str(q)]["Le_13p5"][0] for q in qs])
hih = np.array([out["band_height"][str(q)]["Le_13p5"][1] for q in qs])


def draw(name, height_band):
    fig, ax = plt.subplots(figsize=(NARROW, 2.7))
    ax.fill_between(qs, lo, hi, color="0.75", lw=0)   # one band over 100-600, no hatched (unscanned) part
    ax.plot(qs, lo, "k-o", ms=3, lw=0.8)
    ax.plot(qs, hi, "k-s", ms=3, lw=0.8)
    if height_band:
        ax.plot(qs, loh, "k-", lw=0.4)
        ax.plot(qs, hih, "k-", lw=0.4)
    ax.plot(qs, lo50, "k:", lw=0.8)
    ax.plot(qs, hi50, "k:", lw=0.8)
    for s in (0.04, 0.015):
        ax.axhline(s, color="0.3", lw=0.6, ls="--")
        ax.text(1.02, s, f"{s:g} S/m", transform=ax.get_yaxis_transform(), fontsize=8, va="center", ha="left")
    ax.text(150, 0.075, "heating first", fontsize=8, ha="center")
    ax.text(420, 0.0026, "field limit first", fontsize=8, ha="center")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(90, 660); ax.set_ylim(1.7e-3, 0.11)
    ax.xaxis.set_major_locator(FixedLocator([100, 300, 600]))
    ax.xaxis.set_major_formatter(FixedFormatter(["100", "300", "600"]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r"$Q$ [µL/min]")
    ax.set_ylabel(r"$\sigma_\times$ [S/m]")
    fig.subplots_adjust(left=0.22, right=0.80, bottom=0.15, top=0.97)
    ax.tick_params(axis="y", labelsize=9)   # log tick labels hold mathtext exponents
    raise_subscript_text(fig, 9)
    save(fig, name)
    plt.close(fig)


draw("fig_p06_crossover", True)
draw("fig_p06_crossover_tek", False)
kaydet("Fig. 8", parametreler=dict(DeltaT_star_K=DT_STAR, J=J, W_m=W, H_m=H, L_e_m=LE, L_e_long_m=LE_LONG,
                                   rho=RHO, cp=CP, V_lim_Vpp=[vpk, vrm],
                                   V_lim_Vpp_height_band=[vpk_h, vrm_h], height_band_um=J12["heights_um"][HB]),
       alan="Q = 100, 300, 600 uL/min (Q = 600 with its own 2D conductivity gain; 3D band at all three flow rates)")
