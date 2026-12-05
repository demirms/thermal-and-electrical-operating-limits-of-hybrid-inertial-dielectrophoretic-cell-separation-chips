"""Purpose: two order-of-magnitude checks that arose while reading the supplied full texts
(research Step 8, full-text novelty reading, 2026-12-03).
(1) Quiescent crossover conductivity from Castellanos et al. 2003 (J. Phys. D 36, 2584), Eq. (45):
    maximum Joule rise between two coplanar electrodes held at ambient temperature,
    dT_max = sigma V^2 / (8 k), V = amplitude of the signal between the electrodes (p. 2590).
    Setting dT_max = 5 K at the electrical limit V_lim of this project (22.46-32.0 Vpp,
    kod/case_15_result_map/map_result_case15.py, C4) gives the conductivity at which a purely local,
    conduction-limited estimate would put the 5 K line on the field limit. It is compared with the
    advective (bulk thermal load) crossover of this project (result_map_case15.json).
(2) Dielectric-loss heating relative to Joule heating with the loss-tangent correlation of
    Tada 2025 (Therm. Sci. Eng. Prog. 67, 104087), Eqs. (1) and (6): q_D/q_J = 2 pi f eps tan(delta)/sigma,
    tan(delta) = 2.0e7 f^-1.5 (correlation given there for a low-conductivity cell solution),
    at the operating frequency of the reference device (1 MHz) and the project buffers.
These are scaling estimates, not simulations. Output: scaling_checks.json next to this script."""
import json, math, os
here = os.path.dirname(os.path.abspath(__file__))
rm = json.load(open(os.path.join(here, "..", "case_15_result_map", "result_map_case15.json"), encoding="utf-8"))
k_w = 0.6          # W/(m K), water near 25 C (same order as Castellanos' "parameters as for water")
dT = 5.0           # K, project threshold
Vpp = rm["V_lim_Vpp"]   # single V_lim definition of the map, 22.44 / 31.74 Vpp
Vpp = {"peak_reading": Vpp["peak_reading"], "rms_reading": Vpp["rms_reading"]}
res = {"castellanos_quiescent_sigma_cross": {}, "ratio_quiescent_to_advective": {}}
for lab, v in Vpp.items():
    Vamp = v / 2.0
    s = 8 * k_w * dT / Vamp**2
    res["castellanos_quiescent_sigma_cross"][lab] = s
    lab2 = "peak" if lab.startswith("peak") else "rms"
    res["ratio_quiescent_to_advective"][lab] = {q: s / rm["sigma_cross_field_vs_dT5K"][q][lab2]
                                              for q in rm["sigma_cross_field_vs_dT5K"]}
eps = 80 * 8.854e-12
f = 1.0e6
tand = 2.0e7 * f**-1.5
sigD = 2 * math.pi * f * eps * tand
res["dielectric_loss"] = {"f_Hz": f, "tan_delta": tand, "sigma_equiv_S_per_m": sigD,
                          "qD_over_qJ": {str(s): sigD / s for s in (0.0075, 0.015, 0.021, 0.04, 0.042)}}
f2 = 2.0e4
res["dielectric_loss_20kHz_Tada_case"] = {"tan_delta": 2.0e7 * f2**-1.5,
                                          "sigma_equiv_S_per_m": 2 * math.pi * f2 * eps * 2.0e7 * f2**-1.5}
print(json.dumps(res, indent=1))
json.dump(res, open(os.path.join(here, "scaling_checks.json"), "w"), indent=1)
