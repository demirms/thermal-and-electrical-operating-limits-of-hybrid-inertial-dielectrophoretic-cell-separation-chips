"""
audit_delrosal_scaling.py -- scaling tests on the published del Rosal et al. (2013) data
(Lab Chip 13, 3119; Figs. 3 and 4, values read visually from the 250-dpi rendering of the PDF,
reading uncertainty about +-0.3 K, +-0.5 uL/min):
  1. exponent n of Delta T ~ E^n for the 2.13 uL/min series of Fig. 3 (Joule heating with constant
     sigma and a linear heat path gives n = 2; sigma(T) rising with T gives n > 2);
  2. the COMSOL triangles of Fig. 4 (500 V/cm) against the adiabatic mixing-cup rise of the whole
     chip power, P_tot/(rho c_p Q), and a lumped fit Delta T = P/(rho c_p Q + G);
  3. heat-path conductance needed for the measured rise versus the one of our models.
Usage: python audit_delrosal_scaling.py   (writes audit_delrosal_scaling.json)
"""
import json

import numpy as np
from scipy.optimize import curve_fit

RHO, CP = 1000.0, 4184.0
P800 = 9.21445e-3            # V^2/R at 800 V/cm (audit_delrosal_conduction3d.json)
PN800 = 6.3634e-4            # one narrow section at 800 V/cm
rcq = lambda q: RHO * CP * q * 1e-9 / 60.0

# Fig. 3, 2.13 uL/min (E in V/cm, dT in K)
f3_E = np.array([100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800.])
f3_T = np.array([2.0, 4.2, 5.5, 6.4, 7.4, 8.9, 10.3, 10.9, 12.4, 12.8, 13.5, 15.0, 18.6, 21.3, 22.2])
# Fig. 4, 500 V/cm: experiment (circles) and COMSOL (triangles)
f4_Q = np.array([2.13, 4.2, 5.3, 21.3, 30.4, 35.5, 53.0])
f4_exp = np.array([12.4, 9.7, 9.2, 3.6, 2.7, 2.1, 0.5])
f4_sim = np.array([13.6, 10.4, 9.0, 2.4, 1.6, 1.0, 0.4])

out = {}
sel = f3_E >= 150
n, lnA = np.polyfit(np.log(f3_E[sel]), np.log(f3_T[sel]), 1)
n_lo = np.polyfit(np.log(f3_E[(f3_E >= 150) & (f3_E <= 600)]), np.log(f3_T[(f3_E >= 150) & (f3_E <= 600)]), 1)[0]
out["fig3_exponent_150_800"] = n
out["fig3_exponent_150_600"] = n_lo
out["fig3_ratio_T400_over_T800"] = 10.3 / 22.2
out["quadratic_ratio_T400_over_T800"] = 0.25
out["fig3_T100_quadratic_from_T800"] = 22.2 * (100 / 800) ** 2

P500 = P800 * (500 / 800) ** 2
adia = P500 / rcq(f4_Q)
out["fig4"] = [dict(Q=float(q), exp=float(e), sim=float(s), adiabatic_outlet=float(a),
                    sim_over_adiabatic=float(s / a), Q_times_sim=float(q * s))
               for q, e, s, a in zip(f4_Q, f4_exp, f4_sim, adia)]
lump = lambda q, P, G: P / (rcq(q) + G)
for key, y in (("sim", f4_sim), ("exp", f4_exp)):
    (P, G), _ = curve_fit(lump, f4_Q, y, p0=(P500, 1e-4))
    out[f"lumped_fit_{key}"] = dict(P_eff_W=P, G_W_per_K=G, P_eff_over_Ptot500=P / P500)
# required local resistance at a narrow section, and our models
out["R_needed_800_K_per_W"] = 23.0 / PN800
out["R_needed_500_K_per_W"] = 12.4 / (PN800 * (500 / 800) ** 2)
out["R_ourCFD_800_K_per_W"] = 2.11 / PN800
out["R_cond3d_800_K_per_W"] = 2.66 / PN800
out["power_factor_needed_800"] = 23.0 / 2.11
out["power_factor_needed_500_vs_ourCFD"] = 12.4 / 0.824
json.dump(out, open(__file__.replace(".py", ".json"), "w"), indent=1)
print(json.dumps(out, indent=1))
