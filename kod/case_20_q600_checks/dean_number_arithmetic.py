"""Dean-number and time-scale arithmetic for the check on Dean flow.

Purpose: plain arithmetic (no simulation) from the geometry and flow rates stated in
the manuscript (W = 200 um, H = 40 um, Q = 100/300/600 uL/min, L_e = 13.5 mm,
nu = 1.0e-6 m2/s and the 25 C Vogel Reynolds numbers) and the turn radius range
R = 100-350 um (assumption: read from the turn geometry of the reference device).
Dean number convention De = Re * sqrt(Dh / (2 R)) (reproduces De = 12.9 / 24.1 at 300 uL/min). Also: transverse thermal and viscous diffusion times,
residence time over L_e at the mean velocity, transit time of one 90-degree arc, and
the largest possible relative shift of the 5 K line if Dean mixing reduced the
peak-to-bulk ratio r to one (r values of the Results section).
Output: dean_number_arithmetic.json next to this script.
"""
import json, math, os

W, H = 200e-6, 40e-6
Dh = 2 * W * H / (W + H)
Q_uLmin = [100, 300, 600]
Re_nu = [13.9, 41.7, 83.3]        # manuscript, nu = 1.0e-6
Re_vogel = [15.6, 46.7, 93.3]     # manuscript, Vogel 25 C
R_list = [100e-6, 350e-6]
Le = 13.5e-3
nu = 1.0e-6
k, rho, cp = 0.6, 1000.0, 4184.0
alpha = k / (rho * cp)
r_fac = [1.019, 1.109, 1.234]     # manuscript, peak-to-bulk ratio

out = {"Dh_um": Dh * 1e6, "alpha_m2s": alpha,
       "t_diff_thermal_H_ms": H**2 / alpha * 1e3,
       "t_diff_viscous_H_ms": H**2 / nu * 1e3, "cases": []}
for q, re1, re2, r in zip(Q_uLmin, Re_nu, Re_vogel, r_fac):
    U = q * 1e-9 / 60 / (W * H)
    c = {"Q_uLmin": q, "U_mean_ms": U,
         "Re_check_nu": U * Dh / nu,
         "De_nu": {f"R={R*1e6:.0f}um": re1 * math.sqrt(Dh / (2 * R)) for R in R_list},
         "De_vogel": {f"R={R*1e6:.0f}um": re2 * math.sqrt(Dh / (2 * R)) for R in R_list},
         "t_res_Le_mean_ms": Le / U * 1e3,
         "t_arc90_ms": {f"R={R*1e6:.0f}um": (math.pi / 2) * R / U * 1e3 for R in R_list},
         "ratio_tres_to_tdiffH": (Le / U) / (H**2 / alpha),
         "max_line_shift_if_r_to_1_pct": (1 - 1 / r) * 100}
    out["cases"].append(c)

p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dean_number_arithmetic.json")
with open(p, "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))
