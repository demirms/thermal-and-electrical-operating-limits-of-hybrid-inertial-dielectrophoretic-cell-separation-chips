"""
params_case10.py -- operating points and material data of the thermal coupled pilot (case_10).

Device (all points): hybrid DEP-inertial serpentine of Zhang et al. (2018), Sens. Actuators B 267,
14-25, doi:10.1016/j.snb.2018.04.020 (accepted manuscript, full text): channel 200 x 40 um,
bottom IDE Ti/Pt, finger width = gap = 20 um, total IDE length 13.5 mm, sine 1 MHz,
Q = 300 uL/min, glass slide (bottom) + PDMS (top). Separation demonstrated at 27 Vpp;
highest measured threshold 48 Vpp.

Medium (the only quantity that differs between the points; published values):
  P1  sigma = 1.5e-4 S/m  DI water + 0.1 % Tween 20 (Zhang 2018, Sec. 3.2)  -- bead buffer
  P2  sigma = 0.04  S/m   cell DEP buffer used for MCF10A / MDA-MB-231 DEP separation
                          (Tada, Nagasaka, Seki 2026, Fluids 11, 260, doi:10.3390/fluids11100260)
  P3  sigma = 1.5   S/m   PBS, physiological; PBS sheath of the spiral-DEP hybrid device of
                          Mohammadi et al. (2023), Microfluid. Nanofluid., doi:10.1007/s10404-023-02662-3
                          (650 uL/min, 1 MHz, 50 V). The PBS conductivity value 1.5 S/m is a handbook-order
                          value (to be verified); Mohammadi's electrode layout is in an inaccessible supplement,
                          so P3 is evaluated on the Zhang device.
Voltages: 27 Vpp (published separation point) and 48 Vpp (highest measured threshold).

Named modelling choices (not in the paper): glass slide thickness 1 mm; PDMS thickness 5 mm,
k_PDMS = 0.15 W/mK (to be verified); heated channel length over the IDE L_e = 13.5 mm (the IDE
length; the serpentine path over the IDE may be up to ~3.7x longer, bracket L_e = 50 mm of
case_08/joule_scale_case08.py); outer heat path: band (total effective h
61.27 / 63.53 / 1236 W/m2K) applied to the outer face of the glass slide; PDMS top as a series
resistance t/k + 1/h_air with h_air = 5.054 + 5.522 W/m2K.
"""
import numpy as np

E0 = 8.8541878128e-12
EPS_M = 78 * E0
RHO, CP, KW, MU = 1000.0, 4184.0, 0.6, 1.0e-3
ALPHA_SIG, ALPHA_EPS, B_VISC = 0.02, -0.004, 0.02     # 1/K (Ramos et al. 1998 orders; v2 validation set)
T0 = 298.15
W, H = 200e-6, 40e-6
Q = 300e-9 / 60.0
U_MEAN = Q / (W * H)                                   # 0.625 m/s
L_E = 13.5e-3
L_E_BRACKET = 50e-3
F_HZ = 1.0e6
OMEGA = 2 * np.pi * F_HZ
JOULE_FACTOR = 0.4979372732812598                      # int <|E|^2> dz * 40 um per 1 V_rms^2 (ideM4)

POINTS = {
    "P1": dict(sigma=1.5e-4, label="bead buffer (Zhang 2018)"),
    "P2": dict(sigma=0.04, label="cell DEP buffer (Tada 2026)"),
    "P3": dict(sigma=1.5, label="PBS (Mohammadi 2023 medium)"),
}
VPP = (27.0, 48.0)

# CHT (macro) solid / air data
K_GLASS, RHO_GLASS, CP_GLASS = 1.05, 2200.0, 840.0     # Seki Table 3 (as in case_02b)
T_GLASS = 1.0e-3
K_PDMS, T_PDMS = 0.15, 5.0e-3
H_AIR_TOP = 5.054 + 5.522
H_TOP_EFF = 1.0 / (T_PDMS / K_PDMS + 1.0 / H_AIR_TOP)
H_BAND = {"low": 61.27, "nom": 63.53, "high": 1236.0}


def vrms(vpp):
    return vpp / (2 * np.sqrt(2))


def q_area(sigma, vpp):
    """period-averaged Joule power per electrode area [W/m2]"""
    return sigma * vrms(vpp) ** 2 * JOULE_FACTOR / 40e-6


def dT_bulk_adiabatic(sigma, vpp, L=L_E):
    """bulk temperature rise of the stream if all Joule heat is advected [K]"""
    return q_area(sigma, vpp) * W * L / (RHO * CP * Q)


if __name__ == "__main__":
    print("U_mean", U_MEAN, "h_top_eff", H_TOP_EFF)
    for k, p in POINTS.items():
        for v in VPP:
            print(k, v, "q''", q_area(p["sigma"], v), "dT_bulk_adiab", dT_bulk_adiabatic(p["sigma"], v))
