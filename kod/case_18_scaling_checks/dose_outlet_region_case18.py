"""Thermal dose along a particle path in the existing 2D conjugate-section runs, with and without the region
downstream of the electrodes. Existing fields only, no new OpenFOAM run.

Runs (constant conductivity, 0.04 S/m, 27 Vpp, nominal heat path):
  Q = 300: kod/case_10_thermal_pilot/runs/mac_nom_M1
  Q = 100: kod/case_13_regime_stage2/runs/A_Q100_nom_M1
  Q = 600: kod/case_13_regime_stage2/runs/A_Q600_nom_M1
Domain: x = 0..21.5 mm, electrodes 3..16.5 mm (13.5 mm), 5 mm downstream; channel y = 1.000..1.040 mm.

Method:
  temperature rise along the line h above the floor (h = 16 um and 10 um), linear interpolation in y between
  cell centres of each x column; particle speed u(h) = 6 U z(1-z), z = h/H (plane Poiseuille, as in the paper);
  dose t43 = sum dt R^(43-T), R = 0.5 (T >= 43 C), 0.25 (T < 43 C) (Sapareto-Dewey, paper Eq. (5)).
  At constant conductivity the rise field is linear in the Joule power, so dT(x) = s * f(x), f = dT(x)/dT_max(domain).
  The scale s (= domain peak rise dT_max) for t43 = 60 s is found by root search for:
    A paper bound: constant dT_max over the electrode residence at 16 um (43 + log2(60/t_res));
    B alternative estimate: constant dT_max over electrodes + 5 mm downstream;
    C actual profile f(x) at height h, electrodes only (x = 3..16.5 mm);
    D actual profile f(x) at height h, whole domain incl. 3 mm upstream and 5 mm downstream (x = 0..21.5 mm).
  Inlet 37 C and 25 C. Conductivity feedback changes the shape of f slightly; not included (stated).
Output: dose_outlet_region_case18.json
"""
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
KOD = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(KOD, "case_17_paper_figures"))
from _foam import read_field  # noqa: E402

T0K = 298.15
H, YF = 40e-6, 1.0e-3
XE0, XE1, XEND = 3.0e-3, 16.5e-3, 21.5e-3
RUNS = {300: ("case_10_thermal_pilot", "mac_nom_M1"), 100: ("case_13_regime_stage2", "A_Q100_nom_M1"),
        600: ("case_13_regime_stage2", "A_Q600_nom_M1")}
U = {q: q * 1e-9 / 60.0 / (200e-6 * H) for q in RUNS}


def t43(T_C, dt):
    R = np.where(T_C >= 43.0, 0.5, 0.25)
    return float(np.sum(dt * R ** (43.0 - T_C)))


def profile(q, h):
    case, run = RUNS[q]
    d = os.path.join(KOD, case, "runs", run)
    c = np.load(os.path.join(d, "cells.npy"))
    dT = read_field(os.path.join(d, "final", "T")) - T0K
    fl = c[:, 4] == 1
    xc = 0.5 * (c[fl, 0] + c[fl, 1]); yc = 0.5 * (c[fl, 2] + c[fl, 3]); dx = c[fl, 1] - c[fl, 0]
    xs = np.unique(np.round(xc, 12))
    T_h, DX = [], []
    for x in xs:
        m = np.isclose(xc, x, atol=1e-12)
        o = np.argsort(yc[m])
        T_h.append(np.interp(YF + h, yc[m][o], dT[fl][m][o])); DX.append(dx[m][0])
    return xs, np.array(T_h), np.array(DX), float(dT.max())


out = {"note": "dT_max values are the domain peak rise (floor) for which t43 = 60 s", "cases": {}}
for q in (100, 300, 600):
    res = {}
    for h in (16e-6, 10e-6):
        z = h / H
        u = 6 * U[q] * z * (1 - z)
        xs, Th, DX, dmax = profile(q, h)
        f = Th / dmax
        dt = DX / u
        el = (xs >= XE0) & (xs <= XE1)
        t_el = (XE1 - XE0) / u
        t_el_out = (XEND - XE0) / u
        r = dict(u_m_s=u, t_res_electrodes_ms=1e3 * t_el, t_res_electrodes_plus_outlet_ms=1e3 * t_el_out,
                 t_res_domain_ms=1e3 * XEND / u, f_max_on_path=float(f.max()),
                 f_at_outlet=float(f[-1]), f_at_electrode_end=float(np.interp(XE1, xs, f)))
        for Tin in (37.0, 25.0):
            A = 43 + math.log2(60.0 / t_el) - Tin
            B = 43 + math.log2(60.0 / t_el_out) - Tin
            C = brentq(lambda s: t43(Tin + s * f[el], dt[el]) - 60.0, 1e-3, 200.0)
            D = brentq(lambda s: t43(Tin + s * f, dt) - 60.0, 1e-3, 200.0)
            # share of the dose of case D accumulated downstream of the electrodes
            Tpath = Tin + D * f
            dn = xs > XE1
            share_down = t43(Tpath[dn], dt[dn]) / 60.0
            # extra downstream length (beyond the 5 mm of the model), with the rise held at its outlet value
            # f(x_end), that would bring the dose line of case D down to the paper value A
            dose_A = t43(Tin + A * f, dt)
            rate_out = 0.5 ** (43.0 - (Tin + A * f[-1])) if Tin + A * f[-1] >= 43 else 0.25 ** (43.0 - (Tin + A * f[-1]))
            L_extra = max(0.0, (60.0 - dose_A) / rate_out) * u
            r[f"inlet{int(Tin)}"] = dict(A_paper_const_peak_electrodes=A, B_const_peak_electrodes_outlet=B,
                                         C_profile_electrodes=C, D_profile_whole_domain=D,
                                         D_minus_C=D - C, B_minus_A=B - A, D_minus_A=D - A,
                                         D_share_of_dose_downstream=share_down,
                                         dose_at_A_whole_domain_s=dose_A,
                                         extra_hot_outlet_length_for_D_equal_A_mm=1e3 * L_extra)
        res[f"h{int(round(h * 1e6))}um"] = r
    res["dTmax_domain_run_K"] = dmax
    out["cases"][str(q)] = res
json.dump(out, open(os.path.join(HERE, "dose_outlet_region_case18.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
