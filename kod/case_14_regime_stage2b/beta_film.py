"""
beta_film.py -- thermal expansion coefficient of water at the mean film temperature of the micro unit cell.

Data: NIST Chemistry WebBook isobar 0.101325 MPa (IAPWS-95), kod/case_10_thermal_pilot/nist_water_isobar_1atm.tsv,
19-46 C, 1 K step; beta = -(1/rho) d rho/dT by central difference at the table points, linearly interpolated.
Film temperature (named modelling choice): T_f = T_wall + 0.5 * <dT>_fluid, with T_wall = T0 = 25 C (the
electrode plane of the unit cell) and <dT>_fluid the volume-mean local excess of the same operating point
without buoyancy (stage-1 / pilot runs mic_P2_27_M1, mic_P2_48_M1; the 15 mS/m / 48 Vpp point is obtained
from P2/48 by the sigma V^2 scaling of the local excess, factor 0.015/0.04, checked after the run).
Also reported: beta at the hot end of the heated length (wall at T0 + macro dTmax of the 2D anchor, Q = 300),
as the upper bound of the buoyancy term when the cell sits at the electrode end.

Usage: py beta_film.py   -> beta_film.json
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(K, "case_12_regime_stage1"))
from compare_g1 import read_internal  # noqa: E402

tab = np.genfromtxt(os.path.join(K, "case_10_thermal_pilot", "nist_water_isobar_1atm.tsv"), delimiter="\t",
                    skip_header=1, usecols=(0, 2))
Tc, rho = tab[:, 0], tab[:, 1]
Tb = Tc[1:-1]
beta = -(rho[2:] - rho[:-2]) / (2.0 * (Tc[2] - Tc[1])) / rho[1:-1]


def beta_at(t_c):
    return float(np.interp(t_c, Tb, beta))


def mean_excess(run):
    d = os.path.join(K, "case_10_thermal_pilot", "runs", run)
    T = read_internal(os.path.join(d, "final", "T")) - 298.15
    V = read_internal(os.path.join(d, "0", "Vc"))
    return float(np.sum(T * V) / np.sum(V)), float(T.max())


out = {}
m27, x27 = mean_excess("mic_P2_27_M1")
m48, x48 = mean_excess("mic_P2_48_M1")
pts = {"P2_27": (m27, x27, 6.495), "P2_48": (m48, x48, 20.52),
       "S15_48": (m48 * 0.015 / 0.04, x48 * 0.015 / 0.04, 7.70)}
for k, (m, x, macro) in pts.items():
    tf = 25.0 + 0.5 * m
    out[k] = dict(mean_dT_fluid=m, max_dT_fluid=x, T_film_C=tf, beta_film=beta_at(tf),
                  beta_25C=beta_at(25.0), T_hot_end_C=25.0 + macro, beta_hot_end=beta_at(25.0 + macro),
                  beta_37C_inlet_hot_end=beta_at(min(37.0 + macro, 45.0)))
    print(k, out[k])
json.dump(dict(points=out, source="NIST WebBook isobar 0.101325 MPa (IAPWS-95), central difference"),
          open(os.path.join(HERE, "beta_film.json"), "w"), indent=1)
