"""
post_buoy.py -- Boussinesq-term verification: u_y of run buoy_slot against the exact slot solution
u_y = s (xi/12 - xi^2/4 + xi^3/6), s = betaT g dT d^2/nu. Writes buoy_results.json.
"""
import json
import os

import numpy as np

from compare_g1 import read_internal

HERE = os.path.dirname(os.path.abspath(__file__))
d = os.path.join(HERE, "runs", "buoy_slot")
p = json.load(open(os.path.join(d, "case_params.json")))
U = read_internal(os.path.join(d, "final", "U")).reshape(p["ny"], p["nx"], 3)
xi = (np.arange(p["nx"]) + 0.5) / p["nx"]
s = p["betaT"] * p["g"] * p["dT"] * p["d"] ** 2 / p["nu"]
ex = s * (xi / 12 - xi ** 2 / 4 + xi ** 3 / 6)
uy = U[:, :, 1].mean(axis=0)
res = dict(s=s, umax_exact=float(ex.max()), umax_num=float(uy.max()),
           rel_L2=float(np.linalg.norm(uy - ex) / np.linalg.norm(ex)),
           rel_max=float(np.max(np.abs(uy - ex)) / np.max(np.abs(ex))),
           ux_over_uy=float(np.max(np.abs(U[:, :, 0])) / np.max(np.abs(uy))),
           net_flux_rel=float(abs(uy.mean()) / np.max(np.abs(ex))),
           y_variation_rel=float(np.max(np.ptp(U[:, :, 1], axis=0)) / np.max(np.abs(ex))))
print(res)
json.dump(res, open(os.path.join(HERE, "buoy_results.json"), "w"), indent=1)
