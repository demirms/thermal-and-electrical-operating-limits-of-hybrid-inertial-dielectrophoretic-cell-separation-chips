"""
check_buoy_effect.py -- block D: size of the Boussinesq (buoyancy) contribution in the micro IDE
unit cell. Compares final fields of the run with buoyancy on against the same case with buoyancy off
(P2/27: D_P2_27_full vs D_P2_27_nobuoy; P2/48: D_P2_48_full vs pilot mic_P2_48_M1; S15/48: D_S15_48_full vs
D_S15_48_noBuoy), and the pure buoyancy flow (D_P2_48_noACET: ACET off, buoyancy on) against the ACET flow.
Also an order-of-magnitude estimate of the buoyancy velocity from the horizontal temperature variation:
u_b ~ betaT g dT_h L^2 / nu, with dT_h the largest horizontal (x) temperature spread at any height and
L the cell height.
Output: check_buoy_effect.json
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(K, "case_12_regime_stage1"))
from compare_g1 import read_internal  # noqa: E402

R = os.path.join(HERE, "runs")
PILOT = os.path.join(K, "case_10_thermal_pilot", "runs", "mic_P2_48_M1")


def U(d):
    u = read_internal(os.path.join(d, "final", "U"))
    return u[:, :2]


def T(d):
    return read_internal(os.path.join(d, "final", "T")) - 298.15


def main():
    res = {}
    pairs = {"P2_27": ("D_P2_27_full", os.path.join(R, "D_P2_27_nobuoy")),
             "P2_48": ("D_P2_48_full", PILOT),
             "S15_48": ("D_S15_48_full", os.path.join(R, "D_S15_48_noBuoy"))}
    for lv, (a, b) in pairs.items():
        ua, ub = U(os.path.join(R, a)), U(b)
        ta, tb = T(os.path.join(R, a)), T(b)
        res[lv] = dict(rel_max_dU=float(np.max(np.linalg.norm(ua - ub, axis=1)) / np.max(np.linalg.norm(ub, axis=1))),
                       rel_max_dT=float(np.max(np.abs(ta - tb)) / np.max(np.abs(tb))))
    # pure buoyancy flow at P2/48 (ACET off, buoyancy on)
    d = os.path.join(R, "D_P2_48_noACET")
    ub = U(d)
    uf = U(os.path.join(R, "D_P2_48_full"))
    res["P2_48_pure_buoyancy"] = dict(Umax_buoy=float(np.max(np.linalg.norm(ub, axis=1))),
                                      Umax_full=float(np.max(np.linalg.norm(uf, axis=1))))
    # horizontal temperature spread and scale estimate
    C = read_internal(os.path.join(R, "D_P2_48_full", "0", "C"))
    y = np.round(C[:, 1], 13)
    t = T(os.path.join(R, "D_P2_48_full"))
    dTh = max(float(t[y == v].max() - t[y == v].min()) for v in np.unique(y))
    p = json.load(open(os.path.join(R, "D_P2_48_full", "case_params.json")))
    Ly = float(C[:, 1].max() - C[:, 1].min())
    nu = 0.89e-3 / 997.0
    res["P2_48_scale"] = dict(dT_horizontal_max=dTh, cell_height=Ly, betaT=p["betaT"],
                              u_b_estimate=p["betaT"] * 9.81 * dTh * Ly ** 2 / nu)
    print(json.dumps(res, indent=1))
    json.dump(res, open(os.path.join(HERE, "check_buoy_effect.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
