"""
setup_zhang3d_wide.py -- glass-slide width sensitivity of the 3D conjugate Zhang-chip case (regime-map
stage 2, second part.

Same case as kod/case_13_regime_stage2/setup_zhang3d.py, configuration (a) single straight channel, but
the glass slide and the PDMS beside the channel extend laterally to a half width zhalf > 6 mm (side face
adiabatic, as before). The mesh up to z = 6 mm is identical to the 6 mm case (same blocks, same grading);
one extra block from 6 mm to zhalf is appended with cells of about the size of the last graded cell
(so the near field is unchanged and only the lateral boundary moves).

Usage: python3 setup_zhang3d_wide.py <caseDir> <zhalf_mm> <level> <sigma> <Vpp> <hBot> [Q_uL_min]
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import setup_zhang3d as s3  # noqa: E402
from params_case10 import W  # noqa: E402


def last_cell(L, n, G):
    r = G ** (1.0 / (n - 1))
    first = L * (r - 1) / (r ** n - 1)
    return first * G


def main(case, zhalf_mm, level, sigma, vpp, hbot, q_ul=300.0):
    zh = float(zhalf_mm) * 1e-3
    m = int(level)
    orig = s3.layout
    L2, n2, G2 = 6e-3 - W / 2, 15 * m, 40.0
    dl = last_cell(L2, n2, G2)
    n3 = max(1, int(round((zh - 6e-3) / dl)))

    def layout(cfg, lev):
        xb, yb, zb = orig("a", lev)
        return xb, yb, zb + [(zh - 6e-3, n3, 1.0)]

    s3.layout = layout
    s3.setup(case, "a", level, sigma, vpp, hbot, q_ul)
    p = json.load(open(f"{case}/case_params.json"))
    p.update(config="a_wide", zhalf_m=zh, extra_block_cells=n3, extra_block_dz=(zh - 6e-3) / n3,
             last_graded_dz=dl)
    json.dump(p, open(f"{case}/case_params.json", "w"), indent=1)
    print("zhalf", zh, "extra cells", n3, "dz", (zh - 6e-3) / n3, "last graded", dl)


if __name__ == "__main__":
    main(*sys.argv[1:])
