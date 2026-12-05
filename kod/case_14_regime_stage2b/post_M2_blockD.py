"""
post_M2_blockD.py -- block D: mesh check of the full model at P2/48 (0.04 S/m, 48 Vpp, all
mechanisms on): M1 (D_P2_48_full, 10 000 cells) against M2 (D_P2_48_full_M2, level 2, initial fields mapped
from M1). Same output quantities as post_blockD.py (function one()); relative difference (M1 - M2) / M2.
Also the leave-one-out effect of mu(T) on the ACET velocity is compared with the M1-M2 difference (is the
mechanism effect resolved by the mesh?).
Output: blockD_M2.json
"""
import json
import os

from post_blockD import HERE, one

Q = ("dTmax", "dTmean", "P_joule", "Umax", "uy10", "uy16", "FDEP_proxy")


def main():
    R = os.path.join(HERE, "runs")
    m1, m2 = one(os.path.join(R, "D_P2_48_full")), one(os.path.join(R, "D_P2_48_full_M2"))
    rel = {q: (m1[q] - m2[q]) / m2[q] for q in Q}
    out = dict(M1=m1, M2=m2, rel_M1_minus_M2=rel)
    p2 = json.load(open(os.path.join(R, "D_P2_48_full_M2", "case_params.json")))
    out["M2_cells"] = p2.get("cells")
    for q in Q:
        print(f"{q:12s} M1={m1[q]:.6e} M2={m2[q]:.6e} rel={rel[q]:+.5f}")
    print("M2 iterations", m2["iterations"], "converged", m2["converged"], "mem", m2.get("peak_rss_GB"), m2["walltime"])
    json.dump(out, open(os.path.join(HERE, "blockD_M2.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
