"""
post_blockE3.py -- upper-bound trajectory runs: escape threshold V_C2 of the
13 um bead at Q = 300 uL/min with the bulk temperature held at the hottest value of the heated region along the
whole path ('upperBound' configuration of traj_thermal_stage2b.py), compared with the isothermal and the 'full'
runs of block E (runs_traj/<tag>_<config>.json).
Quantities (V = interpolated threshold VC2_interp, grid value VC2 also given; scan step 0.25 V = 0.75 %):
  shift_vs_iso   = (V_ub - V_iso) / V_iso
  shift_vs_full  = (V_ub - V_full) / V_full
Criterion: |shift| >= 10 % counts as a particle-level effect.
Output: blockE3_upperbound.json
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    D = os.path.join(HERE, "runs_traj")
    res = {}
    for tag in ("E_P2", "E_S15"):
        r = {c: json.load(open(os.path.join(D, f"{tag}_{c}.json"))) for c in ("iso", "full", "upperBound")}
        V = {c: (r[c]["VC2_interp"] if r[c]["VC2_interp"] is not None else r[c]["VC2"]) for c in r}
        res[tag] = dict(sigma0=r["upperBound"]["sigma0"], VC2_interp=V, VC2_grid={c: r[c]["VC2"] for c in r},
                        dTp_max_over_scan={c: r[c]["dTp_max_over_scan"] for c in r},
                        shift_vs_iso=(V["upperBound"] - V["iso"]) / V["iso"],
                        shift_vs_full=(V["upperBound"] - V["full"]) / V["full"],
                        grid_step_rel=0.25 / V["iso"],
                        criterion_10pct_met=abs((V["upperBound"] - V["iso"]) / V["iso"]) >= 0.10,
                        runtime_s=r["upperBound"]["runtime_s"])
    json.dump(res, open(os.path.join(HERE, "blockE3_upperbound.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
