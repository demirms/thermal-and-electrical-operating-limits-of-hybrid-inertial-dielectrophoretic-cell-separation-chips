"""
post_blockE.py -- block E: escape threshold V_C2 of the 13 um bead at Q = 300 uL/min
(traj_thermal_stage2b.py, runs_traj/<tag>_<config>.json) for two media (E_P2: 0.04 S/m; E_S15: 0.015 S/m).
Quantities (V = interpolated threshold VC2_interp; grid value VC2 also listed; scan step 0.25 V):
  total thermal shift    (V_full - V_iso) / V_iso
  leave-one-out effect   e_i = (V_full - V_-i) / V_full   for i = mu(T) [noVisc], sigma/eps(T) [noSigEps],
                                                         ACET flow [noACET], bulk heating [localOnly]
  interaction            total' - sum(e_i), with total' = (V_full - V_iso) / V_full
G5: some mechanism with |e_i| >= 10 % in the 0.04 S/m medium.
Output: blockE_results.json
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = ("iso", "full", "noVisc", "noSigEps", "noACET", "localOnly")
MECH = {"noVisc": "mu(T)", "noSigEps": "sigma/eps(T) (+ACET, model structure)", "noACET": "ACET flow",
        "localOnly": "bulk heating"}


def main():
    D = os.path.join(HERE, "runs_traj")
    res = {}
    for tag in ("E_P2", "E_S15"):
        r = {c: json.load(open(os.path.join(D, f"{tag}_{c}.json"))) for c in CFG
             if os.path.exists(os.path.join(D, f"{tag}_{c}.json"))}
        V = {c: (r[c]["VC2_interp"] if r[c]["VC2_interp"] is not None else r[c]["VC2"]) for c in r}
        out = dict(VC2_interp=V, VC2_grid={c: r[c]["VC2"] for c in r},
                   dTp_max={c: r[c]["dTp_max_over_scan"] for c in r}, runtime_s={c: r[c]["runtime_s"] for c in r})
        if "full" in V and "iso" in V:
            out["total_vs_iso"] = (V["full"] - V["iso"]) / V["iso"]
            tot = (V["full"] - V["iso"]) / V["full"]
            loo = {MECH[m]: (V["full"] - V[m]) / V["full"] for m in MECH if m in V}
            out["loo"] = loo
            out["interaction"] = tot - sum(loo.values()) if len(loo) == 4 else None
            out["G5_any_ge_10pct"] = any(abs(v) >= 0.10 for v in loo.values())
            out["max_abs_loo"] = max(abs(v) for v in loo.values()) if loo else None
        res[tag] = out
        print(tag, json.dumps(out, indent=1))
    json.dump(res, open(os.path.join(HERE, "blockE_results.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
