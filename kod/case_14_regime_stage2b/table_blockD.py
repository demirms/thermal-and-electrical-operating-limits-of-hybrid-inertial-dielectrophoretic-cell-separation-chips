"""
table_blockD.py -- block D: report tables from blockD_results.json (post_blockD.py) and
check_buoy_effect.json: full-model values per level and leave-one-out effects in percent
e_i = 100 (q_full - q_-i) / q_full for dTmax, P_joule, Umax, uy16, FDEP_proxy; plus the ACET/DEP velocity
ratio u_y(16 um)/u_DEP of the full model (13 and 5 um) and the switch-structure note (sigma/eps off removes
ACET). Prints Markdown rows; writes blockD_table.json.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    r = json.load(open(os.path.join(HERE, "blockD_results.json")))
    out = {}
    for lv, d in r["decomposition"].items():
        F = d["full"]
        row = dict(dTmax_K=F["dTmax"], P_joule=F["P_joule"], Umax_um_s=F["Umax"] * 1e6, uy16_um_s=F["uy16"] * 1e6,
                   r13=F["uy16_over_uDEP_13um"], r5=F["uy16_over_uDEP_5um"], dmu11_pct=100 * F["dmu_11"])
        loo = {m: {q: (100 * v if v is not None else None) for q, v in e.items() if q != "abs_dTmax_K"}
               for m, e in d["loo"].items()}
        out[lv] = dict(full=row, loo_pct=loo)
        print(f"== {lv}: dTmax={row['dTmax_K']:.4f} K Umax={row['Umax_um_s']:.2f} um/s uy16={row['uy16_um_s']:.2f} "
              f"r13={row['r13']:.4f} r5={row['r5']:.4f} dmu(11um)={row['dmu11_pct']:.2f}%")
        for m, e in loo.items():
            print(f"| {m} | " + " | ".join(f"{e[q]:+.3f}" for q in ("dTmax", "P_joule", "Umax", "uy16", "FDEP_proxy")) + " |")
    ia = r["interaction_P2_48"]
    out["interaction_P2_48_pct"] = {q: {k: (100 * v if v is not None else None) for k, v in ia[q].items()} for q in ia}
    for q in ("dTmax", "P_joule", "Umax", "uy16", "FDEP_proxy"):
        v = out["interaction_P2_48_pct"][q]
        print(f"interaction {q}: total={v['total']:+.4f}% sumLOO={v['sum_loo']:+.4f}% inter={v['interaction']:+.4f}% "
              f"onlySigEps={v['only_sigeps']:+.4f}%")
    a, b = r["decomposition"]["S15_48"]["full"], r["decomposition"]["P2_48"]["full"]
    out["ratio_S15_over_P2_48"] = dict(Umax=a["Umax"] / b["Umax"], dTmax=a["dTmax"] / b["dTmax"])
    bu = json.load(open(os.path.join(HERE, "check_buoy_effect.json")))["P2_48_pure_buoyancy"]["Umax_buoy"]
    out["pilot_buoy_estimate_over_computed"] = [1.8e-6 / bu, 5.7e-6 / bu]   # pilot scale 1.8-5.7 um/s
    ii = out["interaction_P2_48_pct"]["dTmax"]
    out["interaction_share_dTmax"] = ii["interaction"] / ii["total"]
    print(json.dumps({k: out[k] for k in ("ratio_S15_over_P2_48", "pilot_buoy_estimate_over_computed", "interaction_share_dTmax")}))
    json.dump(out, open(os.path.join(HERE, "blockD_table.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
