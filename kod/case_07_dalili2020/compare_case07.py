"""compare_case07.py -- comparison of the computed maximum flow rate for >= 99 % capture with
the digitised Fig. 4a (h = 25 um, Q vs V^2) and Fig. 4b (10 Vpp, Q vs h) of Dalili et al. (2020).

Q_99(V) = Lambda_99 * Vpp^2 with Lambda_99 from runs_traj/<tag>.json (traj_case07.py).
Per point: relative error (model - exp)/exp and ratio model/exp. Also: least-squares slope of
the experimental points through the origin and with intercept (linearity of the data), and
the experimental size exponent. Output: compare_case07.json, compare_case07.csv
"""
import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DG = os.path.join(HERE, "digitized")


def load(tag):
    return json.load(open(os.path.join(HERE, "runs_traj", f"{tag}.json")))


def rd(fn):
    with open(os.path.join(DG, fn)) as f:
        return [r for r in csv.DictReader(f)]


a = [r for r in rd("fig4a.csv") if r["Q_uL_min"] != "nan"]
b = rd("fig4b.csv")
base25 = os.environ.get("BASE25", "h25_M3")
out = dict(baseline_25=base25, fig4a=[], fig4b=[], fits={}, variants={})
rows = []
m25 = load(base25)
for r in a:
    d, V2, Q = r["d_um"], float(r["V2_V2"]), float(r["Q_uL_min"])
    lam = m25["sizes"][d]["lam99_uLmin_per_V2"]
    Qm = lam * V2
    e = dict(d_um=int(d), V2=V2, Q_exp=Q, errbar=float(r["errbar_half_uL_min"]) if r["errbar_half_uL_min"] != "nan" else None,
             Q_model=Qm, rel_err=(Qm - Q) / Q, ratio=Qm / Q)
    out["fig4a"].append(e)
    rows.append(["4a", d, V2, Q, Qm, (Qm - Q) / Q])
for d in ("5", "10", "15", "20"):
    pts = [(e["V2"], e["Q_exp"]) for e in out["fig4a"] if str(e["d_um"]) == d]
    x, y = np.array(pts).T
    s0 = float(np.sum(x * y) / np.sum(x * x))
    s1, c1 = np.polyfit(x, y, 1)
    lam = m25["sizes"][d]["lam99_uLmin_per_V2"]
    rat = [e["ratio"] for e in out["fig4a"] if str(e["d_um"]) == d]
    out["fits"][d] = dict(exp_slope_origin=s0, exp_slope=float(s1), exp_intercept=float(c1),
                          model_slope=lam, slope_ratio_model_exp=lam / s0,
                          ratio_min=min(rat), ratio_max=max(rat), ratio_mean=float(np.mean(rat)))
# size exponents (slope ~ d^n)
ds = np.array([5, 10, 15, 20.0])
se = np.array([out["fits"][f"{int(d)}"]["exp_slope_origin"] for d in ds])
sm = np.array([out["fits"][f"{int(d)}"]["model_slope"] for d in ds])
out["size_exponent_exp"] = float(np.polyfit(np.log(ds), np.log(se), 1)[0])
out["size_exponent_model"] = float(np.polyfit(np.log(ds), np.log(sm), 1)[0])
# Fig 4b: 10 Vpp
runs = {25: base25, 40: "h40_M1", 60: "h60_M1", 75: "h75_M1"}
for r in b:
    d, h, Q = r["d_um"], int(float(r["h_um"])), float(r["Q_uL_min"])
    m = load(runs[h])
    Qm = m["sizes"][d]["lam99_uLmin_per_V2"] * 100.0
    out["fig4b"].append(dict(d_um=int(d), h_um=h, Q_exp=Q, Q_model=Qm, rel_err=(Qm - Q) / Q, ratio=Qm / Q))
    rows.append(["4b", d, h, Q, Qm, (Qm - Q) / Q])
# variants at h = 25 um (Lambda_99 relative to baseline)
for tag in ("h25_M1", "h25_M2", "h25_M3", "h25_M2_alt", "h25_M2_ds025", "h25_M2_faxen"):
    try:
        m = load(tag)
    except FileNotFoundError:
        continue
    out["variants"][tag] = {d: dict(lam99=s["lam99_uLmin_per_V2"], lam100=s["lam100_uLmin_per_V2"],
                                    dmin_edge_um=s["dmin_edge_crit_um"], dmin_in_hedge=s["dmin_edge_in_hedge"],
                                    rel_to_base=s["lam99_uLmin_per_V2"] / m25["sizes"][d]["lam99_uLmin_per_V2"] - 1)
                            for d, s in m["sizes"].items()}
for tag in ("h40_M1", "h60_M1", "h75_M1", "h40_M1_faxen", "h60_M1_faxen", "h75_M1_faxen"):
    try:
        m = load(tag)
    except FileNotFoundError:
        continue
    out["variants"][tag] = {d: dict(lam99=s["lam99_uLmin_per_V2"], lam100=s["lam100_uLmin_per_V2"],
                                    dmin_edge_um=s["dmin_edge_crit_um"], dmin_in_hedge=s["dmin_edge_in_hedge"])
                            for d, s in m["sizes"].items()}
json.dump(out, open(os.path.join(HERE, "compare_case07.json"), "w"), indent=1)
with open(os.path.join(HERE, "compare_case07.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["panel", "d_um", "V2_or_h", "Q_exp_uL_min", "Q_model_uL_min", "rel_err"])
    w.writerows(rows)
for k, v in out["fits"].items():
    print(k, {kk: round(vv, 4) for kk, vv in v.items()})
print("size exponents exp/model", out["size_exponent_exp"], out["size_exponent_model"])
for e in out["fig4b"]:
    print("4b", e["d_um"], e["h_um"], round(e["Q_exp"], 3), round(e["Q_model"], 3), round(e["ratio"], 3))
for t, v in out["variants"].items():
    print(t, {d: (round(s["lam99"], 5), round(s.get("rel_to_base", 0), 5), round(s["dmin_in_hedge"])) for d, s in v.items()})
