"""
post_stage2b_3d.py -- Q = 100 uL/min 3D sensitivity of the Zhang chip:
configuration (b) side-by-side serpentine legs and the glass-slide half width (6 / 12.5 / 25 mm) of the
single-channel configuration (a), all nominal heat path, 0.04 S/m, 27 Vpp. Compares with the 2D anchor of
block A (same load) and lists the 3D band at Q = 100 for both measures (max temperature, outlet mixing cup).
Inputs: runs/C_* (this folder) and ../case_13_regime_stage2/runs/C_*_Q100_M1 (stage 2a).
Output: stage2b_3d_results.json
"""
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "case_12_regime_stage1"))
from compare_g1 import read_internal  # noqa: E402

A = json.load(open(os.path.join(HERE, "..", "case_13_regime_stage2", "blockA_results.json")))["runs"]
REF2D = {"low": A["A_Q100_low_M1"], "nom": A["A_Q100_nom_M1"], "high": A["A_Q100_high_M1"]}
HSC = {61.27: "low", 63.53: "nom", 1236.0: "high"}


def balance(logp):
    l = [x for x in open(logp) if "balance [W]" in x][-1]
    v = list(map(float, re.findall(r"=\s*([-\d.eE+]+)", l)))
    return dict(zip(["Joule", "advected", "cond_inlet", "loss_bottom", "loss_top", "residual"], v))


def one(d):
    p = json.load(open(os.path.join(d, "case_params.json")))
    c = np.load(os.path.join(d, "cells.npy"))
    T = read_internal(os.path.join(d, "final", "T")) - p["T0"]
    fluid = (c[:, 7] == 1) & (c[:, 8] == 0)
    i = int(np.argmax(np.where(fluid, T, -1e9)))
    bal = balance(os.path.join(d, "log.run"))
    Q = p["Q_uL_min"] * 1e-9 / 60
    dTb = bal["advected"] / (1000.0 * 4184.0 * Q / 2)
    sc = HSC[p["hBot"]]
    ref = REF2D[sc]
    f = p["sigma"] * p["Vpp"] ** 2
    t2max, t2b = ref["dTmax_per_sigmaV2"] * f, ref["dTb_out_per_sigmaV2"] * f
    glass_top = (c[:, 7] == 0) & np.isclose(c[:, 3], c[:, 3][c[:, 7] == 0].max())
    zmax = c[:, 5].max()
    mem = [l for l in open(os.path.join(d, "log.time")) if "Maximum resident" in l]
    wall = open(os.path.join(d, "log.walltime")).read().strip()
    return dict(config=p["config"], zhalf_mm=float(zmax * 1e3), cells=p["cells"], Q=p["Q_uL_min"], scenario=sc,
                Theta_b=p["Theta_b"], dTmax=float(T[i]), x_max_mm=float((c[i, 0] + c[i, 1]) / 2 * 1e3),
                dTb_out=dTb, phi=dTb / p["Theta_b"], frac_advected=bal["advected"] / bal["Joule"],
                frac_bottom=bal["loss_bottom"] / bal["Joule"], frac_top=bal["loss_top"] / bal["Joule"],
                balance_residual_rel=bal["residual"] / bal["Joule"], joule_W_half=bal["Joule"],
                glass_top_dT_at_zmax=float(T[glass_top & np.isclose(c[:, 5], zmax)].max()),
                dTmax_2D=t2max, dTb_2D=t2b, ratio_dTmax=float(T[i]) / t2max, ratio_dTb=dTb / t2b,
                peak_rss_GB=int(mem[0].split()[-1]) / 1024 ** 2 if mem else None, walltime=wall)


def main():
    res = {}
    old = os.path.join(HERE, "..", "case_13_regime_stage2", "runs")
    for n in ("C_a_low_Q100_M1", "C_a_nom_Q100_M1", "C_a_high_Q100_M1"):
        res[n + " (2a)"] = one(os.path.join(old, n))
    for n in ("C_b_nom_Q100_M1", "C_a12p5_nom_Q100_M1", "C_a25_nom_Q100_M1"):
        res[n] = one(os.path.join(HERE, "runs", n))
    for k, r in res.items():
        print(f"{k:26s} zhalf={r['zhalf_mm']:6.2f} dTmax={r['dTmax']:7.3f} r={r['ratio_dTmax']:.3f} "
              f"dTb={r['dTb_out']:7.3f} r={r['ratio_dTb']:.3f} adv={r['frac_advected']:.3f} bot={r['frac_bottom']:.3f} "
              f"top={r['frac_top']:.4f} edge={r['glass_top_dT_at_zmax']:.3f} res={r['balance_residual_rel']:.1e}")
    nom = [res["C_a_nom_Q100_M1 (2a)"], res["C_a12p5_nom_Q100_M1"], res["C_a25_nom_Q100_M1"], res["C_b_nom_Q100_M1"]]
    band = dict(
        nominal_ratio_dTmax=[min(r["ratio_dTmax"] for r in nom), max(r["ratio_dTmax"] for r in nom)],
        nominal_ratio_dTb=[min(r["ratio_dTb"] for r in nom), max(r["ratio_dTb"] for r in nom)],
        all_scenarios_ratio_dTmax=[min(r["ratio_dTmax"] for r in res.values()), max(r["ratio_dTmax"] for r in res.values())],
        all_scenarios_ratio_dTb=[min(r["ratio_dTb"] for r in res.values()), max(r["ratio_dTb"] for r in res.values())])
    w6, w12, w25 = nom[0], nom[1], nom[2]
    width = {k: dict(d6_12p5=(w12[k] - w6[k]) / w6[k], d12p5_25=(w25[k] - w12[k]) / w12[k]) for k in ("dTmax", "dTb_out")}
    print("band", band)
    print("width sensitivity", width)
    json.dump(dict(runs=res, band_Q100=band, width_sensitivity=width),
              open(os.path.join(HERE, "stage2b_3d_results.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
