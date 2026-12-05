"""
post_delrosal.py -- post-processing of the del Rosal (2013) CHT runs: G4 test and D5 check.

Per run (runs/<name>, with cells.npy, case_params.json, final/T, log.run):
  - measurement-spot temperature rise of each narrow section: volume average over the channel depth of the
    fluid cells whose x-range meets [x_mid - 7 um, x_mid + 7 um] and whose z-range meets [0, 7 um]
    (confocal spot radius ~7 um, objective NA 0.2: depth average; del Rosal p. 3122);
  - maximum fluid temperature rise per section, maximum in the whole fluid;
  - rise scaled to 500 V/cm (linear problem: Delta T ~ E^2);
  - G4 ratio model/measurement for 2.13 uL/min, 800 V/cm (measured ~23 K, p. 3122); pass if in [0.5, 2];
  - heat-affected zone of section 3 along the channel axis (z first cell, mid-depth): distance from each end
    of the narrow section at which the rise falls to half of its value at that end (del Rosal definition,
    p. 3124; measured ~75 um at 2 uL/min, 500 V/cm);
  - energy balance of the last iteration (log.run).
Usage: py post_delrosal.py <run> [<run> ...]   -> delrosal_results.json (merged)
"""
import json
import os
import re
import sys

import numpy as np

from compare_g1 import read_internal

HERE = os.path.dirname(os.path.abspath(__file__))
R_SPOT = 7e-6
DT_MEAS = 23.0


def analyse(name):
    d = os.path.join(HERE, "runs", name)
    p = json.load(open(os.path.join(d, "case_params.json")))
    c = np.load(os.path.join(d, "cells.npy"))
    T = read_internal(os.path.join(d, "final", "T")) - p["T0"]
    ind = read_internal(os.path.join(d, "0", "fluidIndicator")) > 0.5
    vol = (c[:, 1] - c[:, 0]) * (c[:, 3] - c[:, 2]) * (c[:, 5] - c[:, 4])
    xc = 0.5 * (c[:, 0] + c[:, 1])
    yc = 0.5 * (c[:, 2] + c[:, 3])
    tg = p["t_glass"]
    sec = []
    for k, xm in enumerate(p["narrow_mid_x"]):
        sel = ind & (c[:, 1] > xm - R_SPOT) & (c[:, 0] < xm + R_SPOT) & (c[:, 4] < R_SPOT)
        in_sec = ind & (np.abs(xc - xm) < 100e-6)
        sec.append(dict(section=k + 1, spot_K=float(np.sum(T[sel] * vol[sel]) / np.sum(vol[sel])),
                        spot_cells=int(sel.sum()), max_K=float(T[in_sec].max())))
    spot = np.array([s["spot_K"] for s in sec])
    scale500 = (500.0 / p["E_nw_Vcm"]) ** 2
    # HAZ of section 3 along the axis
    zfirst = c[:, 4] == 0.0
    ymid = tg + 67e-6 / 2
    ycol = yc[ind][np.argmin(np.abs(yc[ind] - ymid))]
    line = ind & zfirst & (np.abs(yc - ycol) < 1e-12)
    xs, ts = xc[line], T[line]
    o = np.argsort(xs)
    xs, ts = xs[o], ts[o]
    xm3 = p["narrow_mid_x"][2]
    x_in, x_out = xm3 - 100e-6, xm3 + 100e-6
    haz = {}
    for side, xe, sgn in (("upstream", x_in, -1), ("downstream", x_out, +1)):
        te = np.interp(xe, xs, ts)
        xx = np.linspace(xe, xe + sgn * 1.5e-3, 3001)
        tt = np.interp(xx, xs, ts)
        below = np.where(tt <= 0.5 * te)[0]
        haz[side] = dict(T_end_K=float(te), half_distance_um=float(abs(xx[below[0]] - xe) * 1e6) if len(below) else None)
    log = open(os.path.join(d, "log.run")).read()
    g = lambda key: float(re.findall(key + r" = ([0-9.eE+-]+)", log)[-1])
    bal = dict(joule_W=g("Joule"), advected_W=g("advected out-in"), loss_bottom_W=g("loss bottom"),
               loss_top_W=g("loss top"), inlet_conduction_W=g("conducted out at inlet"), residual_W=g("residual"))
    bal["advected_share"] = bal["advected_W"] / bal["joule_W"]
    bal["bottom_share"] = bal["loss_bottom_W"] / bal["joule_W"]
    m = re.search(r"Face-flux divergence of the prescribed velocity \[W/K\]: max cell ([0-9.eE+-]+)\s+sum \|\.\| ([0-9.eE+-]+)", log)
    wt = open(os.path.join(d, "log.walltime")).read().strip()
    mem = re.search(r"Maximum resident set size \(kbytes\): (\d+)", open(os.path.join(d, "log.time")).read())
    res = dict(params=dict(Q_uLmin=p["Q_uLmin"], E_nw_Vcm=p["E_nw_Vcm"], t_glass=tg, cells=p["cells"],
                           level=p["level"]),
               sections=sec, spot_mean_K=float(spot.mean()), spot_range_K=[float(spot.min()), float(spot.max())],
               spot_mean_500Vcm_K=float(spot.mean() * scale500),
               fluid_max_K=float(T[ind].max()), solid_max_K=float(T[~ind].max()),
               haz_section3=haz, balance=bal,
               div_flux_W_per_K=dict(max_cell=float(m.group(1)), sum_abs=float(m.group(2))) if m else None,
               rhoCpQ_W_per_K=p["rhoCpQ_W_per_K"], Theta_total_K=2 * bal["joule_W"] / p["rhoCpQ_W_per_K"],
               walltime=wt, peak_rss_GB=int(mem.group(1)) / 1024 ** 2 if mem else None)
    if abs(p["Q_uLmin"] - 2.13) < 1e-9 and abs(p["E_nw_Vcm"] - 800) < 1e-9:
        r = spot.mean() / DT_MEAS
        res["G4"] = dict(measured_K=DT_MEAS, ratio=float(r), ratio_max_section=float(spot.max() / DT_MEAS),
                         pass_0p5_2=bool(0.5 <= r <= 2.0))
    return res


if __name__ == "__main__":
    out = os.path.join(HERE, "delrosal_results.json")
    allr = json.load(open(out)) if os.path.exists(out) else {}
    for n in sys.argv[1:]:
        allr[n] = analyse(n)
        print(n, json.dumps(allr[n], indent=1))
    json.dump(allr, open(out, "w"), indent=1)
