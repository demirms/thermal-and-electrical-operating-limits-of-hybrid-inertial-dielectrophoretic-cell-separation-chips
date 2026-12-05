"""
j11_common.py -- shared post-processing helpers of metrics of a 2D conjugate run
(kod/case_13_regime_stage2/post_stage2_macro.run, unchanged), top-face series-resistance check, field comparison.
"""
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(K, "case_13_regime_stage2"))
sys.path.insert(0, os.path.join(K, "case_10_thermal_pilot"))
from post_stage2_macro import run  # noqa: E402,F401
import post_case10 as pc  # noqa: E402
from params_case10 import T0  # noqa: E402

RUNS = os.path.join(HERE, "runs")
OLD = {"A": os.path.join(K, "case_13_regime_stage2", "runs"), "P": os.path.join(K, "case_10_thermal_pilot", "runs")}
DZ = 1e-5


def rd(name):
    return os.path.join(RUNS, name)


def field_T(d):
    return pc.read_field(os.path.join(d, "final", "T"))


def top_series_check(d):
    """outer-top face flux h (T_w - T_amb) against the closed series form (T_P - T_amb)/(1/h + delta/k_cell);
    returns max relative difference over the faces and the face-sum relative difference with the solver's
    'loss top' diagnostic."""
    p = json.load(open(os.path.join(d, "case_params.json")))
    props = open(os.path.join(d, "constant", "chtProperties")).read()
    get = lambda k: float(re.search(rf"^{k}\s+([^;]+);", props, re.M).group(1))
    h, tamb = get("hFixedTop"), get("Tamb")
    kcap = get("kCap") if re.search(r"^kCap", props, re.M) else get("kG")
    c = np.load(os.path.join(d, "cells.npy"))
    T = field_T(d)
    yc = 0.5 * (c[:, 2] + c[:, 3])
    ytop = c[:, 3].max()
    top = np.isclose(c[:, 3], ytop, rtol=0, atol=1e-12)
    idx = np.where(top)[0]
    idx = idx[np.argsort(0.5 * (c[idx, 0] + c[idx, 1]))]
    txt = open(os.path.join(d, "final", "T")).read()
    blk = txt[txt.find("outerTop"):]
    m = re.search(r"\n\s*value\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(", blk)
    n = int(m.group(1))
    Tw = np.array([float(v) for v in blk[m.end():blk.find(")", m.end())].split()])
    assert n == len(idx) == len(Tw)
    dx = c[idx, 1] - c[idx, 0]
    delta = ytop - yc[idx]
    q_bc = h * (Tw - tamb)
    q_series = (T[idx] - tamb) / (1.0 / h + delta / kcap)
    rel = np.max(np.abs(q_bc - q_series)) / np.max(np.abs(q_series))
    bal = pc.last_balance(os.path.join(d, "log.run"))
    tot = np.sum(q_bc * dx * DZ)
    return dict(h_top=h, k_cell_top=kcap, max_rel_face=float(rel), loss_top_series_W=float(np.sum(q_series * dx * DZ)),
                loss_top_solver_W=bal["loss_top"], rel_sum_vs_solver=float(abs(tot - bal["loss_top"]) / abs(bal["loss_top"])),
                p=p.get("cap"))


def write_params(label, data):
    os.makedirs(os.path.join(K, "params"), exist_ok=True)
    json.dump(data, open(os.path.join(K, "params", f"{label}.json"), "w"), indent=1)
