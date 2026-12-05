"""
compare_case09.py -- compares the electroThermalDEPFoam_v2 electric field of the periodic IDE
unit cell with the published Schwarz-Christoffel solution of Sun, Green & Morgan (2008)
(implemented in sc_ide_published.py, Eqs. (2), (4), (5) of J. Phys.: Conf. Ser. 142, 012029).

Cases:
  h60: kod/case_09_ide_analytic/runs/scM1, scM2, scM4 (w = g = 20 um, h = 60 um: geometry of
       the paper's Fig. 1(c)), 15 000 / 60 000 / 240 000 cells;
  h40: kod/case_08_zhang2018/runs/ideM1, ideM2, ideM4 (w = g = 20 um, h = 40 um), already run.
Mapping: OpenFOAM x in [0, 40 um] (electrode centre x = 0, edges x = 10 and 30 um, gap centre
x = 20 um), vertical y in [0, h]; potentials +-0.5 V -> paper V = 0.5 V, paper height X = y,
paper lateral Y = 20 um - x (x <= 20 um); x > 20 um by antisymmetry (Y = x - 20 um, phi -> -phi).

Quantities and errors (cell centres):
  phi (Eq. (4)) on lines, |E| = sqrt(E2) and grad|E|^2 (OpenFOAM gradE2 vs analytic derivative
  of Eq. (5));
  - lines at heights 2, 5, 10, 20, 30 um: max |phi err|/V, max rel |E| err, max |grad err| /
    max |grad exact| on the row, relative error of the row-averaged d|E|^2/dz;
  - edge rule: relative L2 error of grad|E|^2 and |E| in logarithmic bins of r_e/h_edge
    (8 bins per decade), r_e = distance to the nearer electrode edge;
  - regions r_e >= 2, 5, 10 um (whole cell): relative L2 errors;
  - observed order p = log2(e_coarse / e_fine) between successive meshes.
Outputs: compare_case09.json, compare_case09.npz
"""
import json
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from sc_ide_published import SunIDE  # noqa: E402

ROOT = os.path.dirname(HERE)
um = 1e-6
CASES = {"h60": (60 * um, [os.path.join(HERE, "runs", r) for r in ("scM1", "scM2", "scM4")]),
         "h40": (40 * um, [os.path.join(ROOT, "case_08_zhang2018", "runs", r)
                           for r in ("ideM1", "ideM2", "ideM4")])}
LINES = [2, 5, 10, 20, 30]
REGIONS = [2, 5, 10]


def read_internal(path):
    txt = open(path).read()
    s = txt[txt.index("internalField"):].split(None, 1)[1]
    s = s.split(None, 2)[2]
    n = int(s.split(None, 1)[0])
    body = s[s.index("(") + 1:]
    vals = []
    for line in body.splitlines():
        line = line.strip()
        if not line:
            continue
        if line == ")" or len(vals) == n:
            break
        vals.append([float(x) for x in line.strip("()").split()] if line.startswith("(") else float(line))
    return np.array(vals)


def exact_on_cells(S, x, y):
    left = x <= 20 * um
    Y = np.where(left, 20 * um - x, x - 20 * um)
    E2, gX, gY = S.E2_and_grad(y, Y)
    gx = np.where(left, -gY, gY)
    return E2, gx, gX


def phi_exact(S, x, y):
    left = x <= 20 * um
    Y = np.where(left, 20 * um - x, x - 20 * um)
    p = S.phi(y, Y)
    return np.where(left, p, -p)


def analyse(h, run):
    C = read_internal(os.path.join(run, "0", "C"))
    vol = read_internal(os.path.join(run, "0", "Vc"))
    E2n = read_internal(os.path.join(run, "final", "E2"))
    gn = read_internal(os.path.join(run, "final", "gradE2"))[:, :2]
    phin = read_internal(os.path.join(run, "final", "phiE"))
    par = json.load(open(os.path.join(run, "case_params.json")))
    hed = par["h_edge_x"]
    x, y = C[:, 0], C[:, 1]
    S = SunIDE(20 * um, 20 * um, h, 0.5)
    E2e, gxe, gye = exact_on_cells(S, x, y)
    ge = np.c_[gxe, gye]
    re = np.minimum(np.hypot(x - 10 * um, y), np.hypot(x - 30 * um, y))
    out = dict(cells=int(len(x)), h_edge=hed)
    errg = np.linalg.norm(gn - ge, axis=1)
    errE = np.abs(np.sqrt(E2n) - np.sqrt(E2e))
    # lines
    yr = np.round(y * 1e12).astype(np.int64)
    rows = np.unique(yr)
    lines = {}
    for zt in LINES:
        r = rows[np.argmin(np.abs(rows * 1e-12 - zt * um))]
        m = yr == r
        a = vol[m] / vol[m].sum()
        ph_e = phi_exact(S, x[m], y[m])
        lines[str(zt)] = dict(
            z_um=float(r * 1e-6),
            phi_maxerr_over_V=float(np.max(np.abs(phin[m] - ph_e)) / 0.5),
            E_maxrel=float(np.max(errE[m] / np.sqrt(E2e[m]))),
            gradE2_maxerr_over_rowmax=float(np.max(errg[m]) / np.max(np.linalg.norm(ge[m], axis=1))),
            dE2dz_rowavg_rel=float(abs(np.sum(a * gn[m, 1]) - np.sum(a * ge[m, 1])) / abs(np.sum(a * ge[m, 1]))),
            dE2dz_rowavg_exact=float(np.sum(a * ge[m, 1])))
    out["lines"] = lines
    # edge-rule bins
    s = re / hed
    edges = 10 ** np.arange(0, 5.01, 1 / 8)
    bins = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (s >= lo) & (s < hi)
        if m.sum() < 5:
            continue
        bins.append(dict(lo=float(lo), hi=float(hi), n=int(m.sum()),
                         g=float(np.sqrt(np.sum(vol[m] * errg[m] ** 2) / np.sum(vol[m] * np.sum(ge[m] ** 2, 1)))),
                         E=float(np.sqrt(np.sum(vol[m] * errE[m] ** 2) / np.sum(vol[m] * E2e[m])))))
    out["bins"] = bins
    for key, lev in (("g", 0.05), ("g", 0.01), ("E", 0.01), ("E", 0.001)):
        thr = None
        for i in range(len(bins)):
            if all(b[key] < lev for b in bins[i:]):
                thr = bins[i]["lo"]
                break
        out[f"threshold_{key}_{lev}"] = thr
    # regions
    reg = {}
    for d in REGIONS:
        m = re >= d * um
        reg[str(d)] = dict(
            g_L2=float(np.sqrt(np.sum(vol[m] * errg[m] ** 2) / np.sum(vol[m] * np.sum(ge[m] ** 2, 1)))),
            E_L2=float(np.sqrt(np.sum(vol[m] * errE[m] ** 2) / np.sum(vol[m] * E2e[m]))),
            g_max_over_max=float(np.max(errg[m]) / np.max(np.linalg.norm(ge[m], axis=1))))
    out["regions"] = reg
    out["_arrays"] = dict(s=s, errg_rel=errg / np.maximum(np.linalg.norm(ge, axis=1), 1e-300),
                          x=x, y=y, re=re)
    return out


def main():
    res, arrays = {}, {}
    for case, (h, runs) in CASES.items():
        res[case] = {}
        for run in runs:
            name = os.path.basename(run)
            o = analyse(h, run)
            arrays[f"{case}_{name}"] = o.pop("_arrays")
            res[case][name] = o
            print(case, name, o["cells"], "thr g 5%/1%:", o["threshold_g_0.05"], o["threshold_g_0.01"],
                  "regions:", {k: round(v["g_L2"], 5) for k, v in o["regions"].items()})
        names = list(res[case].keys())
        order = {}
        for a, b in zip(names[:-1], names[1:]):
            ra, rb = res[case][a], res[case][b]
            order[f"{a}->{b}"] = dict(
                lines_g={z: float(np.log2(ra["lines"][z]["gradE2_maxerr_over_rowmax"] / rb["lines"][z]["gradE2_maxerr_over_rowmax"])) for z in ra["lines"]},
                lines_E={z: float(np.log2(ra["lines"][z]["E_maxrel"] / rb["lines"][z]["E_maxrel"])) for z in ra["lines"]},
                lines_phi={z: float(np.log2(ra["lines"][z]["phi_maxerr_over_V"] / rb["lines"][z]["phi_maxerr_over_V"])) for z in ra["lines"]},
                regions_g={d: float(np.log2(ra["regions"][d]["g_L2"] / rb["regions"][d]["g_L2"])) for d in ra["regions"]})
        res[case]["observed_order"] = order
    json.dump(res, open(os.path.join(HERE, "compare_case09.json"), "w"), indent=1)
    np.savez_compressed(os.path.join(HERE, "compare_case09.npz"),
                        **{f"{k}_{q}": v[q] for k, v in arrays.items() for q in v})


if __name__ == "__main__":
    main()
