"""
field_profile_case08.py -- post-processing of the IDE unit-cell electric runs (ideM1, ideM2,
ideM4) of the Zhang et al. (2018) reproduction.

For every mesh: row averages over the electrode period (x in [0, 40 um]) at each cell-row
height z of
  E2 = |E_rms|^2 (1 V RMS between the combs),  dE2/dz (OpenFOAM gradE2, z component),
  min / max of dE2/dz over x, the finite-difference derivative of the row-averaged E2,
and the x-integrated Joule-power factor  int |E|^2 dA  (per unit finger length, per period).
Checks:
  * mesh convergence of <dE2/dz> at z = 3, 4, 6, 8, 10, 15, 20, 25 um, observed order;
  * analytic far field of the fundamental Fourier mode with an insulating top wall:
    <dE2/dz> proportional to sinh(2k(H - z)), k = 2 pi / (2 (w + g)) = 2 pi / 80 um;
  * gradE2 row average vs d<E2>/dz.
Outputs: profiles_case08.npz, field_profile_case08.json
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = ["ideM1", "ideM2", "ideM4"]
H = 40e-6
LAM = 80e-6
K = 2 * np.pi / LAM


def read_internal(path):
    txt = open(path).read()
    s = txt[txt.index("internalField"):].split(None, 1)[1]
    if s.startswith("uniform"):
        raise ValueError("uniform field")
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


def profile(run):
    d = os.path.join(HERE, "runs", run)
    C = read_internal(os.path.join(d, "0", "C"))
    V = read_internal(os.path.join(d, "0", "Vc"))
    g = read_internal(os.path.join(d, "final", "gradE2"))
    galt = read_internal(os.path.join(d, "final", "gradE2Alt"))
    E2 = read_internal(os.path.join(d, "final", "E2"))
    par = json.load(open(os.path.join(d, "case_params.json")))
    zr = np.round(C[:, 1] * 1e12).astype(np.int64)
    zs = np.unique(zr)
    dz = 5e-6
    area = V / dz
    out = dict(z=[], E2=[], dE2=[], dE2alt=[], dmin=[], dmax=[], dE2_at0=[], dE2_at10=[], dE2_at20=[])
    for zz in zs:
        m = zr == zz
        a = area[m]
        x = C[m, 0]
        w = a / a.sum()
        out["z"].append(zz * 1e-12)
        out["E2"].append(np.sum(w * E2[m]))
        out["dE2"].append(np.sum(w * g[m, 1]))
        out["dE2alt"].append(np.sum(w * galt[m, 1]))
        out["dmin"].append(g[m, 1].min())
        out["dmax"].append(g[m, 1].max())
        # local values above electrode centre (x -> 0), electrode edge (10 um), gap centre (20 um)
        out["dE2_at0"].append(g[m, 1][np.argmin(np.abs(x - 0.0))])
        out["dE2_at10"].append(g[m, 1][np.argmin(np.abs(x - 10e-6))])
        out["dE2_at20"].append(g[m, 1][np.argmin(np.abs(x - 20e-6))])
    out = {k: np.array(v) for k, v in out.items()}
    out["joule_factor"] = float(np.sum(E2 * area))  # int |E|^2 dA over the half period [V^2]
    out["par"] = par
    return out


def interp(p, key, z):
    return np.interp(z, p["z"], p[key])


def main():
    P = {r: profile(r) for r in RUNS}
    zq = np.array([3, 4, 6, 8, 10, 15, 20, 25]) * 1e-6
    res = dict(z_um=(zq * 1e6).tolist(), meshes={})
    for r in RUNS:
        p = P[r]
        res["meshes"][r] = dict(cells=p["par"]["cells"], h_edge_um=p["par"]["h_edge_x"] * 1e6,
                                h_wall_um=p["par"]["h_wall_z"] * 1e6,
                                h_max_um=max(p["par"]["h_max_x"], p["par"]["h_max_z"]) * 1e6,
                                dE2dz=interp(p, "dE2", zq).tolist(),
                                E2=interp(p, "E2", zq).tolist(),
                                joule_factor=p["joule_factor"])
    f1, f2, f4 = (interp(P[r], "dE2", zq) for r in RUNS)
    res["rel_diff_M1_M4"] = ((f1 - f4) / f4).tolist()
    res["rel_diff_M2_M4"] = ((f2 - f4) / f4).tolist()
    with np.errstate(divide="ignore", invalid="ignore"):
        res["observed_order"] = (np.log(np.abs((f1 - f2) / (f2 - f4))) / np.log(2)).tolist()
    # Richardson estimate (order from data clipped to [1, 2]) of the M4 error
    p4 = P["ideM4"]
    # analytic far-field shape check on M4
    zz = p4["z"]
    shape = np.sinh(2 * K * (H - zz))
    ref = np.interp(20e-6, zz, p4["dE2"]) / np.sinh(2 * K * (H - 20e-6))
    ratio = p4["dE2"] / (ref * shape)
    res["farfield_ratio_M4"] = {f"{zv*1e6:.0f}": float(np.interp(zv, zz, ratio))
                                for zv in [3e-6, 5e-6, 8e-6, 10e-6, 15e-6, 20e-6, 25e-6, 30e-6, 35e-6]}
    # gradE2 average vs FD of averaged E2
    fd = np.gradient(p4["E2"], zz)
    res["fd_vs_gradE2_M4"] = {f"{zv*1e6:.0f}": float(np.interp(zv, zz, fd) / np.interp(zv, zz, p4["dE2"]))
                              for zv in [3e-6, 5e-6, 10e-6, 20e-6, 30e-6]}
    # lateral (x) non-uniformity of dE2/dz on M4
    res["x_nonuniformity_M4"] = {f"{zv*1e6:.0f}": dict(
        min_over_mean=float(np.interp(zv, zz, p4["dmin"] / p4["dE2"])),
        max_over_mean=float(np.interp(zv, zz, p4["dmax"] / p4["dE2"])))
        for zv in [3e-6, 5e-6, 8e-6, 10e-6, 15e-6, 20e-6]}
    # decay length of <E2> between 10 and 20 um
    e10, e20 = np.interp(10e-6, zz, p4["E2"]), np.interp(20e-6, zz, p4["E2"])
    res["E2_decay_rate_10_20_per_um"] = float(np.log(e10 / e20) / 10.0)
    res["2k_per_um"] = float(2 * K * 1e-6)
    np.savez(os.path.join(HERE, "profiles_case08.npz"),
             **{f"{r}_{k}": v for r in RUNS for k, v in P[r].items() if isinstance(v, np.ndarray)})
    json.dump(res, open(os.path.join(HERE, "field_profile_case08.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
