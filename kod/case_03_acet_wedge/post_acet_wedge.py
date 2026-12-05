"""
post_acet_wedge.py -- compares an electroThermalDEPFoam_v2 run of the ACET
wedge case with the exact solution (acet_wedge_exact.py).

Outputs (appended / written in <caseDir>):
  errors.json   relative errors of T, phiE, u, |E|^2, grad|E|^2 (both forms)
  profile.csv   theta, r*u_r (numerical) and exact r*u_r for every cell
Quantities:
  eT      max|T - Tex| / max(Tex - T0)
  ephi    max|phi - phiex| / V
  eU_L2   ||U - Uex||_2 / ||Uex||_2, cell-volume weighted, whole domain
  eU_L2_core  same for 2 r1 <= r <= r2/2
  Q       max over cells of r |u|   (exact: max |f'| = K/(48 pi^2))
  eQ      (Q - Qex)/Qex with Qex the exact r|u| maximum over the same cell centres
  egradE2, egradE2Alt   relative L2 errors of the two grad|E|^2 forms
                        (whole domain and core band)

Usage (WSL): python3 post_acet_wedge.py <caseDir> <timeDir>
"""
import os
import sys
import json
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from acet_wedge_exact import exact, fprime


def read_internal(path):
    txt = open(path).read()
    i = txt.index("internalField")
    s = txt[i:].split(None, 1)[1]
    if s.startswith("uniform"):
        raise ValueError(f"uniform field {path}")
    s = s.split(None, 1)[1]           # drop 'nonuniform'
    s = s.split(None, 1)[1]           # drop List<...>
    n = int(s.split(None, 1)[0])
    body = s[s.index("(") + 1:]
    vals = []
    for line in body.splitlines():
        line = line.strip()
        if not line:
            continue
        if line == ")":
            break
        if line.startswith("("):
            vals.append([float(x) for x in line.strip("()").split()])
        else:
            vals.append(float(line))
        if len(vals) == n:
            break
    return np.array(vals)


def main(case, tdir):
    P = json.load(open(f"{case}/case_params.json"))
    C = read_internal(f"{case}/0/C")[:, :2]
    Vol = read_internal(f"{case}/0/Vc")
    ex = exact(C, P)
    U = read_internal(f"{case}/{tdir}/U")[:, :2]
    T = read_internal(f"{case}/{tdir}/T")
    phi = read_internal(f"{case}/{tdir}/phiE")
    g1 = read_internal(f"{case}/{tdir}/gradE2")[:, :2]
    g2 = read_internal(f"{case}/{tdir}/gradE2Alt")[:, :2]
    r, th = ex["r"], ex["theta"]
    core = (r >= 2 * P["r1"]) & (r <= 0.5 * P["r2"])
    Uex = np.c_[ex["Ux"], ex["Uy"]]
    gex = np.c_[ex["gradE2x"], ex["gradE2y"]]

    def l2(a, b, m=None):
        m = np.ones(len(a), bool) if m is None else m
        w = Vol[m]
        d = np.sum(w * np.sum((a[m] - b[m]) ** 2, axis=1))
        return float(np.sqrt(d / np.sum(w * np.sum(b[m] ** 2, axis=1))))

    ur = U[:, 0] * np.cos(th) + U[:, 1] * np.sin(th)
    rq = r * np.hypot(U[:, 0], U[:, 1])
    rq_ex = r * np.abs(ex["ur"])
    Qex_cont = float(np.max(np.abs(fprime(np.linspace(0, np.pi, 20001), P))))
    out = dict(
        case=os.path.basename(case.rstrip("/")), time=tdir, ncells=len(T),
        V=P["V"], nth=P["nth"], nr=P["nr"], Lambda=float(ex["Lambda"]),
        dTmax_exact=float(np.max(ex["T"] - P["T0"])),
        dTmax_num=float(np.max(T - P["T0"])),
        eT=float(np.max(np.abs(T - ex["T"])) / np.max(ex["T"] - P["T0"])),
        ephi=float(np.max(np.abs(phi - ex["phi"])) / P["V"]),
        eU_L2=l2(U, Uex), eU_L2_core=l2(U, Uex, core),
        Q=float(np.max(rq)), Qex_cells=float(np.max(rq_ex)), Qex_continuous=Qex_cont,
        eQ=float((np.max(rq) - np.max(rq_ex)) / np.max(rq_ex)),
        egradE2=l2(g1, gex), egradE2Alt=l2(g2, gex),
        egradE2_core=l2(g1, gex, core), egradE2Alt_core=l2(g2, gex, core),
        Umax_num=float(np.max(np.hypot(U[:, 0], U[:, 1]))),
    )
    json.dump(out, open(f"{case}/errors.json", "w"), indent=1)
    np.savetxt(f"{case}/profile.csv", np.c_[r, th, r * ur, r * ex["ur"]],
               delimiter=",", header="r,theta,r_ur_num,r_ur_exact", comments="")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
