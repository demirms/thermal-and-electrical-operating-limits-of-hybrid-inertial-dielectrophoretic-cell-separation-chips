"""
audit_delrosal_conduction3d.py -- independent (no OpenFOAM) audit of the del Rosal et al. (2013) Joule
heating case (Lab Chip 13, 3119; doi:10.1039/c3lc50382h): checks of the published field definition
(Eq. 1 against the applied voltages printed in the text and Fig. 3), Joule power partition, and a
pure-conduction 3D finite-volume estimate of the temperature rise at a narrow section.

Model of the estimate (named choices):
  - periodic half cell of the interior of the channel: narrow section centred at x = 0 (half length
    100 um), followed by half a wide segment (L1/12 = 1.75 mm); x = 0 and x = Lx are symmetry planes
    (array of identical sections, i.e. upstream/downstream sections heat the cell as much as possible);
    z = 0 symmetry plane through the channel axis, z = Zb adiabatic;
  - advection neglected (conduction only): for a localised source this does not lower the peak much at
    the local Peclet numbers of the 2.13 uL/min case and removes the only heat path that does not go
    through the solids -- an estimate from above of the solid-limited rise;
  - layers: glass slide (t_g, k = 1.05) | channel 67 um (water k = 0.6, PDMS side walls k = 0.15) |
    PDMS 5 mm (k = 0.15); top face Robin with h_air = 10.58 W/m2K; bottom face variants:
    A Dirichlet 20 C (Peltier, ideal contact), B Robin h_c = 1000, C Robin h_c = 100 (poor contact),
    D adiabatic bottom (no stage at all; only the air on top -- infinite-array worst case);
  - Joule source sigma E^2 with E = E_nw in the narrow and E_nw W2/W1 in the wide sections (1D current
    conservation), sigma = 0.14 S/m constant.

Usage: python audit_delrosal_conduction3d.py [level]   (writes audit_delrosal_conduction3d.json)
"""
import json
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

SIG, KW, KG, KP = 0.14, 0.6, 1.05, 0.15
W1, W2, H = 587e-6, 53e-6, 67e-6
L1, LN, NSEC = 21e-3, 200e-6, 5
T_PDMS, H_AIR = 5e-3, 5.054 + 5.522
RHO, CP = 1000.0, 4184.0


def seg(L, n, R):
    """faces of one segment of length L with n cells, last/first cell ratio R"""
    if abs(R - 1) < 1e-12:
        return np.linspace(0, L, n + 1)
    r = R ** (1.0 / (n - 1))
    d = L * (r - 1) / (r ** n - 1) * r ** np.arange(n)
    return np.concatenate([[0.0], np.cumsum(d)])


def faces(segments, x0=0.0):
    out = [np.array([x0])]
    for L, n, R in segments:
        f = seg(L, n, R)
        out.append(out[-1][-1] + f[1:])
    return np.concatenate(out)


def build(level, tg, Zb):
    m = level
    nr = lambda n: max(2, int(round(n * m)))
    xf = faces([(LN / 2, nr(10), 1.0), (L1 / 12, nr(30), 40.0)])
    yf = faces([(tg, nr(18), 1 / 30.0), (H, nr(8), 1.0), (T_PDMS, nr(20), 60.0)], x0=-tg)
    zf = faces([(W2 / 2, nr(5), 1.0), ((W1 - W2) / 2, nr(12), 4.0), (Zb - W1 / 2, nr(20), 60.0)])
    return xf, yf, zf


def solve(level, tg, Zb, bottom, e_vcm, src="all"):
    xf, yf, zf = build(level, tg, Zb)
    xc, yc, zc = 0.5 * (xf[1:] + xf[:-1]), 0.5 * (yf[1:] + yf[:-1]), 0.5 * (zf[1:] + zf[:-1])
    dx, dy, dz = np.diff(xf), np.diff(yf), np.diff(zf)
    nx, ny, nz = len(xc), len(yc), len(zc)
    X, Y, Z = np.meshgrid(xc, yc, zc, indexing="ij")
    narrow = X < LN / 2
    chan = (Y > 0) & (Y < H)
    fluid = chan & (((Z < W2 / 2) & narrow) | ((Z < W1 / 2) & ~narrow))
    k = np.where(Y < 0, KG, np.where(fluid, KW, KP))
    E = e_vcm * 100.0
    e2 = np.where(narrow, E ** 2, (E * W2 / W1) ** 2)
    q = np.where(fluid, SIG * e2, 0.0)
    if src == "narrow":
        q = np.where(narrow, q, 0.0)
    elif src == "wide":
        q = np.where(narrow, 0.0, q)
    DX, DY, DZ = np.meshgrid(dx, dy, dz, indexing="ij")
    vol = DX * DY * DZ
    N = nx * ny * nz
    idx = np.arange(N).reshape(nx, ny, nz)
    rows, cols, vals = [], [], []
    diag = np.zeros((nx, ny, nz))
    rhs = (q * vol).copy()

    def couple(ax, d):
        sl0 = [slice(None)] * 3
        sl1 = [slice(None)] * 3
        sl0[ax] = slice(0, -1)
        sl1[ax] = slice(1, None)
        sl0, sl1 = tuple(sl0), tuple(sl1)
        A = {0: DY * DZ, 1: DX * DZ, 2: DX * DY}[ax][sl0]
        h0 = {0: DX, 1: DY, 2: DZ}[ax][sl0] / 2
        h1 = {0: DX, 1: DY, 2: DZ}[ax][sl1] / 2
        G = A / (h0 / k[sl0] + h1 / k[sl1])
        i0, i1 = idx[sl0].ravel(), idx[sl1].ravel()
        g = G.ravel()
        rows.extend([i0, i1]); cols.extend([i1, i0]); vals.extend([-g, -g])
        diag[sl0] += G
        diag[sl1] += G

    for ax in range(3):
        couple(ax, None)
    # top Robin (air through h_air), y = max
    Gt = (DX * DZ)[:, -1, :] / (DY[:, -1, :] / 2 / k[:, -1, :] + 1.0 / H_AIR)
    diag[:, -1, :] += Gt
    # bottom
    if bottom != "adiabatic":
        hb = 1e12 if bottom == "dirichlet" else float(bottom)
        Gb = (DX * DZ)[:, 0, :] / (DY[:, 0, :] / 2 / k[:, 0, :] + 1.0 / hb)
        diag[:, 0, :] += Gb
    else:
        Gb = np.zeros_like(Gt)
    rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(diag.ravel())
    Am = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    Am = Am.tocsr()
    dinv = 1.0 / Am.diagonal()
    M = spl.LinearOperator((N, N), matvec=lambda v: dinv * v)
    Tv, info = spl.cg(Am, rhs.ravel(), rtol=1e-11, maxiter=200000, M=M)
    if info != 0:
        print("cg info", info, flush=True)
    T = Tv.reshape(nx, ny, nz)
    # spot: confocal spot (radius ~7 um) at the narrow-section centre, depth-averaged over the channel
    spot = (X < 7e-6 + 1e-12) & (Z < 7e-6 + 1e-12) & chan
    if not spot.any():
        spot = (X == xc[0]) & (Z == zc[0]) & chan
    P = float(np.sum(q * vol))
    loss = float(np.sum(Gt * T[:, -1, :]) + np.sum(Gb * T[:, 0, :]))
    return dict(cells=int(N), P_halfcell_W=P, balance_rel=abs(loss - P) / P,
                spot_K=float(T[spot].mean()), fluid_max_K=float(T[fluid].max()),
                wide_mid_K=float(T[(X > xf[-1] * 0.9) & (Z < 1e-4) & chan].mean()))


def main():
    out = {}
    # 1. field definition: Eq. 1 against the applied voltages printed in the paper
    Leq = L1 * W2 / W1 + NSEC * LN
    out["eq1"] = dict(L_eq_m=Leq, V_at_500=500e2 * Leq, V_at_800=800e2 * Leq,
                      paper_V_at_500=145.0, paper_V_at_800=232.0,
                      alt_nominal_V_over_Ltot_V_at_800=800e2 * (L1 + NSEC * LN),
                      alt_E_wide_800_V=800e2 * (L1 + NSEC * LN * W1 / W2))
    # 2. Joule power partition at 800 V/cm
    E = 800e2
    Pn = SIG * E ** 2 * LN * W2 * H
    Pw = SIG * (E * W2 / W1) ** 2 * L1 * W1 * H
    R = NSEC * LN / (SIG * W2 * H) + L1 / (SIG * W1 * H)
    V = E * Leq
    rcq = RHO * CP * 2.13e-9 / 60
    out["power_800"] = dict(P_narrow_each_W=Pn, P_narrow_total_W=NSEC * Pn, P_wide_total_W=Pw,
                            P_total_W=NSEC * Pn + Pw, V2_over_R_W=V ** 2 / R, current_uA=V / R * 1e6,
                            rhoCpQ_2p13_W_per_K=rcq, adiabatic_rise_per_narrow_K=Pn / rcq,
                            adiabatic_outlet_K=(NSEC * Pn + Pw) / rcq,
                            fluid_layer_bound_narrow_K=SIG * E ** 2 * H ** 2 / (2 * KW))
    # 3. conduction estimates
    lev = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    cases = []
    for name, tg, Zb, bot, srcs in [
        ("A_dirichlet_tg1_lev", 1e-3, 6e-3, "dirichlet", ("all", "narrow", "wide")),
        ("A_dirichlet_tg0.5", 0.5e-3, 6e-3, "dirichlet", ("all",)),
        ("A_dirichlet_tg2", 2e-3, 6e-3, "dirichlet", ("all",)),
        ("A_dirichlet_tg1_Zb12.5", 1e-3, 12.5e-3, "dirichlet", ("all",)),
        ("B_hc1000_tg1", 1e-3, 12.5e-3, "1000", ("all",)),
        ("C_hc100_tg1", 1e-3, 12.5e-3, "100", ("all",)),
        ("D_adiabatic_bottom_tg1", 1e-3, 12.5e-3, "adiabatic", ("all", "narrow")),
    ]:
        for s in srcs:
            t0 = time.time()
            r = solve(lev, tg, Zb, bot, 800.0, s)
            r.update(case=name, source=s, level=lev, wall_s=round(time.time() - t0, 1))
            print(json.dumps(r), flush=True)
            cases.append(r)
    out["conduction_800Vcm"] = cases
    # grid check on the reference case
    r2 = solve(lev * 1.25, 1e-3, 6e-3, "dirichlet", 800.0, "all")
    r2.update(case="A_dirichlet_tg1_fine", level=lev * 1.25)
    print(json.dumps(r2), flush=True)
    out["grid_check"] = r2
    json.dump(out, open(__file__.replace(".py", ".json"), "w"), indent=1)
    print(json.dumps({k: out[k] for k in ("eq1", "power_800")}, indent=1))


if __name__ == "__main__":
    main()
