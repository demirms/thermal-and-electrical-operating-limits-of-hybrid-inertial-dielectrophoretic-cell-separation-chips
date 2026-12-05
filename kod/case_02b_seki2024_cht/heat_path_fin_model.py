"""Heat-path model of the Seki & Tada (2024) device: effective h seen by the unit cell.

Purpose
    The 100-um unit cell (case_02b) needs an outer boundary condition. It is derived from the real heat path - lateral conduction in the
    50 x 90 mm glass plate stack and contact with the microscope stage - not by
    fitting. This script solves the 2D fin (plate) equation of the stack

        div(kt grad theta) - (h_top + h_bot(x, y)) theta + q'' S(x, y) = 0

    on the 50 x 90 mm footprint (theta = T - T0, edges adiabatic), with a uniform
    flux q'' on the channel footprint S (10 mm x 36 mm, centred), and returns
        h_eff      = q'' / mean(theta over S)                  [W/m2K]
        h_eff_top  = (heat leaving the top face)    / (A_S mean theta_S)
        h_eff_bot  = (heat leaving the bottom face) / (A_S mean theta_S)
    The result is independent of q'' because all coefficients are constant
    (natural convection evaluated at a representative theta_ref, see below).

Scenarios (uncertainty band, not a fit; parameters):
    low      free plate in air: natural convection (Seki Table 1 coefficients
             0.54 top / 0.27 bottom, L = 6.0e-2 m) + radiation, no stage contact
    nominal  as low, plus stage contact on 5-mm bands along the four plate edges
    high     as low on top; whole bottom face in contact with the stage

Run: py kod/case_02b_seki2024_cht/heat_path_fin_model.py
Output: printed table and heat_path_fin_results.csv (same folder).
"""
import os
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))

# ---- geometry (Seki & Tada 2024)
LX, LY = 50e-3, 90e-3            # plate footprint, Sec. 3.1 p. 8 (50 mm x 90 mm)
CH_W, CH_L = 10e-3, 36e-3        # channel footprint, Sec. 3.1 p. 9 / Sec. 3.3 (B = 10 mm, X = 36 mm)
T_BOT, T_MID, T_TOP = 0.4e-3, 0.5e-3, 1.1e-3   # bottom glass, spacer/channel, top ITO glass (Fig. 4b)
K_GLASS, K_WATER = 1.05, 0.603   # Table 3
K_SILICONE = 0.2                 # silicone rubber spacer: assumed handbook order (to be verified)

# ---- air side (Seki Table 3, Table 1, Eq. 8-9)
K_AIR, NU_AIR, BETA_AIR, PR_AIR, G = 2.57e-2, 1.50e-5, 3.41e-3, 0.71, 9.81
L_CHAR = 6.0e-2                  # L = 4A/l, Table 2
C_TOP, C_BOT = 0.54, 0.27        # Table 1 (McAdams top; Fishenden & Saunders bottom)
EPS_GLASS = 0.92                 # glass emissivity: handbook order (to be verified)
SIGMA_SB = 5.670e-8
T0 = 293.0
THETA_REF = 10.0                 # representative plate temperature rise for h_nc and h_rad [K]

# ---- stage contact
DELTA_GAP = 25e-6                # mean air gap of a dry glass-metal contact (assumption)
H_CONTACT = K_AIR / DELTA_GAP    # ~1.0e3 W/m2K; stage taken isothermal at T0
EDGE_BAND = 5e-3                 # nominal: support bands along the plate edges


def air_h(theta):
    ra = G * BETA_AIR * theta * L_CHAR**3 * PR_AIR / NU_AIR**2
    h_top = K_AIR / L_CHAR * C_TOP * ra**0.25
    h_bot = K_AIR / L_CHAR * C_BOT * ra**0.25
    tm = T0 + theta / 2
    h_rad = 4 * EPS_GLASS * SIGMA_SB * tm**3
    return h_top, h_bot, h_rad


def solve(scenario, dx):
    nx, ny = int(round(LX / dx)), int(round(LY / dx))
    x = (np.arange(nx) + 0.5) * dx
    y = (np.arange(ny) + 0.5) * dx
    X, Y = np.meshgrid(x, y, indexing="ij")
    S = (np.abs(X - LX / 2) < CH_W / 2) & (np.abs(Y - LY / 2) < CH_L / 2)
    kt = K_GLASS * (T_BOT + T_TOP) + np.where(S, K_WATER, K_SILICONE) * T_MID
    h_nt, h_nb, h_r = air_h(THETA_REF)
    htop = np.full((nx, ny), h_nt + h_r)
    hbot = np.full((nx, ny), h_nb + h_r)
    if scenario == "nominal":
        edge = (X < EDGE_BAND) | (X > LX - EDGE_BAND) | (Y < EDGE_BAND) | (Y > LY - EDGE_BAND)
        hbot = np.where(edge, H_CONTACT, hbot)
    elif scenario == "high":
        hbot = np.full((nx, ny), H_CONTACT)
    N = nx * ny
    idx = np.arange(N).reshape(nx, ny)
    rows, cols, vals = [], [], []
    diag = (htop + hbot).ravel() * dx * dx
    # face conductances (harmonic mean of kt), adiabatic outer edges
    for (a, b) in [((slice(0, -1), slice(None)), (slice(1, None), slice(None))),
                   ((slice(None), slice(0, -1)), (slice(None), slice(1, None)))]:
        ka, kb = kt[a], kt[b]
        g = 2 * ka * kb / (ka + kb)          # * dx / dx
        ia, ib = idx[a].ravel(), idx[b].ravel()
        g = g.ravel()
        rows += [ia, ib]
        cols += [ib, ia]
        vals += [-g, -g]
        np.add.at(diag, ia, g)
        np.add.at(diag, ib, g)
    rows.append(np.arange(N)); cols.append(np.arange(N)); vals.append(diag)
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    q = 1000.0                            # W/m2 on S (result independent of q)
    rhs = (q * S * dx * dx).ravel()
    th = spla.spsolve(A.tocsc(), rhs).reshape(nx, ny)
    a_s = S.sum() * dx * dx
    th_s = th[S].mean()
    qin = q * a_s
    q_top = np.sum(htop * th) * dx * dx
    q_bot = np.sum(hbot * th) * dx * dx
    return dict(scenario=scenario, dx_mm=dx * 1e3, h_eff=q / th_s,
                h_eff_top=q_top / (a_s * th_s), h_eff_bot=q_bot / (a_s * th_s),
                balance=(q_top + q_bot - qin) / qin, theta_S_max_over_mean=th[S].max() / th_s,
                theta_corner_over_mean=th[0, 0] / th_s)


def main():
    global THETA_REF
    h_nt, h_nb, h_r = air_h(THETA_REF)
    print(f"air side at theta_ref = {THETA_REF} K: h_nc,top = {h_nt:.3f}, h_nc,bot = {h_nb:.3f}, "
          f"h_rad = {h_r:.3f} W/m2K; h_contact = {H_CONTACT:.1f} W/m2K")
    kt_s = K_GLASS * (T_BOT + T_TOP) + K_WATER * T_MID
    print(f"stack in-plane conductance kt = {kt_s:.4e} W/K (channel zone)")
    res = []
    for sc in ["low", "nominal", "high"]:
        for dx in [0.5e-3, 0.25e-3]:
            r = solve(sc, dx)
            res.append(r)
            print(" | ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
    # sensitivity of the low scenario to theta_ref (natural convection nonlinearity)
    for tr in [5.0, 20.0]:
        THETA_REF = tr
        r = solve("low", 0.5e-3)
        print(f"low, theta_ref = {tr} K: h_eff = {r['h_eff']:.4g}")
    THETA_REF = 10.0
    keys = list(res[0].keys())
    with open(os.path.join(HERE, "heat_path_fin_results.csv"), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in res:
            f.write(",".join(str(r[k]) for k in keys) + "\n")


if __name__ == "__main__":
    main()
