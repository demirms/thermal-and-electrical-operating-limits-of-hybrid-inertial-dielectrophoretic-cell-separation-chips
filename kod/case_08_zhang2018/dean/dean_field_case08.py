"""
dean_field_case08.py -- linear (small-curvature) Dean secondary flow in the 200 x 40 um
rectangular cross-section of the Zhang et al. (2018) serpentine, per unit "curvature x length".

Model (named choices):
  * Axial flow: fully developed duct flow u(y,z) (Fourier series, Q = 300 uL/min; functions of
    thresholds_case08.py).
  * Secondary flow at first order in the curvature delta = D_h/R (asymptotic approximation; the
    nonlinear secondary inertia v.grad v, O(De^2), is neglected): Stokes problem in the
    cross-section driven by the centrifugal body force f_y = rho u^2 / R (y radial, outward):
        mu lap v - grad p + f_y e_y = 0,  div v = 0,  v = 0 on the walls.
    Stream function v_y = d psi/dz, v_z = -d psi/dy  ->  mu lap^2 psi = -d f_y / dz,
    psi = d psi/dn = 0 on the walls (13-point biharmonic stencil, ghost nodes).
  * Bend integral: for a bend of turning angle theta, int f dx = rho u^2 theta (independent of R).
    Because the secondary problem is linear and v -> 0 far up/downstream, the axial integral of
    the secondary velocity over a whole bend, int v dx, equals the steady field for forcing
    rho u^2 theta, i.e. theta * V1 with V1 the field for f_y = rho u^2 (the u d/dx term integrates
    to zero). Hence V1 [m^2/s] is all that is needed; R and the development length drop out.
Checks: (i) wide-channel limit: the analytic plane solution mu v'' = P - rho u^2, v(0)=v(H)=0,
int v dz = 0 (sympy, exact polynomial) vs the duct centre line for W/H = 5 and a W/H = 20 run;
(ii) grid refinement (1 um and 0.5 um); (iii) zero net lateral flux at every y.
Output: dean_field_case08.npz (y, z, u, V1y, V1z on the 1 um and 0.5 um grids),
dean_field_case08.json.
"""
import json
import os
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import sympy as sy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import thresholds_case08 as T  # noqa: E402

RHO, MU = T.RHO, T.MU
H = T.H


def duct_field(W, ny, nz, Q):
    y = np.linspace(-W / 2, W / 2, ny)
    z = np.linspace(0, H, nz)
    Y, Z = np.meshgrid(y, z, indexing="ij")
    Wsave = T.W
    T.W = W
    U = T.duct_u(Y, Z)
    q = np.trapezoid(np.trapezoid(U, z, axis=1), y)
    T.W = Wsave
    return y, z, U * Q / q


def solve_psi(y, z, rhs):
    """mu lap^2 psi = rhs on the interior, psi = dpsi/dn = 0 on the boundary (ghost = mirror)."""
    ny, nz = len(y), len(z)
    hy, hz = y[1] - y[0], z[1] - z[0]
    ni, nj = ny - 2, nz - 2              # interior unknowns
    N = ni * nj

    def idx(i, j):
        return (i - 1) * nj + (j - 1)

    rows, cols, vals = [], [], []
    cy4, cz4, cyz = 1 / hy ** 4, 1 / hz ** 4, 2 / (hy ** 2 * hz ** 2)
    # stencil of lap^2 = d4y + 2 d2y d2z + d4z
    st = {}
    st[(0, 0)] = 6 * cy4 + 6 * cz4 + 4 * cyz
    st[(1, 0)] = st[(-1, 0)] = -4 * cy4 - 2 * cyz
    st[(0, 1)] = st[(0, -1)] = -4 * cz4 - 2 * cyz
    st[(2, 0)] = st[(-2, 0)] = cy4
    st[(0, 2)] = st[(0, -2)] = cz4
    for d in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
        st[d] = cyz
    # corner terms of 2 d2y d2z: 2/(hy^2 hz^2) = cyz
    for i in range(1, ny - 1):
        for j in range(1, nz - 1):
            r = idx(i, j)
            for (di, dj), c in st.items():
                ii, jj = i + di, j + dj
                # ghost nodes outside the boundary: psi(-1) = psi(1) (zero normal derivative)
                if ii < 0:
                    ii = -ii
                if ii > ny - 1:
                    ii = 2 * (ny - 1) - ii
                if jj < 0:
                    jj = -jj
                if jj > nz - 1:
                    jj = 2 * (nz - 1) - jj
                if ii in (0, ny - 1) or jj in (0, nz - 1):
                    continue            # psi = 0 on the wall
                rows.append(r)
                cols.append(idx(ii, jj))
                vals.append(c * MU)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
    b = rhs[1:-1, 1:-1].ravel()
    psi_in = spla.spsolve(A.tocsc(), b)
    psi = np.zeros((ny, nz))
    psi[1:-1, 1:-1] = psi_in.reshape(ni, nj)
    return psi


def dean_V1(W, ny, nz, Q):
    y, z, U = duct_field(W, ny, nz, Q)
    f = RHO * U ** 2                       # forcing per unit curvature-length (theta = 1)
    dfdz = np.gradient(f, z, axis=1, edge_order=2)
    psi = solve_psi(y, z, -dfdz)
    Vy = np.gradient(psi, z, axis=1, edge_order=2)
    Vz = -np.gradient(psi, y, axis=0, edge_order=2)
    return y, z, U, Vy, Vz, psi


def plane_analytic(Um, zs):
    s, P, Hs, U0 = sy.symbols("s P H U0", real=True)
    zz = sy.symbols("z", real=True)
    u = 4 * U0 * zz / Hs * (1 - zz / Hs)
    v = sy.Function("v")
    # mu v'' = P - rho u^2 ; integrate twice with v(0)=v(H)=0, then int v = 0 fixes P
    C1, C2 = sy.symbols("C1 C2")
    rhs = (P - RHO * u ** 2) / MU
    v1 = sy.integrate(rhs, zz) + C1
    v0 = sy.integrate(v1, zz) + C2
    sol = sy.solve([v0.subs(zz, 0), v0.subs(zz, Hs)], [C1, C2])
    v0 = v0.subs(sol)
    Ps = sy.solve(sy.integrate(v0, (zz, 0, Hs)), P)[0]
    v0 = sy.simplify(v0.subs(P, Ps))
    f = sy.lambdify(zz, v0.subs({Hs: H, U0: Um}), "numpy")
    return f(zs), str(sy.factor(v0))


def main():
    out = {}
    Q = T.Q
    res = {}
    for tag, (W, ny, nz) in {"g1": (T.W, 201, 41), "g05": (T.W, 401, 81),
                             "wide20": (20 * H, 801, 41)}.items():
        y, z, U, Vy, Vz, psi = dean_V1(W, ny, nz, Q if tag != "wide20" else Q * 4)
        res[tag] = dict(y=y, z=z, U=U, Vy=Vy, Vz=Vz)
        flux = np.trapezoid(Vy, z, axis=1)
        out[tag] = dict(W=W, ny=ny, nz=nz, Umax=float(U.max()),
                        Vy_max=float(Vy.max()), Vy_min=float(Vy.min()),
                        Vz_absmax=float(np.abs(Vz).max()),
                        net_lateral_flux_rel=float(np.abs(flux).max() / (np.abs(Vy).max() * H)))
        # zero crossings of Vy(z) at the centre line
        jc = ny // 2
        vc = Vy[jc]
        zc = [float(z[k] - vc[k] * (z[k + 1] - z[k]) / (vc[k + 1] - vc[k]))
              for k in range(len(z) - 1) if vc[k] * vc[k + 1] < 0]
        out[tag]["Vy_zero_crossings_um_centre"] = [v * 1e6 for v in zc]
        # plane analytic with the local centre velocity
        Uc = float(U[jc].max())
        va, expr = plane_analytic(Uc, z)
        out[tag]["plane_analytic_expr"] = expr
        out[tag]["centre_vs_plane_maxrel"] = float(np.abs(vc - va).max() / np.abs(va).max())
        out[tag]["centre_peak_ratio_duct_over_plane"] = float(vc.max() / va.max())
    # grid refinement: g1 vs g05 on the g1 nodes
    a, b = res["g1"], res["g05"]
    Vyb = b["Vy"][::2, ::2]
    Vzb = b["Vz"][::2, ::2]
    out["grid_Vy_maxdiff_rel"] = float(np.abs(a["Vy"] - Vyb).max() / np.abs(Vyb).max())
    out["grid_Vz_maxdiff_rel"] = float(np.abs(a["Vz"] - Vzb).max() / np.abs(Vzb).max())
    # Dean number for reference (R not defined for the sharp corners: two named values)
    Dh = 2 * T.W * H / (T.W + H)
    Re = RHO * (Q / (T.W * H)) * Dh / MU
    out["De_R"] = {f"{R*1e6:.0f}um": Re * np.sqrt(Dh / (2 * R)) for R in [100e-6, 350e-6]}
    # implied steady secondary velocity for a bend of radius R (V1/R) at the core
    out["Vy_max_steady_R100um_mps"] = out["g1"]["Vy_max"] / 100e-6
    out["Vy_max_steady_R350um_mps"] = out["g1"]["Vy_max"] / 350e-6
    np.savez(os.path.join(HERE, "dean_field_case08.npz"),
             **{f"{t}_{k}": v for t in ["g1", "g05"] for k, v in res[t].items()})
    json.dump(out, open(os.path.join(HERE, "dean_field_case08.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
