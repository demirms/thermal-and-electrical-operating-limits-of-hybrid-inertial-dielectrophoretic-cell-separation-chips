"""traj_case07.py -- capture criterion for the tilted electrode pair of Dalili et al. (2020):
critical flow rate per V^2 for >= 99 % particle deflection, from overdamped point-particle
trajectories in the 2D cross-section normal to the electrodes.

Model (modelling choices):
  * field: |E_rms|^2 gradient from electroThermalDEPFoam_v2 (runs/<name>/final/gradE2 or
    gradE2Alt) for electrode potentials +-1 V amplitude (the boundary values of the paper's
    simulation, p. 8). A generator output of Vpp between the two electrodes is a potential
    difference of amplitude Vpp/2, i.e. +-Vpp/4 on the electrodes; the reference solution
    therefore corresponds to Vpp_ref = 4 V and the field is scaled by (Vpp/4)^2; the electrodes are long (one pair across the
    700 um channel at 5 deg, length 8 mm), so the field is invariant along the electrodes and
    the tangential particle motion does not enter the crossing problem;
  * flow: fully developed laminar flow in the 700 um x h rectangular duct (series solution),
    centre-plane profile u(z) (the largest velocities a particle meets while it slides along
    the electrode across the channel); component normal to the electrodes u sin(theta);
  * particle velocity v = u_n(z) e_x + eps_m R^2 Re[K] grad|E_rms|^2 / (3 mu) (Stokes drag,
    the paper's Eq. 1, plus DEP, Eq. 2 with RMS field); optional Faxen term R^2/6 lap(u) =
    -R^2 G/(6 mu) (sensitivity only); no wall-hindered drag, no inertia, no sedimentation
    (density-matched sample), no Brownian motion;
  * wall contact: particle centre kept in [R, h-R]; the normal velocity into a wall is removed;
  * Re[K] from the paper's Eqs. 3-6 (eps_p = 2.4, sigma_b = 1e-15 S/m, K_s = 1e-9 S,
    eps_m = 76.4, sigma_m = 2.03e-3 S/m, f = 6 MHz).
Because both velocities are linear in their drivers, the trajectory depends only on
Lambda = Q / Vpp^2. For every release height z0 (uniform in [R, h-R], weight u(z0) = particle
flux of a uniform suspension) the critical Lambda_c(z0) above which the particle crosses the
pair is found by bisection (vectorised over z0). Capture fraction at Lambda = flux-weighted
share of heights with Lambda_c > Lambda; Lambda_99 is the 1 % flux quantile, Lambda_100 the
minimum. The smallest particle-centre distance to the four electrode edges is recorded.

Usage: py traj_case07.py <run_name> <h_um> [--alt] [--faxen] [--theta 5] [--nz 61] [--tag x]
Output: runs_traj/<tag>.json
"""
import argparse
import json
import os
import time

import numpy as np
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
EPS0 = 8.8541878128e-12
P = dict(eps_m=76.4, sigma_m=2.03e-3, eps_p=2.4, sigma_b=1e-15, Ks=1e-9, f=6e6, mu=1.0e-3,
         W=700e-6, Vpp_ref=4.0)   # reference run: +-1 V amplitude = 4 V peak-to-peak difference
DIAMS = [5e-6, 10e-6, 15e-6, 20e-6]


def read_internal(path, vector):
    with open(path) as f:
        txt = f.read()
    i = txt.index("internalField")
    j = txt.index("(", txt.index("\n", i))
    n = int(txt[txt.index("\n", i):j].split()[-1])
    body = txt[j + 1:txt.index("boundaryField")]
    if vector:
        body = body.replace("(", " ").replace(")", " ")
        return np.array(body.split()[:3 * n], float).reshape(n, 3)
    return np.array(body.split()[:n], float)


def re_K(R, f=P["f"]):
    w = 2 * np.pi * f
    em, ep = P["eps_m"] * EPS0, P["eps_p"] * EPS0
    sp = 2 * P["Ks"] / R + P["sigma_b"]
    cm = (ep - 1j * sp / w - (em - 1j * P["sigma_m"] / w)) / (ep - 1j * sp / w + 2 * (em - 1j * P["sigma_m"] / w))
    return float(cm.real)


def duct(h, W=P["W"], nterm=400):
    """centre-plane velocity per unit flow rate u(z)/Q and G/(mu Q) for the rectangular duct"""
    a, b = h / 2, W / 2
    i = np.arange(1, 2 * nterm, 2)
    Qfac = 4 * b * a ** 3 / 3 * (1 - 192 * a / (np.pi ** 5 * b) * np.sum(np.tanh(i * np.pi * b / (2 * a)) / i ** 5))
    # Q = (G/mu) Qfac ; u(0,z') = (G/mu) 16 a^2/pi^3 sum (-1)^((i-1)/2) (1 - 1/cosh(i pi b/2a)) cos(i pi z'/2a)/i^3
    sgn = (-1.0) ** ((i - 1) // 2)
    damp = 1 - 1 / np.cosh(np.minimum(i * np.pi * b / (2 * a), 700))

    def u_per_Q(z):
        zp = np.atleast_1d(z) - a
        s = (sgn * damp / i ** 3)[None, :] * np.cos(np.outer(zp, i) * np.pi / (2 * a))
        return 16 * a ** 2 / np.pi ** 3 * s.sum(1) / Qfac
    return u_per_Q, 1.0 / Qfac


def load_field(run, alt):
    d = os.path.join(HERE, "runs", run)
    C = read_internal(os.path.join(d, "0", "C"), True)
    g = read_internal(os.path.join(d, "final", "gradE2Alt" if alt else "gradE2"), True)
    xs = np.unique(np.round(C[:, 0], 13))
    zs = np.unique(np.round(C[:, 1], 13))
    ix = np.searchsorted(xs, np.round(C[:, 0], 13))
    iz = np.searchsorted(zs, np.round(C[:, 1], 13))
    assert len(xs) * len(zs) == len(C), "cell centres are not a tensor grid"
    gx = np.zeros((len(zs), len(xs)))
    gz = np.zeros_like(gx)
    gx[iz, ix] = g[:, 0]
    gz[iz, ix] = g[:, 1]
    prm = json.load(open(os.path.join(d, "case_params.json")))
    return xs, zs, gx, gz, prm


def run(args):
    t0 = time.time()
    REC = None
    h = args.h * 1e-6
    xs, zs, gx, gz, prm = load_field(args.run, args.alt)
    a1, a2 = prm["gap"] / 2, prm["gap"] / 2 + prm["w"]
    edges = np.array([-a2, -a1, a1, a2])
    hedge = prm["mesh"]["h0"]
    Ix = RegularGridInterpolator((zs, xs), gx, bounds_error=False, fill_value=None)
    Iz = RegularGridInterpolator((zs, xs), gz, bounds_error=False, fill_value=None)
    uQ, GQ = duct(h)
    th = np.deg2rad(args.theta)
    x0, xend = -a2 - 5 * h, a2 + 2 * h
    res = dict(run=args.run, h_um=args.h, w_um=prm["w"] * 1e6, theta_deg=args.theta,
               field="gradE2Alt" if args.alt else "gradE2", faxen=args.faxen, mu=P["mu"],
               h_edge_um=hedge * 1e6, dsfac=args.dsfac, nz=args.nz, nbis=args.nbis, x0_um=x0 * 1e6, xend_um=xend * 1e6, sizes={})
    for D in DIAMS:
        R = D / 2
        if 2 * R >= h:
            continue
        rk = re_K(R)
        beta = P["eps_m"] * EPS0 * R ** 2 * rk / (3 * P["mu"]) / (P["Vpp_ref"] ** 2)   # v_DEP per Vpp^2 per grad|E|^2_ref
        z0 = np.linspace(R, h - R, args.nz)
        wgt = uQ(z0)
        wgt = wgt / wgt.sum()

        def unorm(z):
            u = uQ(z)
            if args.faxen:
                u = u - R ** 2 * GQ / 6.0
            return u * np.sin(th)

        to_ul = 1.0 / (1e-9 / 60.0)

        def crossed(lam):
            """integrate all particles with their own Lambda; True if the particle passes xend"""
            n = len(lam)
            x = np.full(n, x0)
            z = z0.copy()
            alive = np.ones(n, bool)
            out = np.zeros(n, bool)
            dmin = np.full(n, np.inf)
            umean = lam * unorm(np.array([h / 2]))[0]
            tmax = 40 * (xend - x0) / (lam * unorm(np.array([R]))[0])
            t = np.zeros(n)
            for it in range(400000):
                idx = np.where(alive)[0]
                if len(idx) == 0:
                    break
                xi, zi, li = x[idx], z[idx], lam[idx]

                def vel(xx, zz, ll):
                    pts = np.column_stack([np.clip(zz, zs[0], zs[-1]), np.clip(xx, xs[0], xs[-1])])
                    vx = ll * unorm(zz) + beta * Ix(pts)
                    vz = beta * Iz(pts)
                    vz = np.where((zz <= R) & (vz < 0), 0.0, vz)
                    vz = np.where((zz >= h - R) & (vz > 0), 0.0, vz)
                    return vx, vz
                vx1, vz1 = vel(xi, zi, li)
                sp = np.hypot(vx1, vz1)
                de = np.min(np.hypot(xi[:, None] - edges[None, :], zi[:, None]), 1)
                ds = np.clip(args.dsfac * de, 0.2 * args.dsfac * 1e-6, 20 * args.dsfac * 1e-6)  # step: dsfac x edge distance
                # time step from the speed, but never longer than ds / (0.05 u_mean) (no leaps near stagnation)
                dt = ds / np.maximum(sp, 0.05 * umean[idx])
                for _ in range(8):                            # Heun step with local error control
                    xp, zp = xi + dt * vx1, np.clip(zi + dt * vz1, R, h - R)
                    vx2, vz2 = vel(xp, zp, li)
                    err = 0.5 * dt * np.hypot(vx2 - vx1, vz2 - vz1)
                    bad = err > 0.1 * ds
                    if not bad.any():
                        break
                    dt = np.where(bad, 0.25 * dt, dt)
                xn = xi + 0.5 * dt * (vx1 + vx2)
                zn = np.clip(zi + 0.5 * dt * (vz1 + vz2), R, h - R)
                x[idx], z[idx] = xn, zn
                if REC is not None and it % 10 == 0:
                    REC.append(np.column_stack([x, z, alive]).copy())
                t[idx] += dt
                dmin[idx] = np.minimum(dmin[idx], np.min(np.hypot(xn[:, None] - edges[None, :], zn[:, None]), 1))
                sp2 = np.hypot(vx2, vz2)
                done_out = xn > xend
                stalled = (sp2 < 1e-4 * umean[idx]) | (t[idx] > tmax[idx])
                out[idx[done_out]] = True
                alive[idx[done_out | stalled]] = False
            return out, dmin

        if args.probe:
            pd, pz, *pl = [float(v) for v in args.probe.split(",")]
            if abs(D * 1e6 - pd) > 1e-9:
                continue
            REC = []
            z0 = np.full(len(pl), pz * 1e-6)
            o, dm = crossed(np.array(pl) / to_ul)
            print("probe", pd, pz, pl, "crossed", o.tolist())
            np.save(os.path.join(HERE, "runs_traj", f"probe_{args.tag}.npy"), np.array(REC))
            REC = None
            continue
        lo = np.full(args.nz, 1e-16)    # m^3/s per V^2: captured
        hi = np.full(args.nz, 1e-9)     # crossed
        o_lo, _ = crossed(lo)
        o_hi, _ = crossed(hi)
        assert not o_lo.any() and o_hi.all(), "bracket"
        for k in range(args.nbis):
            mid = np.sqrt(lo * hi)
            o, dm = crossed(mid)
            hi = np.where(o, mid, hi)
            lo = np.where(o, lo, mid)
        lamc = np.sqrt(lo * hi)
        # capture fraction curve and 99 % quantile (flux-weighted)
        order = np.argsort(lamc)
        cw = np.cumsum(wgt[order])
        lam99 = float(np.interp(0.01, np.concatenate([[0], cw]), np.concatenate([[lamc[order][0]], lamc[order]])))
        _, dmc = crossed(lamc * 0.999)   # trajectories just below the critical value (captured)
        res["sizes"][f"{D * 1e6:.0f}"] = dict(
            R_um=R * 1e6, ReK=rk, z0_um=(z0 * 1e6).tolist(), weight=wgt.tolist(),
            lamc_uLmin_per_V2=(lamc * to_ul).tolist(),
            lam99_uLmin_per_V2=lam99 * to_ul, lam100_uLmin_per_V2=float(lamc.min() * to_ul),
            bisection_rel_width=float(np.max(hi / lo) - 1),
            dmin_edge_um=float(dm.min() * 1e6), dmin_edge_crit_um=float(dmc.min() * 1e6),
            dmin_edge_in_hedge=float(dmc.min() / hedge))
        print(f"{args.run} d={D*1e6:.0f} ReK={rk:.4f} lam99={lam99*to_ul:.5f} lam100={lamc.min()*to_ul:.5f} "
              f"uL/min/V2  dmin={dmc.min()*1e6:.2f} um ({dmc.min()/hedge:.0f} h_edge)  t={time.time()-t0:.0f}s", flush=True)
    res["wall_s"] = time.time() - t0
    os.makedirs(os.path.join(HERE, "runs_traj"), exist_ok=True)
    json.dump(res, open(os.path.join(HERE, "runs_traj", f"{args.tag}.json"), "w"), indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("h", type=float)
    ap.add_argument("--alt", action="store_true")
    ap.add_argument("--faxen", action="store_true")
    ap.add_argument("--theta", type=float, default=5.0)
    ap.add_argument("--nz", type=int, default=61)
    ap.add_argument("--nbis", type=int, default=22)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--dsfac", type=float, default=0.05, help="step length / edge distance")
    ap.add_argument("--probe", default=None, help="diagnostic: 'd_um,z0_um,lam1,lam2,...' (uL/min/V^2)")
    a = ap.parse_args()
    a.tag = a.tag or a.run + ("_alt" if a.alt else "") + ("_faxen" if a.faxen else "")
    run(a)
