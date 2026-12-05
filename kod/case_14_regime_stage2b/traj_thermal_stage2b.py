"""
traj_thermal_stage2b.py -- block E of the regime-map stage 2:
escape threshold V_C2 of the 13 um bead in the Zhang et al. (2018) serpentine at Q = 300 uL/min with the
thermal mechanisms switched on / off one at a time. Particle model: kod/case_08_zhang2018/dean/
dean_traj_case08.py, unchanged except for the thermal terms below. No calibration.

Thermal terms (named modelling choices; scan voltage V, medium sigma0):
  * temperature seen by the bead dT_p = dT_bulk(s, z) + dT_loc(x_c, z)
      dT_bulk: 2D macro CHT field of the pilot (case_10 runs/mac_nom_M1, 0.04 S/m, 27 Vpp, nominal heat path)
               at height z, scaled by sigma0 V^2 / (0.04 * 27^2); the heated length L_e = 13.5 mm is mapped
               linearly onto the model path (15 periods x 4 x 700 um); with sigma(T) on, multiplied by the
               adiabatic exponential closed-form factor -ln(1 - a dT)/(a dT) (a = 0.02 1/K; known to be on the
               low side);
      dT_loc : local excess of the micro unit-cell run of block D (same sigma0, 48 Vpp, same mechanism set),
               scaled (V/48)^2; x_c = (y + W/2) mod 40 um (fingers parallel to the legs; phase: electrode
               centre line at the side wall, named choice).
  * mu(T) = mu0 exp(-0.02 dT_p) in the mobility 1/(6 pi mu a) (the lift force at fixed Q is unchanged; the
    Nizkaya fit has no Re dependence) -- off in 'noVisc';
  * DEP force factor eps(T)/eps0 * Re K(sigma0 e^{0.02 dT_p}) / Re K(sigma0), eps = eps0 e^{-0.004 dT_p}
    -- off in 'noSigEps' (there also the macro field without the sigma(T) factor and the micro run without
    sigma/eps, in which the ACET force vanishes);
  * ACET (and buoyancy) flow of the micro run, scaled (V/48)^4, added to the bead velocity in the legs
    (u_x -> lateral y, u_y -> vertical z; tracer, Faxen neglected) -- 'noACET' uses the micro run without
    the ACET force;
  * configurations: iso (no thermal term), full, noVisc, noSigEps, noACET, localOnly (dT_bulk = 0),
    upperBound, added 2026-12-03): all mechanisms as in 'full', but dT_bulk(s, z)
    replaced by its maximum over the heated length at the same height, max_s dT_bulk(s, z), along the whole
    path (bulk temperature held at the hottest value of the heated region; upper bound of the bulk effect).
13 um bead only, V = 20 ... 50 Vpp in 0.25 V steps, 40 lateral start positions, z0 = 8 um.
V_C2 = first V with >= 50 % of the beads above mid-height (as), plus a linear interpolation of
the escape fraction to 0.5.

Usage: [XPHASE_UM=20] py traj_thermal_stage2b.py <sigma0> <tag> [configs ...]   -> runs_traj/<tag>_<config>.json
"""
import json
import os
import sys
import time

import numpy as np
from scipy.interpolate import griddata
from scipy.ndimage import map_coordinates

HERE = os.path.dirname(os.path.abspath(__file__))
K = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(K, "case_08_zhang2018", "dean"))
sys.path.insert(0, os.path.join(K, "case_08_zhang2018"))
sys.path.insert(0, os.path.join(K, "case_12_regime_stage1"))
import dean_traj_case08 as D  # noqa: E402
import thresholds_case08 as T  # noqa: E402
from compare_g1 import read_internal  # noqa: E402

RHO, MU, G, W, H = T.RHO, T.MU, T.G, T.W, T.H
T0K = 298.15
ALPHA_S, ALPHA_E, BV = 0.02, -0.004, 0.02
PERIOD = 40e-6
NPER = 15
L_PATH = NPER * 4 * 700e-6
L_UP, L_E = 3e-3, 13.5e-3
G_LASS = 1.0e-3
PHASE = float(os.environ.get("XPHASE_UM", "0")) * 1e-6   # lateral phase of the IDE pattern (sensitivity)
SIG_FIT = T.SIG_M   # Zhang medium conductivity of the surface-conductance fit (fit_Ks reads the module global)


def regular(xs, ys, vals, gx, gy):
    X, Y = np.meshgrid(gx, gy, indexing="ij")
    v = griddata((xs, ys), vals, (X, Y), method="linear")
    vn = griddata((xs, ys), vals, (X, Y), method="nearest")
    return np.where(np.isnan(v), vn, v)


class Micro:
    def __init__(self, run):
        d = os.path.join(HERE, "runs", run) if run.startswith("D_") else \
            os.path.join(K, "case_10_thermal_pilot", "runs", run)
        C = read_internal(os.path.join(d, "0", "C"))
        Tm = read_internal(os.path.join(d, "final", "T")) - T0K
        U = read_internal(os.path.join(d, "final", "U"))
        self.gx = np.linspace(0, PERIOD, 161)
        self.gz = np.linspace(0, H, 321)
        self.dT = regular(C[:, 0], C[:, 1], Tm, self.gx, self.gz)
        self.ux = regular(C[:, 0], C[:, 1], U[:, 0], self.gx, self.gz)
        self.uz = regular(C[:, 0], C[:, 1], U[:, 1], self.gx, self.gz)
        self.run = run

    def at(self, arr, y, z):
        xc = np.mod(y + W / 2 + PHASE, PERIOD)
        ix = xc / (self.gx[1] - self.gx[0])
        iz = z / (self.gz[1] - self.gz[0])
        return map_coordinates(arr, [ix, iz], order=1, mode="nearest")


class Macro:
    def __init__(self):
        d = os.path.join(K, "case_10_thermal_pilot", "runs", "mac_nom_M1")
        c = np.load(os.path.join(d, "cells.npy"))
        Tm = read_internal(os.path.join(d, "final", "T")) - T0K
        xc, yc = 0.5 * (c[:, 0] + c[:, 1]), 0.5 * (c[:, 2] + c[:, 3])
        fl = c[:, 4] == 1
        self.gx = np.linspace(L_UP, L_UP + L_E, 271)
        self.gz = np.linspace(0, H, 81)
        self.dT = regular(xc[fl], yc[fl] - G_LASS, Tm[fl], self.gx, self.gz)   # 0.04 S/m, 27 Vpp
        self.dTmax_z = self.dT.max(axis=0)   # hottest value over the heated length at each height

    def at_max(self, z):
        return np.interp(z, self.gz, self.dTmax_z)

    def at(self, s, z):
        x = L_UP + L_E * np.clip(s / L_PATH, 0, 1)
        ix = (x - self.gx[0]) / (self.gx[1] - self.gx[0])
        iz = z / (self.gz[1] - self.gz[0])
        return map_coordinates(self.dT, [ix, iz], order=1, mode="nearest")


MICRO_RUN = {0.04: dict(full="D_P2_48_full", noVisc="D_P2_48_noVisc", noSigEps="D_P2_48_noSigEps",
                        noACET="D_P2_48_noACET", localOnly="D_P2_48_full", upperBound="D_P2_48_full"),
             0.015: dict(full="D_S15_48_full", noVisc="D_S15_48_noVisc", noSigEps="D_S15_48_noSigEps",
                         noACET="D_S15_48_noACET", localOnly="D_S15_48_full", upperBound="D_S15_48_full")}


def run(sigma0, tag, cfg, macro, Vmin=20.0, Vmax=50.0, dV=0.25, ny0=40, z0=8e-6):
    t0 = time.time()
    F = D.Field()
    zp, dE2 = T.load_dep("ideM4")
    T.SIG_M = SIG_FIT   # the Ks fit belongs to the Zhang medium, not to sigma0 (fix 2026-12-03)
    Ks = T.fit_Ks()
    key = "13"
    a = T.DIAM[key] / 2
    vol = 4 / 3 * np.pi * a ** 3
    T.SIG_M = sigma0
    rek0 = T.reK(T.F_HZ, a, Ks)
    dTt = np.linspace(0, 80, 801)
    rekt = []
    for dt in dTt:
        T.SIG_M = sigma0 * np.exp(ALPHA_S * dt)
        rekt.append(T.reK(T.F_HZ, a, Ks))
    rekt = np.array(rekt)
    T.SIG_M = sigma0
    zt, ct = D.lift_table(a, "fit")
    mic = Micro(MICRO_RUN[sigma0][cfg]) if cfg != "iso" else None
    th = cfg != "iso"
    use_bulk = cfg not in ("iso", "localOnly")
    sig_on = cfg not in ("iso", "noSigEps")
    visc_on = cfg not in ("iso", "noVisc")
    flow_on = th
    kmac = sigma0 / 0.04
    Vgrid = np.arange(Vmin, Vmax + dV / 2, dV)
    ymax = W / 2 - a - 1e-6
    y0 = np.linspace(-ymax, ymax, ny0)
    Y, Vv = np.meshgrid(y0, Vgrid, indexing="ij")
    y = Y.ravel().copy()
    V = Vv.ravel()
    z = np.full_like(y, z0)
    dv2 = (V / (2 * np.sqrt(2))) ** 2
    f2, f4 = (V / 48.0) ** 2, (V / 48.0) ** 4
    fmac = kmac * (V / 27.0) ** 2
    zlo, zhi = 1.05 * a, H - 1.05 * a
    ylim = W / 2 - a
    fg = -(1050.0 - RHO) * vol * G
    theta, signs, Lc = np.pi / 2, [1, -1, -1, 1], 100e-6
    Lleg = 700e-6 - Lc
    stats = dict(dTp_max=0.0)

    def temp(y, z, s):
        dT = np.zeros_like(y)
        if use_bulk:
            if cfg == "upperBound":
                dm = macro.at_max(z) * fmac
            else:
                dm = macro.at(np.full_like(y, s), z) * fmac
            if sig_on:
                x = np.clip(ALPHA_S * dm, 1e-12, 0.95)
                dm = dm * (-np.log(1 - x) / x)
            dT = dT + dm
        if th:
            dT = dT + mic.at(mic.dT, y, z) * f2
        return dT

    def rhs(y, z, s, sp, leg):
        u = np.maximum(F.at(F.U, y, z), 1e-3)
        Gm = 4 * F.um(y) / H
        fl = RHO * a ** 4 * Gm ** 2 * np.interp(z, zt, ct)
        dT = temp(y, z, sp) if th else 0.0
        if th:
            stats["dTp_max"] = max(stats["dTp_max"], float(np.max(dT)))
        fac = 1.0
        if sig_on and th:
            fac = np.exp(ALPHA_E * dT) * np.interp(dT, dTt, rekt) / rek0
        fdep = 2 * np.pi * T.EPS_M * a ** 3 * rek0 * fac * np.interp(z, zp, dE2) * dv2
        mu = MU * np.exp(-BV * dT) if (visc_on and th) else MU
        zeta = 6 * np.pi * mu * a
        fz = fl + fdep + fg
        dydx = np.zeros_like(y)
        dzdx = fz / zeta / u
        if flow_on and leg:
            dydx = dydx + mic.at(mic.ux, y, z) * f4 / u
            dzdx = dzdx + mic.at(mic.uz, y, z) * f4 / u
        if s != 0:
            vy = s * theta * F.at(F.Vy, y, z) / Lc
            vz = s * theta * F.at(F.Vz, y, z) / Lc
            fc = s * (1050.0 - RHO) * vol * u ** 2 * theta / Lc
            dydx = dydx + vy / u + fc / zeta / u
            dzdx = dzdx + vz / u
        return dydx, dzdx

    def advance(y, z, L, s, dx, s0, leg):
        n = max(int(np.ceil(L / dx)), 1)
        h = L / n
        for i in range(n):
            sp = s0 + (i + 0.5) * h
            k1y, k1z = rhs(y, z, s, sp, leg)
            k2y, k2z = rhs(y + h / 2 * k1y, np.clip(z + h / 2 * k1z, zlo, zhi), s, sp, leg)
            k3y, k3z = rhs(y + h / 2 * k2y, np.clip(z + h / 2 * k2z, zlo, zhi), s, sp, leg)
            k4y, k4z = rhs(y + h * k3y, np.clip(z + h * k3z, zlo, zhi), s, sp, leg)
            y = np.clip(y + h / 6 * (k1y + 2 * k2y + 2 * k3y + k4y), -ylim, ylim)
            z = np.clip(z + h / 6 * (k1z + 2 * k2z + 2 * k3z + k4z), zlo, zhi)
        return y, z

    spos = 0.0
    for p in range(NPER):
        for s in signs:
            y, z = advance(y, z, Lleg, 0, 5e-6, spos, True)
            spos += Lleg
            y, z = advance(y, z, Lc, s, 2e-6, spos, False)
            spos += Lc
    zE = z.reshape(ny0, len(Vgrid))
    esc = np.mean(zE > H / 2, axis=0)
    oe = np.where(esc >= 0.5)[0]
    vc2 = float(Vgrid[oe[0]]) if len(oe) else None
    vc2i = None
    if len(oe) and oe[0] > 0:
        i = oe[0]
        vc2i = float(Vgrid[i - 1] + (0.5 - esc[i - 1]) / (esc[i] - esc[i - 1]) * dV)
    out = dict(tag=tag, config=cfg, phase_um=PHASE * 1e6, sigma0=sigma0, micro_run=mic.run if mic else None, ReK0=float(rek0),
               Vgrid=Vgrid.tolist(), escape_frac=esc.tolist(), VC2=vc2, VC2_interp=vc2i,
               dTp_max_over_scan=stats["dTp_max"], runtime_s=time.time() - t0)
    od = os.path.join(HERE, "runs_traj")
    os.makedirs(od, exist_ok=True)
    json.dump(out, open(os.path.join(od, f"{tag}_{cfg}.json"), "w"), indent=1)
    print(f"{tag}_{cfg}: VC2={vc2} interp={vc2i} dTp_max={stats['dTp_max']:.2f} K {out['runtime_s']:.0f}s", flush=True)
    return out


if __name__ == "__main__":
    sig = float(sys.argv[1])
    tag = sys.argv[2]
    cfgs = sys.argv[3:] or ["iso", "full", "noVisc", "noSigEps", "noACET", "localOnly"]
    mac = Macro()
    for c in cfgs:
        run(sig, tag, c, mac)
