"""
dean_traj_case08.py -- cross-section (y-z) trajectory model of 4.8 / 8 / 13 um polystyrene beads
along the 15-period symmetric serpentine of Zhang et al. (2018, Sens. Actuators B 267, 14-25):
alternating Dean secondary flow at the corners + vertical inertial lift + negative DEP from the
bottom IDE + gravity + particle centrifugal force. Outlet decision from the lateral position.

Model (all choices named):
  * Path: one period = 4 straight legs + 4 corners of 90 deg with turning signs (+1,-1,-1,+1)
    (square-wave zigzag, Zhang Fig. 1a, 7b); centre-line leg + corner = 700 um (U-turn length and
    width 700 um, Zhang 3.1); corner zone length L_c (named, 100 um; range 50-200 um).
    15 periods. Independent variable x along the path; particle axial speed = u(y,z).
  * Corner: secondary velocity v = s * theta * V1(y,z) / L_c inside the zone, so that its axial
    integral equals theta * V1 (linear Dean field, dean_field_case08.py, 0.5 um grid); particle
    displacement dy/dx = v_y / u, dz/dx = v_z / u (tracer: the particle follows the secondary
    flow, Faxen corrections neglected). Dean amplitude factor k_D (named 1; range 0.5-1.5).
    Centrifugal force (rho_p - rho) V u^2 / R integrated over the bend -> zone force
    (rho_p - rho) V u^2 theta / L_c along s e_y.
  * Vertical inertial lift: F_z = rho a^4 (4 U_m(y)/H)^2 c_l(z; a/H), c_l = Nizkaya et al. (2020)
    App. A sphere fit (thresholds_case08.c_lift), antisymmetric about H/2, U_m(y) = u(y, H/2).
    Option 'point': c_l = Vasseur-Cox point-particle fit (Nizkaya Eq. A5) only.
    Lateral lift: not modelled in the core (u is flat in y there); side walls are a hard limit
    |y| <= W/2 - a (simplification).
  * DEP (vertical only, period-averaged, point dipole, 1 MHz):
    F_z = 2 pi eps_m a^3 Re K <d|E|^2/dz>(z) dV_rms^2 * f_fs, f_fs = 1 (point) or the
    sphere-volume average of exp(-2kz) (thresholds_case08.json, 'fs' option).
  * Gravity -(rho_p - rho) V g, rho_p = 1050 kg/m^3.
  * Mobility 1/(6 pi mu a) in y and z (wall corrections neglected).
  * Initial state: z0 = 8 um (named: sheath pushes beads to the bottom; range 8-12 um),
    40 lateral positions uniformly in |y| <= W/2 - a - 1 um.
Outlet metrics per (size, V): fraction with |y_end| < 20 um (central streak), median |y_end|,
fraction above mid-height (escape). V_C1_model = smallest V with central fraction >= 0.9.
Usage: py -u dean_traj_case08.py <tag> [--Lc 100] [--kD 1] [--lift fit|point] [--dep point|fs]
       [--z0 8] [--nper 15] [--Vmax 70]
Output: runs_traj/<tag>.json (+ .npz with y,z ends and lateral histories).
"""
import argparse
import json
import os
import sys
import time
import numpy as np
from scipy.ndimage import map_coordinates

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import thresholds_case08 as T  # noqa: E402

RHO, MU, G = T.RHO, T.MU, T.G
W, H = T.W, T.H
RHO_P = 1050.0
DIAM = T.DIAM
F_HZ = T.F_HZ


def load():
    d = np.load(os.path.join(HERE, "dean_field_case08.npz"))
    y, z = d["g05_y"], d["g05_z"]
    return y, z, d["g05_U"], d["g05_Vy"], d["g05_Vz"]


class Field:
    def __init__(self):
        self.y, self.z, self.U, self.Vy, self.Vz = load()
        self.hy = self.y[1] - self.y[0]
        self.hz = self.z[1] - self.z[0]
        self.Um_y = self.U[:, len(self.z) // 2]

    def at(self, arr, yy, zz):
        iy = (yy - self.y[0]) / self.hy
        iz = (zz - self.z[0]) / self.hz
        return map_coordinates(arr, [iy, iz], order=1, mode="nearest")

    def um(self, yy):
        return np.interp(yy, self.y, self.Um_y)


def lift_table(a, mode):
    zt = np.linspace(1.02 * a, H - 1.02 * a, 3000)
    zl = np.minimum(zt, H - zt)
    sgn = np.where(zt <= H / 2, 1.0, -1.0)
    if mode == "fit":
        c, _ = T.c_lift(zl, a)
    else:
        s = zl / H
        c = 2.25 * (s - 0.5) - 23.4 * (s - 0.5) ** 3
    return zt, sgn * c


def run(tag, Lc=100e-6, kD=1.0, lift="fit", dep="point", z0=8e-6, nper=15, Vmax=70.0,
        ny0=40, hist=False):
    F = Field()
    zp, dE2 = T.load_dep("ideM4")
    Ks = T.fit_Ks()
    fsj = json.load(open(os.path.join(os.path.dirname(HERE), "thresholds_case08.json")))
    Vgrid = np.arange(0.0, Vmax + 0.5, 1.0)
    out = dict(tag=tag, Lc_um=Lc * 1e6, kD=kD, lift=lift, dep=dep, z0_um=z0 * 1e6, nper=nper,
               Vgrid=Vgrid.tolist(), sizes={})
    theta = np.pi / 2
    signs = [1, -1, -1, 1]
    Lleg = 700e-6 - Lc
    npz = {}
    for key, d in DIAM.items():
        t0 = time.time()
        a = d / 2
        vol = 4 / 3 * np.pi * a ** 3
        zeta = 6 * np.pi * MU * a
        rek = T.reK(F_HZ, a, Ks)
        ffs = fsj["finite_size_dep_factor"][key] if dep == "fs" else 1.0
        zt, ct = lift_table(a, lift)
        ymax = W / 2 - a - 1e-6
        y0 = np.linspace(-ymax, ymax, ny0)
        Y, Vv = np.meshgrid(y0, Vgrid, indexing="ij")
        y = Y.ravel().copy()
        V = Vv.ravel()
        z = np.full_like(y, z0)
        dv2 = (V / (2 * np.sqrt(2))) ** 2
        zlo, zhi = 1.05 * a, H - 1.05 * a
        ylim = W / 2 - a
        fg = -(RHO_P - RHO) * vol * G

        def rhs(y, z, s):
            u = F.at(F.U, y, z)
            u = np.maximum(u, 1e-3)
            Gm = 4 * F.um(y) / H
            fl = RHO * a ** 4 * Gm ** 2 * np.interp(z, zt, ct)
            fdep = 2 * np.pi * T.EPS_M * a ** 3 * rek * np.interp(z, zp, dE2) * dv2 * ffs
            fz = fl + fdep + fg
            dydx = np.zeros_like(y)
            dzdx = fz / zeta / u
            if s != 0:
                vy = kD * s * theta * F.at(F.Vy, y, z) / Lc
                vz = kD * s * theta * F.at(F.Vz, y, z) / Lc
                fc = s * (RHO_P - RHO) * vol * u ** 2 * theta / Lc
                dydx = vy / u + fc / zeta / u
                dzdx = dzdx + vz / u
            return dydx, dzdx

        def advance(y, z, L, s, dx):
            n = max(int(np.ceil(L / dx)), 1)
            h = L / n
            for _ in range(n):
                k1y, k1z = rhs(y, z, s)
                k2y, k2z = rhs(y + h / 2 * k1y, np.clip(z + h / 2 * k1z, zlo, zhi), s)
                k3y, k3z = rhs(y + h / 2 * k2y, np.clip(z + h / 2 * k2z, zlo, zhi), s)
                k4y, k4z = rhs(y + h * k3y, np.clip(z + h * k3z, zlo, zhi), s)
                y = np.clip(y + h / 6 * (k1y + 2 * k2y + 2 * k3y + k4y), -ylim, ylim)
                z = np.clip(z + h / 6 * (k1z + 2 * k2z + 2 * k3z + k4z), zlo, zhi)
            return y, z

        yh, zh = [y.copy()], [z.copy()]
        for p in range(nper):
            for s in signs:
                y, z = advance(y, z, Lleg, 0, 5e-6)
                y, z = advance(y, z, Lc, s, 2e-6)
            yh.append(y.copy())
            zh.append(z.copy())
        yE = y.reshape(ny0, len(Vgrid))
        zE = z.reshape(ny0, len(Vgrid))
        cen = np.mean(np.abs(yE) < 20e-6, axis=0)
        med = np.median(np.abs(yE), axis=0)
        esc = np.mean(zE > H / 2, axis=0)
        ok = np.where(cen >= 0.9)[0]
        ok50 = np.where(cen >= 0.5)[0]
        # first V at which >= 50 % escape above mid-height
        oe = np.where(esc >= 0.5)[0]
        res = dict(a_um=a * 1e6, ReK=float(rek), f_fs=ffs,
                   central_frac=cen.tolist(), median_abs_y_um=(med * 1e6).tolist(),
                   escape_frac=esc.tolist(),
                   mean_z_end_um=(zE.mean(axis=0) * 1e6).tolist(),
                   VC1_model_90=float(Vgrid[ok[0]]) if len(ok) else None,
                   VC1_model_50=float(Vgrid[ok50[0]]) if len(ok50) else None,
                   Vesc50_model=float(Vgrid[oe[0]]) if len(oe) else None,
                   central_window_V=[float(Vgrid[i]) for i in ok] if len(ok) else [],
                   runtime_s=time.time() - t0)
        out["sizes"][key] = res
        npz[f"{key}_yend"] = yE
        npz[f"{key}_zend"] = zE
        if hist:
            npz[f"{key}_yhist"] = np.array(yh).reshape(nper + 1, ny0, len(Vgrid))
            npz[f"{key}_zhist"] = np.array(zh).reshape(nper + 1, ny0, len(Vgrid))
        print(key, "VC1_90", res["VC1_model_90"], "VC1_50", res["VC1_model_50"], "esc50",
              res["Vesc50_model"], f"{res['runtime_s']:.1f}s", flush=True)
    vc = {k: out["sizes"][k]["VC1_model_90"] for k in DIAM}
    if all(v for v in vc.values()):
        out["ratio_VC1_5_13"] = vc["5"] / vc["13"]
        out["ratio_VC1_8_13"] = vc["8"] / vc["13"]
    od = os.path.join(HERE, "runs_traj")
    os.makedirs(od, exist_ok=True)
    json.dump(out, open(os.path.join(od, f"{tag}.json"), "w"), indent=1)
    np.savez_compressed(os.path.join(od, f"{tag}.npz"), Vgrid=Vgrid, **npz)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("tag")
    p.add_argument("--Lc", type=float, default=100.0)
    p.add_argument("--kD", type=float, default=1.0)
    p.add_argument("--lift", default="fit")
    p.add_argument("--dep", default="point")
    p.add_argument("--z0", type=float, default=8.0)
    p.add_argument("--nper", type=int, default=15)
    p.add_argument("--Vmax", type=float, default=70.0)
    p.add_argument("--hist", action="store_true")
    a = p.parse_args()
    run(a.tag, Lc=a.Lc * 1e-6, kD=a.kD, lift=a.lift, dep=a.dep, z0=a.z0 * 1e-6, nper=a.nper,
        Vmax=a.Vmax, hist=a.hist)
