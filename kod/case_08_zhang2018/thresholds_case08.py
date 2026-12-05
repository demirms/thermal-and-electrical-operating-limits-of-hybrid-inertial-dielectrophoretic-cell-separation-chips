"""
thresholds_case08.py -- vertical force balance (negative DEP from the bottom IDE vs inertial
lift and gravity) for the hybrid DEP-inertial device of Zhang et al. (2018, Sens. Actuators B
267, 14-25), and the threshold voltages it predicts for 4.8 (5), 8 and 13 um polystyrene beads.

Model (all choices named):
  * Clausius-Mossotti factor with surface conductance: sigma_p = sigma_bulk + 2 K_s / r;
    K_s fitted to the low-frequency plateau of Zhang Fig. 5b (13 um, Re K ~ 0.47, read off the
    figure); band K_s x 0.5 ... x 2.
  * Flow: fully developed laminar flow in the 200 x 40 um rectangular duct (Fourier series),
    Q = 300 uL/min; local plane-Poiseuille approximation in z at lateral position y0 with
    U_m(y0) = u(y0, H/2).
  * Inertial lift (vertical): F_l = rho a^4 G_m^2 c_l(z), G_m = 4 U_m / H, with the fitted
    lift coefficients of Nizkaya et al. (2020, Phys. Fluids 32, 112017; eqs. 2-4, A1-A11),
    which extend Asmolov et al. (2018) to a/H <= 0.15, Re = 11...44; z from the bottom wall,
    positive upward.
  * Gravity: -(4/3) pi a^3 (rho_p - rho) g, rho_p = 1050 kg/m^3 (polystyrene, not given in the
    paper; band 1000 ... 1050).
  * DEP (point dipole, period-averaged over the electrode period, 2D unit cell of
    electroThermalDEPFoam_v2 for 1 V RMS between the combs):
    F_z = 2 pi eps_m a^3 Re K <d|E_rms|^2/dz>(z) * dV_rms^2,  dV_rms = V_pp / (2 sqrt 2).
  * Thresholds: V_C2 (saddle-node of the lower equilibrium A and the unstable point C,
    Zhang Fig. 4c stage II) = smallest V_pp with F_net > 0 for all z in [1.05 a, H/2];
    z_A(V) = lower stable equilibrium height; V_C1 proxy = V_pp at which z_A reaches the
    height z* of a reference bead at its measured V_C1 (8 um at 39 V_pp, or 13 um at 27 V_pp
    when the model has no lower equilibrium for 8 um at 39 V_pp).
Inputs: profiles_case08.npz (field_profile_case08.py). Output: thresholds_case08.json,
zA_curves_case08.npz.
"""
import json
import os
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
E0 = 8.8541878128e-12
RHO, MU, G = 1000.0, 1.0e-3, 9.81
W, H = 200e-6, 40e-6
Q = 300e-9 / 60                   # 300 uL/min in m^3/s
EPS_M, SIG_M = 78 * E0, 1.5e-4
EPS_P, SIG_B = 2.6 * E0, 2.4e-4
F_HZ = 1.0e6
DIAM = {"5": 4.8e-6, "8": 8.0e-6, "13": 13.0e-6}     # nominal 4.8 um is "5 um" in Fig. 6
VC1_MEAS = {"5": 48.0, "8": 39.0, "13": 27.0}        # text p. 12 (Fig. 6 marker at 13 um ~24)
VC2_FIG6 = {"5": 60.0, "8": 48.0, "13": 36.0}        # read off Fig. 6 (approximate)
REK_PLATEAU_FIG5B = 0.47                             # read off Fig. 5b, 13 um, f = 1 kHz


def reK(f, r, Ks):
    w = 2 * np.pi * f
    sp = SIG_B + 2 * Ks / r
    ep = EPS_P - 1j * sp / w
    em = EPS_M - 1j * SIG_M / w
    return ((ep - em) / (ep + 2 * em)).real


def fit_Ks():
    r = DIAM["13"] / 2
    # low-frequency limit of Re K = (sp - sm)/(sp + 2 sm)
    f = lambda Ks: (SIG_B + 2 * Ks / r - SIG_M) / (SIG_B + 2 * Ks / r + 2 * SIG_M) - REK_PLATEAU_FIG5B
    return brentq(f, 0.0, 1e-7)


def crossover(r, Ks):
    return brentq(lambda f: reK(f, r, Ks), 1e2, 1e8)


# ---------------- duct flow
def duct_u(y, z, nmax=401):
    """u(y,z)/(G H^2/mu) for -W/2<y<W/2, 0<z<H (G = -dp/dx)"""
    s = 0.0
    for n in range(1, nmax, 2):
        A = n * np.pi * np.abs(y) / H
        B = n * np.pi * W / (2 * H)
        ratio = np.exp(A - B) * (1 + np.exp(-2 * A)) / (1 + np.exp(-2 * B))   # cosh(A)/cosh(B)
        s = s + 4 / (np.pi ** 3 * n ** 3) * (1 - ratio) * np.sin(n * np.pi * z / H)
    return s  # W -> inf limit of the series: z(H-z)/(2 H^2)


def duct():
    ny, nz = 801, 201
    y = np.linspace(-W / 2, W / 2, ny)
    z = np.linspace(0, H, nz)
    Y, Z = np.meshgrid(y, z, indexing="ij")
    U = duct_u(Y, Z)
    q = np.trapezoid(np.trapezoid(U, z, axis=1), y)     # flow rate per (G H^2/mu)
    scale = Q / q
    U = U * scale
    res = dict(U_mean=Q / (W * H), U_max=float(U.max()))
    # parallel-plate check: for W -> inf the series gives z(H-z)/(2 H^2)
    zc = z
    res["series_vs_plate_centre"] = float(duct_u(0.0, H / 2) / 0.125)
    prof = {}
    for yw in [100e-6, 50e-6, 30e-6, 20e-6]:       # distance from the side wall
        y0 = W / 2 - yw
        u = duct_u(y0, zc) * scale
        Um = float(duct_u(y0, H / 2) * scale)
        par = 4 * Um * zc * (H - zc) / H ** 2
        prof[f"{yw*1e6:.0f}"] = dict(Um=Um, max_dev_from_parabola=float(np.max(np.abs(u - par)) / Um),
                                     Re=RHO * Um * H / MU)
    res["profiles_by_wall_distance_um"] = prof
    Dh = 2 * W * H / (W + H)
    res["Dh"] = Dh
    res["Re_Dh_mean"] = RHO * res["U_mean"] * Dh / MU
    res["Re_C_Umax_Dh"] = RHO * res["U_max"] * Dh / MU      # Zhang eq. (2) uses U_m and D_h
    return res


# ---------------- lift (Nizkaya et al. 2020, appendix A)
def h_slip(zeta):
    zeta = np.asarray(zeta, float)
    out = np.empty_like(zeta)
    m = zeta < 3
    xi = np.log(zeta[m] - 1)
    out[m] = (200.9 * xi - (115.7 * xi + 721) / zeta[m] - 781.1) / (-27.25 * xi ** 2 + 398.4 * xi - 1182)
    zz = zeta[~m]
    num = 1 - 5 / 4 * zz ** -3 + 5 / 4 * zz ** -5 - 23 / 48 * zz ** -7 - 1375 / 1024 * zz ** -8
    den = 1 - 15 / 16 * zz ** -3 + zz ** -5 - 3 / 8 * zz ** -7 - 4565 / 4096 * zz ** -8
    out[~m] = num / den
    return out


def c_lift(z, a):
    """lift coefficient for z in the lower half (wall at z = 0)"""
    s = z / H
    k = a / H
    zeta = z / a
    b0 = 1 + 3.32 * k - 26.45 * k ** 2
    b1 = 1 - 8.39 * k + 19.65 * k ** 2
    cvc = 2.25 * (s - 0.5) - 23.4 * (s - 0.5) ** 3
    cl0 = b0 * cvc
    ccm1 = -3.2415 * zeta - 2.6729 - 0.8373 / zeta + 0.4683 / zeta ** 2
    ccm2 = 1.8065 + 0.89934 / zeta - 1.961 / zeta ** 2 + 1.02161 / zeta ** 3
    cl1 = 4 * (1 - 2 * s) * b1 * ccm1
    U = 4 * s * (1 - s)
    Vp = U * h_slip(zeta) - 4 / 3 * k ** 2
    Vs = Vp - U
    return cl0 + Vs * cl1 + Vs ** 2 * ccm2, Vs


def lift(z, a, Um):
    cl, _ = c_lift(z, a)
    return RHO * a ** 4 * (4 * Um / H) ** 2 * cl


# ---------------- DEP profile
def load_dep(run="ideM4", key="dE2"):
    d = np.load(os.path.join(HERE, "profiles_case08.npz"))
    return d[f"{run}_z"], d[f"{run}_{key}"]


def balance(a, Um, Ks, rho_p, zp, dE2):
    z = np.linspace(1.05 * a, H / 2, 4000)
    fdep1 = 2 * np.pi * EPS_M * a ** 3 * reK(F_HZ, a, Ks) * np.interp(z, zp, dE2)  # per 1 V_rms^2
    fl = lift(z, a, Um)
    fg = -4 / 3 * np.pi * a ** 3 * (rho_p - RHO) * G
    need = -(fl + fg) / fdep1           # dV_rms^2 needed for zero net force at z
    i = int(np.argmax(need))
    dv2 = max(need[i], 0.0)
    return dict(Vpp_C2=float(2 * np.sqrt(2) * np.sqrt(dv2)), z_crit=float(z[i]),
                z=z, fl=fl, fg=fg, fdep1=fdep1)


def zA(bal, Vpp):
    dv2 = (Vpp / (2 * np.sqrt(2))) ** 2
    F = bal["fl"] + bal["fg"] + dv2 * bal["fdep1"]
    z = bal["z"]
    idx = np.where((F[:-1] > 0) & (F[1:] <= 0))[0]       # + to - : stable from below
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    return float(z[i] - F[i] * (z[i + 1] - z[i]) / (F[i + 1] - F[i]))


def main():
    out = {}
    Ks = fit_Ks()
    out["Ks_fit_S"] = Ks
    out["ReK_1MHz"] = {k: float(reK(F_HZ, d / 2, Ks)) for k, d in DIAM.items()}
    out["ReK_1MHz_Ks_half"] = {k: float(reK(F_HZ, d / 2, Ks / 2)) for k, d in DIAM.items()}
    out["ReK_1MHz_Ks_double"] = {k: float(reK(F_HZ, d / 2, 2 * Ks)) for k, d in DIAM.items()}
    out["ReK_1MHz_noKs"] = float(reK(F_HZ, 1e-6, 0.0))
    out["ReK_0p1MHz_13um"] = float(reK(1e5, DIAM["13"] / 2, Ks))
    out["crossover_Hz"] = {k: crossover(d / 2, Ks) for k, d in DIAM.items()}
    out["highfreq_limit"] = float(((EPS_P - EPS_M) / (EPS_P + 2 * EPS_M)))
    out["fc_medium_Hz"] = SIG_M / (2 * np.pi * EPS_M)
    fl = duct()
    out["flow"] = fl
    zp, dE2 = load_dep("ideM4")
    cases = {"centre": fl["profiles_by_wall_distance_um"]["100"]["Um"],
             "wall50": fl["profiles_by_wall_distance_um"]["50"]["Um"],
             "wall30": fl["profiles_by_wall_distance_um"]["30"]["Um"]}
    res = {}
    curves = {}
    Vgrid = np.linspace(0, 80, 321)
    for cname, Um in cases.items():
        res[cname] = {}
        for k, d in DIAM.items():
            a = d / 2
            b = balance(a, Um, Ks, 1050.0, zp, dE2)
            zAs = np.array([zA(b, v) for v in Vgrid])
            curves[f"{cname}_{k}"] = zAs
            res[cname][k] = dict(a_over_H=a / H, Vpp_C2=b["Vpp_C2"], z_crit_um=b["z_crit"] * 1e6,
                                 zA0_um=zA(b, 0.0) * 1e6,
                                 zA_at_VC1meas_um=zA(b, VC1_MEAS[k]) * 1e6,
                                 two_k_a=2 * (2 * np.pi / 80e-6) * a)
    out["balance"] = res
    # V_C1 proxy: calibrate z* on one size at its measured V_C1, predict the other sizes.
    # (the 8 um calibration is undefined when the model has no lower equilibrium at 39 Vpp;
    #  the 13 um bead at 27 Vpp is then used)
    for cname in cases:
        ref = "8" if np.isfinite(res[cname]["8"]["zA_at_VC1meas_um"]) else "13"
        res[cname]["VC1_proxy_reference_size"] = ref
        zstar = res[cname][ref]["zA_at_VC1meas_um"] * 1e-6
        pred = {}
        for k in DIAM:
            zz = curves[f"{cname}_{k}"]
            ok = np.where(np.isfinite(zz) & (zz >= zstar))[0]
            pred[k] = float(Vgrid[ok[0]]) if len(ok) else None
        res[cname]["VC1_proxy_zstar_um"] = zstar * 1e6
        res[cname]["VC1_proxy_Vpp"] = pred
    # sensitivities (centre plane)
    Um = cases["centre"]
    sens = {}
    for lab, kw in {"Ks_half": dict(Ks=Ks / 2), "Ks_double": dict(Ks=2 * Ks),
                    "neutrally_buoyant": dict(rho_p=1000.0)}.items():
        sens[lab] = {}
        for k, d in DIAM.items():
            args = dict(Ks=Ks, rho_p=1050.0)
            args.update(kw)
            sens[lab][k] = balance(d / 2, Um, args["Ks"], args["rho_p"], zp, dE2)["Vpp_C2"]
    for run in ["ideM1", "ideM2"]:
        z1, d1 = load_dep(run)
        sens[f"mesh_{run}"] = {k: balance(d / 2, Um, Ks, 1050.0, z1, d1)["Vpp_C2"] for k, d in DIAM.items()}
    # local (not period-averaged) DEP: most and least favourable lateral position
    for key, lab in [("dmin", "dep_local_max"), ("dmax", "dep_local_min")]:
        z1, d1 = load_dep("ideM4", key)
        sens[lab] = {k: balance(d / 2, Um, Ks, 1050.0, z1, d1)["Vpp_C2"] for k, d in DIAM.items()}
    out["sensitivity_VC2_centre"] = sens
    # size-scaling ratios
    def ratios(dct):
        return {"5/13": dct["5"] / dct["13"], "8/13": dct["8"] / dct["13"]}
    out["ratios_measured_VC1"] = ratios(VC1_MEAS)
    out["ratios_measured_VC2_fig6"] = ratios(VC2_FIG6)
    out["ratios_model_VC2"] = ratios({k: res["centre"][k]["Vpp_C2"] for k in DIAM})
    # finite-size estimate: volume average of exp(-2k z') over the sphere / point value
    x = {k: 2 * (2 * np.pi / 80e-6) * d / 2 for k, d in DIAM.items()}
    out["finite_size_dep_factor"] = {k: float(3 * (v * np.cosh(v) - np.sinh(v)) / v ** 3) for k, v in x.items()}
    out["ratio_zhang_scaling_a^-1/2"] = {"5/13": (13 / 4.8) ** 0.5, "8/13": (13 / 8) ** 0.5}
    # lift-coefficient spot values for the report
    out["lift_check"] = {k: {f"{s:.2f}": float(c_lift(np.array([s * H]), d / 2)[0][0])
                             for s in [0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45]} for k, d in DIAM.items()}
    np.savez(os.path.join(HERE, "zA_curves_case08.npz"), Vpp=Vgrid, **curves)
    json.dump(out, open(os.path.join(HERE, "thresholds_case08.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
