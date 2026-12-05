"""
setup_zhang3d.py -- 3D conjugate heat-transfer case of the Zhang et al. (2018) hybrid DEP-inertial chip
(Sens. Actuators B 267, 14-25) for electroThermalCHTFoam_v2: regime-map stage 2, block C.
Purpose: lateral heat spreading in the glass slide that the 2D streamwise x depth macro model cannot
represent.

Geometry (x streamwise, y depth, z lateral; half domain, symmetry plane z = 0 through the channel axis):
  glass slide 0 < y < 1 mm (k = 1.05), channel 1 mm < y < 1.04 mm, |z| < 100 um (water), PDMS beside the
  channel at channel height (k = 0.15); PDMS above (5 mm) + air as a series resistance on the top face
  (h_top_eff of the pilot, params_case10.H_TOP_EFF); glass bottom face: constant h of the heat-path band.
  x: 3 mm unheated, L_e = 13.5 mm heated, 5 mm downstream (as the 2D pilot).
  Configurations (named modelling choices):
    a  single straight channel, glass and PDMS extend laterally to z = 6 mm, side face adiabatic
       (largest lateral loss -> lower bound of dT);
    b  serpentine legs side by side: symmetry (adiabatic) plane at half the leg pitch, z = p/2,
       p = 500 um (U-turn width 700 um minus one channel width, Zhang 2018 Sec. 3.1; reading of the
       drawing to be verified) -> neighbouring legs heat each other (upper bound of dT).
Source: sigma <|E_rms|^2>(y) of the verified IDE unit cell (case_08 ideM4, 1 V rms; the same cell-averaged
depth profile as the 2D macro), uniform across the channel width and over L_e, fluid only.
Velocity: fully developed rectangular-duct series solution (200 x 40 um), normalised so that the discrete
flux through the half section is Q/2 (divergence-free: the profile does not change along x).

Usage: python3 setup_zhang3d.py <caseDir> <config a|b> <level> <sigma> <Vpp> <hBot> [Q_uL_min]
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from params_case10 import (T0, RHO, CP, KW, K_GLASS, RHO_GLASS, CP_GLASS, T_GLASS, H, W, K_PDMS,  # noqa: E402
                           H_TOP_EFF, vrms)
from setup_delrosal import faces1d, duct_shape  # noqa: E402

HDR = "FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n"
L_UP, L_E, L_DN = 3e-3, 13.5e-3, 5e-3


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w").write(text)


def layout(cfg, level):
    m = int(level)
    xb = [(L_UP, 8, 0.1), (L_E, 90, 1.0), (L_DN, 15, 10.0)]          # axial: not refined (pilot: 0.06 %)
    yb = [(T_GLASS, 14 * m, 0.08), (H, 8 * m, 1.0)]
    if cfg == "a":
        zb = [(W / 2, 5 * m, 1.0), (6e-3 - W / 2, 15 * m, 40.0)]
    else:
        zb = [(W / 2, 5 * m, 1.0), (250e-6 - W / 2, 6 * m, 1.0)]
    return xb, yb, zb


def mesh(case, xb, yb, zb):
    xs, ys, zs = (np.cumsum([0.0] + [b[0] for b in bb]) for bb in (xb, yb, zb))
    nX, nY, nZ = len(xs), len(ys), len(zs)
    vid = lambda i, j, k: k * nX * nY + j * nX + i
    verts = [f"    ({xs[i]:.12e} {ys[j]:.12e} {zs[k]:.12e})" for k in range(nZ) for j in range(nY) for i in range(nX)]
    blocks, pf = [], {n: [] for n in ("inlet", "outlet", "ends", "outerBottom", "outerTop", "sym", "side")}
    for k in range(nZ - 1):
        for j in range(nY - 1):
            for i in range(nX - 1):
                v = [vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k),
                     vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j + 1, k + 1), vid(i, j + 1, k + 1)]
                blocks.append(f"    hex ({' '.join(map(str, v))}) ({xb[i][1]} {yb[j][1]} {zb[k][1]}) "
                              f"simpleGrading ({xb[i][2]:.10g} {yb[j][2]:.10g} {zb[k][2]:.10g})")
                fl = (j == 1 and k == 0)
                if i == 0:
                    pf["inlet" if fl else "ends"].append((v[0], v[4], v[7], v[3]))
                if i == nX - 2:
                    pf["outlet" if fl else "ends"].append((v[1], v[2], v[6], v[5]))
                if j == 0:
                    pf["outerBottom"].append((v[0], v[1], v[5], v[4]))
                if j == nY - 2:
                    pf["outerTop"].append((v[3], v[7], v[6], v[2]))
                if k == 0:
                    pf["sym"].append((v[0], v[3], v[2], v[1]))
                if k == nZ - 2:
                    pf["side"].append((v[4], v[5], v[6], v[7]))
    types = dict(inlet="patch", outlet="patch", ends="wall", outerBottom="wall", outerTop="wall",
                 sym="symmetryPlane", side="wall")
    bnd = [f"    {n} {{ type {types[n]}; faces ( " + " ".join("(" + " ".join(map(str, f)) + ")" for f in fl) + " ); }"
           for n, fl in pf.items()]
    write(f"{case}/system/blockMeshDict", HDR.format(cls="dictionary", obj="blockMeshDict") +
          "convertToMeters 1;\nvertices\n(\n" + "\n".join(verts) + "\n);\nblocks\n(\n" +
          "\n".join(blocks) + "\n);\nedges ();\nboundary\n(\n" + "\n".join(bnd) + "\n);\n")


def cells(xb, yb, zb):
    def fl(bb):
        x0s = np.cumsum([0.0] + [b[0] for b in bb])[:-1]
        return [faces1d(b[0], b[1], b[2], x0=x0) for b, x0 in zip(bb, x0s)]
    xf, yf, zf = fl(xb), fl(yb), fl(zb)
    out = []
    for k in range(len(zb)):
        for j in range(len(yb)):
            for i in range(len(xb)):
                Z0, Y0, X0 = np.meshgrid(zf[k][:-1], yf[j][:-1], xf[i][:-1], indexing="ij")
                Z1, Y1, X1 = np.meshgrid(zf[k][1:], yf[j][1:], xf[i][1:], indexing="ij")
                n = X0.size
                out.append(np.column_stack([X0.ravel(), X1.ravel(), Y0.ravel(), Y1.ravel(), Z0.ravel(), Z1.ravel(),
                                            np.full(n, i), np.full(n, j), np.full(n, k)]))
    return np.vstack(out)


def setup(case, cfg, level, sigma, vpp, hbot, q_ul=300.0):
    sigma, vpp, hbot, q_ul = float(sigma), float(vpp), float(hbot), float(q_ul)
    xb, yb, zb = layout(cfg, level)
    mesh(case, xb, yb, zb)
    c = cells(xb, yb, zb)
    xc, yc, zc = (c[:, 0] + c[:, 1]) / 2, (c[:, 2] + c[:, 3]) / 2, (c[:, 4] + c[:, 5]) / 2
    bi, bj, bk = c[:, 6].astype(int), c[:, 7].astype(int), c[:, 8].astype(int)
    fluid = (bj == 1) & (bk == 0)
    Q = q_ul * 1e-9 / 60.0
    yr = yc - T_GLASS
    u = np.zeros(len(c))
    u[fluid] = duct_shape(yr[fluid], zc[fluid], W, H)
    area = (c[:, 3] - c[:, 2]) * (c[:, 5] - c[:, 4])
    col = fluid & (bi == 1) & np.isclose(xc, xc[fluid & (bi == 1)].min())
    u[fluid] *= (Q / 2) / np.sum(u[col] * area[col])
    q_check = np.sum(u[col] * area[col]) * 2 / Q
    prof = np.load(os.path.join(HERE, "profiles_case08.npz"))
    zp, ep = prof["ideM4_z"], prof["ideM4_E2"]
    zg = np.concatenate([[0.0], zp, [H]])
    eg = np.concatenate([[ep[0]], ep, [ep[-1]]])
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (eg[1:] + eg[:-1]) * np.diff(zg))])
    F = lambda z: np.interp(z, zg, cum)
    y0, y1 = c[:, 2] - T_GLASS, c[:, 3] - T_GLASS
    inel = fluid & (bi == 1)
    e2 = np.zeros(len(c))
    e2[inel] = (F(y1[inel]) - F(y0[inel])) / (y1[inel] - y0[inel]) * vrms(vpp) ** 2
    vol = (c[:, 1] - c[:, 0]) * area
    P_full = 2 * sigma * np.sum(e2 * vol)
    kl = np.where(bj == 0, K_GLASS, np.where(fluid, KW, K_PDMS))
    n = len(c)

    def lst(a):
        return f"nonuniform List<scalar> {n}\n(\n" + "\n".join(f"{v:.10e}" for v in a) + "\n)"

    def vlst(a):
        return f"nonuniform List<vector> {n}\n(\n" + "\n".join(f"({v:.10e} 0 0)" for v in a) + "\n)"

    pats = ("inlet", "outlet", "ends", "outerBottom", "outerTop", "side")

    def fld(name, cls, dims, internal, bcs):
        b = "\n".join(f"    {k} {{ {v} }}" for k, v in bcs.items())
        write(f"{case}/0/{name}", HDR.format(cls=cls, obj=name) +
              f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n{b}\n    sym {{ type symmetryPlane; }}\n}}\n")

    mixed = f"type mixed; refValue uniform {T0}; refGradient uniform 0; valueFraction uniform 0; value uniform {T0};"
    zgr = {p: "type zeroGradient;" for p in pats}
    fld("T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {T0}",
        {"inlet": f"type fixedValue; value uniform {T0};", "outlet": "type zeroGradient;",
         "ends": "type zeroGradient;", "outerBottom": mixed, "outerTop": mixed, "side": "type zeroGradient;"})
    fld("U", "volVectorField", "[0 1 -1 0 0 0 0]", vlst(u), zgr)
    fld("E2", "volScalarField", "[2 2 -6 0 0 -2 0]", lst(e2), zgr)
    fld("fluidIndicator", "volScalarField", "[0 0 0 0 0 0 0]", lst(fluid.astype(float)), zgr)
    fld("kLocal", "volScalarField", "[1 1 -3 -1 0 0 0]", lst(kl), zgr)
    write(f"{case}/system/controlDict", HDR.format(cls="dictionary", obj="controlDict") + """
application electroThermalCHTFoam_v2;
startFrom startTime; startTime 0; stopAt endTime; endTime 3000; deltaT 1;
writeControl timeStep; writeInterval 100000; writeFormat ascii; writePrecision 10;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
""")
    write(f"{case}/system/fvSchemes", HDR.format(cls="dictionary", obj="fvSchemes") + """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phiH,T) bounded Gauss linearUpwind grad(T); }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    write(f"{case}/system/fvSolution", HDR.format(cls="dictionary", obj="fvSolution") + """
solvers
{
    T { solver GAMG; smoother DILUGaussSeidel; tolerance 1e-12; relTol 1e-3; maxIter 500; }
}
""")
    p = dict(rhoF=RHO, cpF=CP, kF=KW, rhoG=RHO_GLASS, cpG=CP_GLASS, kG=K_GLASS,
             kAir=2.57e-2, betaAir=3.41e-3, nuAir=1.50e-5, PrAir=0.71, Lchar=6.0e-2, Ctop=0.1, Cbot=0.1,
             g=9.81, sigmaF=sigma, Tamb=T0, hFixed=hbot, hFixedBot=hbot, hFixedTop=H_TOP_EFF,
             hRelax=1.0, convergenceTolerance=1e-9)
    s = HDR.format(cls="dictionary", obj="chtProperties") + "\n"
    s += "".join(f"{k:22s} {v:.10g};\n" for k, v in p.items())
    s += "sigmaModel             constant;\nuseKLocal              true;\ndivCorrection          false;\n"
    write(f"{case}/constant/chtProperties", s)
    info = dict(config=cfg, level=int(level), cells=n, sigma=sigma, Vpp=vpp, hBot=hbot, hTop=H_TOP_EFF,
                Q_uL_min=q_ul, P_full_W=P_full, Theta_b=P_full / (RHO * CP * Q), Q_check=q_check, T0=T0,
                zmax=float(c[:, 5].max()))
    json.dump(info, open(f"{case}/case_params.json", "w"), indent=1)
    np.save(f"{case}/cells.npy", c)
    print(json.dumps(info, indent=1))


if __name__ == "__main__":
    setup(*sys.argv[1:])
