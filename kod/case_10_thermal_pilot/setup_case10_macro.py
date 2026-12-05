"""
setup_case10_macro.py -- 2D streamwise (x) x depth (y) conjugate heat-transfer case of the Zhang et al.
(2018) hybrid DEP-inertial chip for electroThermalCHTFoam (verified solver).

Layers (bottom to top): glass slide 1 mm | water channel 40 um | 10 um solid cap whose outer face carries
the PDMS series resistance (h_top_eff = 1/(t_PDMS/k_PDMS + 1/h_air)).  x: 3 mm unheated inlet length,
13.5 mm electrode length, 5 mm downstream.
Joule source: homogenised (period-averaged) source sigma <|E_rms|^2>(y) over the electrode length,
with <|E|^2>(y) the row average of the verified IDE unit cell (case_08 ideM4, 1 V RMS), cell-averaged
so that the integral over the depth is preserved (named modelling choice: homogenisation, small
parameter period / L_e = 40 um / 13.5 mm).  The periodic part of the field is treated by the micro case.
Velocity (zeroGradient at inlet/outlet: the momentum equation is not solved, so the boundary
flux equals the cell profile): plane Poiseuille with the duct mean velocity Q/(W H) = 0.625 m/s (per-width heat-capacity
flux equals that of the 200 x 40 um duct), zero in the solids.
Outer bottom face: constant h from the heat-path band; outer top: h_top_eff.

Usage (WSL, numpy):  python3 setup_case10_macro.py <caseDir> <level 1|2> <sigma> <Vpp> <hBot>
"""
import os
import sys
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from params_case10 import (T0, RHO, CP, KW, K_GLASS, RHO_GLASS, CP_GLASS, T_GLASS, H, U_MEAN,
                           L_E, H_TOP_EFF, vrms)

HDR = "FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n"
DZ = 1e-5
L_UP, L_DN, T_CAP = 3e-3, 5e-3, 10e-6


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def faces1d(L, n, R, x0=0.0):
    """face coordinates of a blockMesh simpleGrading block (R = last/first cell size)"""
    if n == 1 or abs(R - 1) < 1e-14:
        return x0 + np.linspace(0, L, n + 1)
    r = R ** (1.0 / (n - 1))
    d = L * (r - 1) / (r ** n - 1) * r ** np.arange(n)
    return x0 + np.concatenate([[0.0], np.cumsum(d)])


def layout(level):
    m = int(level)
    xb = [(L_UP, 30 * m, 0.05), (L_E, 270 * m, 1.0), (L_DN, 50 * m, 20.0)]
    yb = [(T_GLASS, 40 * m, 0.01), (H, 40 * m, 10.0), (T_CAP, 2 * m, 1.0)]
    return xb, yb


def mesh(case, level):
    xb, yb = layout(level)
    xs = np.cumsum([0.0] + [b[0] for b in xb])
    ys = np.cumsum([0.0] + [b[0] for b in yb])
    nX, nY = len(xs), len(ys)
    vid = lambda i, j, k: k * nX * nY + j * nX + i
    verts = [f"    ({xs[i]:.12e} {ys[j]:.12e} {k*DZ:.3e})" for k in (0, 1) for j in range(nY) for i in range(nX)]
    blocks, faces = [], {}
    for j in range(nY - 1):
        for i in range(nX - 1):
            v = [vid(i, j, 0), vid(i + 1, j, 0), vid(i + 1, j + 1, 0), vid(i, j + 1, 0),
                 vid(i, j, 1), vid(i + 1, j, 1), vid(i + 1, j + 1, 1), vid(i, j + 1, 1)]
            blocks.append(f"    hex ({' '.join(map(str, v))}) ({xb[i][1]} {yb[j][1]} 1) "
                          f"simpleGrading ({xb[i][2]:.10g} {yb[j][2]:.10g} 1)")
            faces[(i, j)] = dict(xmin=(v[0], v[4], v[7], v[3]), xmax=(v[1], v[2], v[6], v[5]),
                                 ymin=(v[0], v[1], v[5], v[4]), ymax=(v[3], v[7], v[6], v[2]),
                                 front=(v[0], v[3], v[2], v[1]), back=(v[4], v[5], v[6], v[7]))
    pat = {"inlet": ("patch", [("xmin", (0, j)) for j in range(3)]),
           "outlet": ("patch", [("xmax", (2, j)) for j in range(3)]),
           "outerBottom": ("wall", [("ymin", (i, 0)) for i in range(3)]),
           "outerTop": ("wall", [("ymax", (i, 2)) for i in range(3)])}
    bnd = []
    for name, (typ, lst) in pat.items():
        fl = " ".join("(" + " ".join(map(str, faces[b][s])) + ")" for s, b in lst)
        bnd.append(f"    {name} {{ type {typ}; faces ( {fl} ); }}")
    fb = " ".join("(" + " ".join(map(str, f[s])) + ")" for f in faces.values() for s in ("front", "back"))
    bnd.append(f"    frontAndBack {{ type empty; faces ( {fb} ); }}")
    write(f"{case}/system/blockMeshDict", HDR.format(cls="dictionary", obj="blockMeshDict") +
          "convertToMeters 1;\nvertices\n(\n" + "\n".join(verts) + "\n);\nblocks\n(\n" +
          "\n".join(blocks) + "\n);\nedges ();\nboundary\n(\n" + "\n".join(bnd) + "\n);\n")


def cells(level):
    """cell-centre / extent arrays in blockMesh order (blocks j-major then i; inside x fastest)"""
    xb, yb = layout(level)
    xf = [faces1d(*b[:3], x0=x0) for b, x0 in zip(xb, np.cumsum([0.0] + [b[0] for b in xb])[:-1])]
    yf = [faces1d(*b[:3], x0=y0) for b, y0 in zip(yb, np.cumsum([0.0] + [b[0] for b in yb])[:-1])]
    out = []
    for j in range(3):
        for i in range(3):
            X0, Y0 = np.meshgrid(xf[i][:-1], yf[j][:-1], indexing="xy")
            X1, Y1 = np.meshgrid(xf[i][1:], yf[j][1:], indexing="xy")
            out.append(np.column_stack([X0.ravel(), X1.ravel(), Y0.ravel(), Y1.ravel(),
                                        np.full(X0.size, j)]))
    return np.vstack(out)


def setup(case, level, sigma, vpp, hbot):
    mesh(case, level)
    c = cells(level)
    xc, yc = 0.5 * (c[:, 0] + c[:, 1]), 0.5 * (c[:, 2] + c[:, 3])
    fluid = c[:, 4] == 1
    ind = fluid.astype(float)
    eta = (yc - T_GLASS) / H
    u = np.where(fluid, 6 * U_MEAN * eta * (1 - eta), 0.0)
    # E2: cell average of the period-averaged unit-cell profile (1 V RMS), times V_rms^2
    prof = np.load(os.path.join(HERE, "profiles_case08.npz"))
    zp, ep = prof["ideM4_z"], prof["ideM4_E2"]
    zg = np.concatenate([[0.0], zp, [H]])
    eg = np.concatenate([[ep[0]], ep, [ep[-1]]])
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (eg[1:] + eg[:-1]) * np.diff(zg))])
    F = lambda z: np.interp(z, zg, cum)
    y0, y1 = c[:, 2] - T_GLASS, c[:, 3] - T_GLASS
    e2 = np.zeros(len(c))
    inel = fluid & (xc > L_UP) & (xc < L_UP + L_E)
    e2[inel] = (F(y1[inel]) - F(y0[inel])) / (y1[inel] - y0[inel]) * vrms(vpp) ** 2
    q_check = sigma * np.sum(e2 * (c[:, 1] - c[:, 0]) * (c[:, 3] - c[:, 2]))      # W per m depth
    n = len(c)

    def lst(a):
        return f"nonuniform List<scalar> {n}\n(\n" + "\n".join(f"{v:.10e}" for v in a) + "\n)"

    def vlst(a):
        return f"nonuniform List<vector> {n}\n(\n" + "\n".join(f"({v:.10e} 0 0)" for v in a) + "\n)"

    def fld(name, cls, dims, internal, bcs):
        b = "\n".join(f"    {k} {{ {v} }}" for k, v in bcs.items())
        write(f"{case}/0/{name}", HDR.format(cls=cls, obj=name) +
              f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n{b}\n    frontAndBack {{ type empty; }}\n}}\n")

    mixed = f"type mixed; refValue uniform {T0}; refGradient uniform 0; valueFraction uniform 0; value uniform {T0};"
    fld("T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {T0}",
        {"inlet": f"type fixedValue; value uniform {T0};", "outlet": "type zeroGradient;",
         "outerBottom": mixed, "outerTop": mixed})
    fld("U", "volVectorField", "[0 1 -1 0 0 0 0]", vlst(u),
        {"inlet": "type zeroGradient;", "outlet": "type zeroGradient;",
         "outerBottom": "type fixedValue; value uniform (0 0 0);",
         "outerTop": "type fixedValue; value uniform (0 0 0);"})
    fld("E2", "volScalarField", "[2 2 -6 0 0 -2 0]", lst(e2),
        {k: "type zeroGradient;" for k in ("inlet", "outlet", "outerBottom", "outerTop")})
    fld("fluidIndicator", "volScalarField", "[0 0 0 0 0 0 0]", lst(ind),
        {k: "type zeroGradient;" for k in ("inlet", "outlet", "outerBottom", "outerTop")})
    write(f"{case}/system/controlDict", HDR.format(cls="dictionary", obj="controlDict") + """
application electroThermalCHTFoam;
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
    write(f"{case}/constant/chtProperties", s)
    info = dict(level=int(level), cells=n, sigma=sigma, Vpp=vpp, hBot=hbot, hTop=H_TOP_EFF,
                P_joule_per_m_depth=q_check, P_check_expected=None)
    json.dump(info, open(f"{case}/case_params.json", "w"), indent=1)
    np.save(f"{case}/cells.npy", c)


if __name__ == "__main__":
    setup(sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]))
