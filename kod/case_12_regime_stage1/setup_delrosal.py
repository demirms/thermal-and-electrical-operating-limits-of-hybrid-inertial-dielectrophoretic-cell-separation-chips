"""
setup_delrosal.py -- 3D conjugate heat-transfer case of the flow-through electroporation chip of
del Rosal et al. (2013), Lab Chip 13, 3119-3127, doi:10.1039/c3lc50382h (full text, pp. 3121-3124),
for electroThermalCHTFoam_v2.

Published data used: 5 narrow sections 200 um long, 53 um wide; wide sections 587 um wide, total length
L1 = 21 mm; depth 67 um; sigma = 0.14 S/m (KCl, room temperature); PDMS 5 mm; glass slide bottom on a
Peltier stage at 20 C; inlet fluid 20 C. E_nw = V/(L1 W2/W1 + L2) (Eq. 1).

Named modelling choices (not in the paper):
  - S-channel unrolled into a straight channel (Dean number ~1.2 and the straight device gives similar
    heating, p. 3123); the wide length is split into 6 equal segments of L1/6 (inlet, 4 between, outlet);
  - glass slide thickness t_g = 1 mm nominal (band 0.5 / 2 mm, k = 1.05 W/mK; its bottom
    face held at 20 C (Peltier, nominal heat path: very large h); glass lateral extent 6 mm from the
    channel axis (half domain, symmetry plane through the channel axis), outer side adiabatic;
  - PDMS side walls at channel height resolved (k = 0.15 W/mK); PDMS above the channel and the air as a
    series resistance on the top face (h_top = 1/(t_PDMS/k_PDMS + 1/h_air), h_air);
  - electric field: one-dimensional current conservation, |E| = E_nw in the narrow sections and
    E_nw W2/W1 in the wide ones (corner crowding at the contractions neglected), DC so E2 = E^2;
    sigma constant (one-way coupling; the problem is linear, Delta T scales with E^2);
  - velocity: fully developed rectangular-duct series solution in every section with the section's
    width, switched abruptly at the contractions (Re <= 3); the local face-flux divergence at the switches
    (net zero over each cross-section plane) is removed by the 'bounded Gauss' convection scheme, which
    solves phiH . grad T (divCorrection must stay off: it would subtract the same term twice).

Usage: python3 setup_delrosal.py <caseDir> <Q_uL_min> <E_nw_V_per_cm> <t_glass_m> [level]
"""
import json
import os
import sys

import numpy as np

HDR = "FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n"
T0 = 293.15
RHO, CP, KW = 1000.0, 4184.0, 0.6
K_G, K_P = 1.05, 0.15
SIG = 0.14
W1, W2, H = 587e-6, 53e-6, 67e-6
L1, LN, NSEC = 21e-3, 200e-6, 5
ZMAX = 6e-3
T_PDMS, H_AIR = 5e-3, 5.054 + 5.522
H_TOP = 1.0 / (T_PDMS / K_P + 1.0 / H_AIR)
H_BOT = 1e9


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w").write(text)


def faces1d(L, n, R, x0=0.0):
    if n == 1 or abs(R - 1) < 1e-14:
        return x0 + np.linspace(0, L, n + 1)
    r = R ** (1.0 / (n - 1))
    d = L * (r - 1) / (r ** n - 1) * r ** np.arange(n)
    return x0 + np.concatenate([[0.0], np.cumsum(d)])


def layout(tg, level):
    m = float(level)
    nr = lambda n: max(2, int(round(n * m)))
    lw = L1 / 6
    xb = [(lw, nr(30), 1 / 20, "W")]                       # inlet segment, fine at its end
    for s in range(NSEC):
        xb.append((LN, nr(16), 1.0, "N"))
        if s < NSEC - 1:
            xb.append((lw / 2, nr(20), 20.0, "W"))
            xb.append((lw / 2, nr(20), 1 / 20, "W"))
    xb.append((lw, nr(30), 20.0, "W"))                      # outlet segment
    yb = [(tg, nr(20), 0.08, "G"), (H, nr(8), 1.0, "C")]
    zb = [(W2 / 2, nr(4), 1.0, "n"), ((W1 - W2) / 2, nr(10), 3.0, "w"), (ZMAX - W1 / 2, nr(18), 60.0, "o")]
    return xb, yb, zb


def mesh(case, xb, yb, zb):
    xs = np.cumsum([0.0] + [b[0] for b in xb])
    ys = np.cumsum([0.0] + [b[0] for b in yb])
    zs = np.cumsum([0.0] + [b[0] for b in zb])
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
                fluid_inout = (j == 1 and k <= 1)
                if i == 0:
                    pf["inlet" if fluid_inout else "ends"].append((v[0], v[4], v[7], v[3]))
                if i == nX - 2:
                    pf["outlet" if fluid_inout else "ends"].append((v[1], v[2], v[6], v[5]))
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
    """cell bounds and block indices in blockMesh order (blocks k, j, i; inside x fastest, then y, z)"""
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


def duct_shape(yr, zr, a, b, nterm=60):
    """fully developed rectangular-duct profile (width a in z, centred; height b in y), unnormalised"""
    u = np.zeros_like(yr)
    for n in range(1, 2 * nterm, 2):
        xz, X = np.abs(n * np.pi * zr / b), n * np.pi * a / (2 * b)
        ratio = np.exp(xz - X) * (1 + np.exp(-2 * xz)) / (1 + np.exp(-2 * X))   # cosh(xz)/cosh(X), overflow-safe
        u += (1.0 / n ** 3) * (1 - ratio) * np.sin(n * np.pi * yr / b)
    return u


def duct_mean(a, b):
    yy = (np.arange(400) + 0.5) / 400 * b
    zz = (np.arange(800) + 0.5) / 800 * a - a / 2
    Y, Z = np.meshgrid(yy, zz, indexing="ij")
    return duct_shape(Y, Z, a, b).mean()


def setup(case, q_ul, e_vcm, tg, level=1.0):
    q_ul, e_vcm, tg, level = float(q_ul), float(e_vcm), float(tg), float(level)
    xb, yb, zb = layout(tg, level)
    mesh(case, xb, yb, zb)
    c = cells(xb, yb, zb)
    xc, yc, zc = (c[:, 0] + c[:, 1]) / 2, (c[:, 2] + c[:, 3]) / 2, (c[:, 4] + c[:, 5]) / 2
    bi, bj, bk = c[:, 6].astype(int), c[:, 7].astype(int), c[:, 8].astype(int)
    narrow_blk = np.array([b[3] == "N" for b in xb])
    is_narrow = narrow_blk[bi]
    fluid = (bj == 1) & ((bk == 0) | ((bk == 1) & ~is_narrow))
    Q = q_ul * 1e-9 / 60.0
    E = e_vcm * 100.0
    Ew = E * W2 / W1
    e2 = np.where(fluid, np.where(is_narrow, E ** 2, Ew ** 2), 0.0)
    vol = (c[:, 1] - c[:, 0]) * (c[:, 3] - c[:, 2]) * (c[:, 5] - c[:, 4])
    # velocity
    yr = yc - tg
    u = np.zeros(len(c))
    for wdt, sel in ((W2, fluid & is_narrow), (W1, fluid & ~is_narrow)):
        um = Q / (wdt * H)
        u[sel] = um * duct_shape(yr[sel], zc[sel], wdt, H) / duct_mean(wdt, H)
    kl = np.where(bj == 0, K_G, np.where(fluid, KW, K_P))
    ind = fluid.astype(float)
    n = len(c)
    # checks: discrete volume flow through a narrow and a wide cross-section (half domain x 2)
    xm_n = 0.5 * (np.cumsum([0.0] + [b[0] for b in xb])[1] + np.cumsum([0.0] + [b[0] for b in xb])[2])
    xn_col = xc[fluid & is_narrow][np.argmin(np.abs(xc[fluid & is_narrow] - xm_n))]
    xw_col = xc[fluid & (bi == 0)][np.argmin(np.abs(xc[fluid & (bi == 0)] - xb[0][0] / 2))]
    sel_n = fluid & (np.abs(xc - xn_col) < 1e-12)
    sel_w = fluid & (np.abs(xc - xw_col) < 1e-12)
    area = (c[:, 3] - c[:, 2]) * (c[:, 5] - c[:, 4])
    qn = 2 * np.sum(u[sel_n] * area[sel_n])
    qw = 2 * np.sum(u[sel_w] * area[sel_w])
    # discrete normalisation: every cross-section carries exactly Q (heat-capacity flux rho c_p Q)
    u[fluid & is_narrow] *= Q / qn
    u[fluid & ~is_narrow] *= Q / qw
    qn_raw, qw_raw = qn / Q, qw / Q
    qn = 2 * np.sum(u[sel_n] * area[sel_n])
    qw = 2 * np.sum(u[sel_w] * area[sel_w])
    P_half = SIG * np.sum(e2 * vol)
    V_appl = E * (L1 * W2 / W1 + NSEC * LN)
    R = (NSEC * LN) / (SIG * W2 * H) + L1 / (SIG * W1 * H)
    P_exact = V_appl ** 2 / R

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
    zg = {p: "type zeroGradient;" for p in pats}
    fld("T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {T0}",
        {"inlet": f"type fixedValue; value uniform {T0};", "outlet": "type zeroGradient;",
         "ends": "type zeroGradient;", "outerBottom": mixed, "outerTop": mixed, "side": "type zeroGradient;"})
    fld("U", "volVectorField", "[0 1 -1 0 0 0 0]", vlst(u), zg)
    fld("E2", "volScalarField", "[2 2 -6 0 0 -2 0]", lst(e2), zg)
    fld("fluidIndicator", "volScalarField", "[0 0 0 0 0 0 0]", lst(ind), zg)
    fld("kLocal", "volScalarField", "[1 1 -3 -1 0 0 0]", lst(kl), zg)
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
    p = dict(rhoF=RHO, cpF=CP, kF=KW, rhoG=2200.0, cpG=840.0, kG=K_G,
             kAir=2.57e-2, betaAir=3.41e-3, nuAir=1.50e-5, PrAir=0.71, Lchar=6.0e-2, Ctop=0.1, Cbot=0.1,
             g=9.81, sigmaF=SIG, Tamb=T0, hFixed=H_BOT, hFixedBot=H_BOT, hFixedTop=H_TOP,
             hRelax=1.0, convergenceTolerance=1e-9)
    s = HDR.format(cls="dictionary", obj="chtProperties") + "\n"
    s += "".join(f"{k:22s} {v:.10g};\n" for k, v in p.items())
    s += "sigmaModel             constant;\nuseKLocal              true;\ndivCorrection          false;\n"
    write(f"{case}/constant/chtProperties", s)
    xs = np.cumsum([0.0] + [b[0] for b in xb])
    nmid = [0.5 * (xs[i] + xs[i + 1]) for i, b in enumerate(xb) if b[3] == "N"]
    info = dict(level=level, cells=n, Q_uLmin=q_ul, E_nw_Vcm=e_vcm, t_glass=tg, V_applied=V_appl,
                P_exact_full_W=P_exact, P_mesh_full_W=2 * P_half, Q_check_narrow=qn / Q, Q_check_wide=qw / Q, Q_raw_narrow=qn_raw, Q_raw_wide=qw_raw,
                h_top=H_TOP, h_bot=H_BOT, narrow_mid_x=nmid, T0=T0, sigma=SIG,
                rhoCpQ_W_per_K=RHO * CP * Q)
    json.dump(info, open(f"{case}/case_params.json", "w"), indent=1)
    np.save(f"{case}/cells.npy", c)
    print(json.dumps(info, indent=1))


if __name__ == "__main__":
    setup(*sys.argv[1:])
