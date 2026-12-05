"""Case generator for case_02b (Seki & Tada, Sensors 2024, 24, 7098) - CHT validation.

Purpose
    Writes the OpenFOAM 14 dictionaries and initial fields of
      (a) the 2D electric cross-section problem (channel only, run with
          electroThermalDEPFoam, gives E2 = |E_rms|^2), and
      (b) the 3D single-domain conjugate heat transfer problem
          (bottom glass 400 um + channel 500 um + top glass 1100 um,
          x-period 100 um, length 36 mm), run with electroThermalCHTFoam.

Usage (inside WSL, numpy required)
    python3 setup_case02b.py electric <caseDir> <dx_um>
    python3 setup_case02b.py cht <caseDir> <M1|M2> <sigma_S_per_m> <Q_mL_per_h> [hFixed [hTop hBot]]
    python3 setup_case02b.py fields <chtCaseDir> <electricCaseDir> <Q_mL_per_h>
      (the last step needs 0/C of both cases: foamPostProcess -func writeCellCentres)

All parameters are taken from Seki & Tada (2024): Fig. 1, Fig. 2, Eq. (1)-(13),
Eq. (22), Table 2, Table 3, Table 4, Sec. 3.1, Sec. 3.3. See.
"""
import os
import sys
import re
import numpy as np

# ---------------- reference parameters (Seki & Tada 2024) ----------------
H_CH = 500e-6        # channel height [m] (Sec. 2.1, Fig. 2a)
H_GB = 400e-6        # bottom glass thickness [m] (Sec. 2.1, Fig. 4b)
H_GT = 1100e-6       # top ITO glass thickness [m] (Sec. 2.1, Fig. 4b)
W_X = 100e-6         # spanwise period [m] (Fig. 1, Fig. 2b)
L_Z = 36e-3          # channel length [m] (Fig. 3, Fig. 9-11 axes, Sec. 3.3 X = 36 mm)
B_CH = 10e-3         # channel width for Q = Um*B*H [m] (Sec. 2.1, Sec. 3.3)
V_RMS = 5.0 / np.sqrt(2.0)   # [V] (Table 2)
T0 = 293.0           # [K] (Table 2)

PROPS = dict(rhoF=997.0, cpF=4190.0, kF=0.603,       # water (Table 3)
             rhoG=2200.0, cpG=840.0, kG=1.05,        # glass (Table 3)
             kAir=2.57e-2, betaAir=3.41e-3, nuAir=1.50e-5, PrAir=0.71,  # air (Table 3)
             Lchar=6.0e-2,                           # L = 4A/l (Eq. 8, Table 2)
             Ctop=0.1, Cbot=0.1,                     # Eq. (22)
             g=9.81)

MESHES = {  # nx, (ny_glassBottom, ny_fluid, ny_glassTop), nz
    "M1": (10, (12, 50, 15), 45),
    "M2": (20, (24, 100, 30), 90),
}
GRADING_GB = 0.25   # last/first cell in bottom glass (fine at interface)
GRADING_GT = 4.0    # last/first cell in top glass (fine at interface)
GRADING_Z = 6.0     # last/first cell along z (fine at inlet)

HEADER = """FoamFile
{{
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
"""


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def hdr(cls, loc, obj):
    return HEADER.format(cls=cls, loc=loc, obj=obj)


# ---------------------------------------------------------------- electric 2D
def electric_case(case, dx_um):
    nx = int(round(100.0 / dx_um))
    ny = int(round(500.0 / dx_um))
    n1, n2 = nx // 4, nx // 2  # electrode edges at 25 and 75 um
    bm = hdr("dictionary", "system", "blockMeshDict") + f"""
scale 1e-6;
vertices
(
    (0 0 0) (25 0 0) (75 0 0) (100 0 0)
    (0 500 0) (25 500 0) (75 500 0) (100 500 0)
    (0 0 1) (25 0 1) (75 0 1) (100 0 1)
    (0 500 1) (25 500 1) (75 500 1) (100 500 1)
);
blocks
(
    hex (0 1 5 4 8 9 13 12) ({n1} {ny} 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) ({n2} {ny} 1) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) ({n1} {ny} 1) simpleGrading (1 1 1)
);
boundary
(
    electrodeHV  {{ type wall; faces ((0 1 9 8)); }}
    bottomGap    {{ type wall; faces ((1 2 10 9)); }}
    electrodeGnd {{ type wall; faces ((2 3 11 10)); }}
    topITO       {{ type wall; faces ((4 12 13 5) (5 13 14 6) (6 14 15 7)); }}
    sides        {{ type symmetry; faces ((0 8 12 4) (3 7 15 11)); }}
    frontBack    {{ type empty; faces ((0 4 5 1) (1 5 6 2) (2 6 7 3) (8 9 13 12) (9 10 14 13) (10 11 15 14)); }}
);
"""
    write(f"{case}/system/blockMeshDict", bm)
    write(f"{case}/system/controlDict", hdr("dictionary", "system", "controlDict") + """
application electroThermalDEPFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 3; deltaT 1;
writeControl timeStep; writeInterval 3; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
""")
    write(f"{case}/system/fvSchemes", hdr("dictionary", "system", "fvSchemes") + """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div(phi,T) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    write(f"{case}/system/fvSolution", hdr("dictionary", "system", "fvSolution") + """
solvers
{
    "phiE.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 20000; }
    "p.*"    { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; }
    "(U|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 1; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
""")
    write(f"{case}/constant/electroThermalProperties",
          hdr("dictionary", "constant", "electroThermalProperties") + """
rho [1 -3 0 0 0 0 0] 997; cp [0 2 -2 -1 0 0 0] 4190; k [1 1 -3 -1 0 0 0] 0.603;
mu0 [1 -1 -1 0 0 0 0] 9.97e-4; bVisc [0 0 0 -1 0 0 0] 0; T0 [0 0 0 1 0 0 0] 293;
sigma0 [-1 -3 3 0 0 2 0] 0.01; alphaSigma [0 0 0 -1 0 0 0] 0;
epsM [-1 -3 4 0 0 2 0] 7.08e-10; alphaEps [0 0 0 -1 0 0 0] 0; omega [0 0 -1 0 0 0 0] 361911;
""")
    walls = ["electrodeHV", "bottomGap", "electrodeGnd", "topITO"]

    def field(name, cls, dims, internal, bcs):
        s = hdr(cls, "0", name) + f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n"
        for p, b in bcs.items():
            s += f"    {p} {{ {b} }}\n"
        s += "    sides { type symmetry; }\n    frontBack { type empty; }\n}\n"
        write(f"{case}/0/{name}", s)

    field("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
          {w: "type noSlip;" for w in walls})
    field("p", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0",
          {w: "type zeroGradient;" for w in walls})
    field("T", "volScalarField", "[0 0 0 1 0 0 0]", "uniform 293",
          {w: "type zeroGradient;" for w in walls})
    field("phiE", "volScalarField", "[1 2 -3 0 0 -1 0]", "uniform 0",
          {"electrodeHV": f"type fixedValue; value uniform {V_RMS:.12g};",   # Eq. (16)
           "bottomGap": "type zeroGradient;",                             # Eq. (18)
           "electrodeGnd": "type fixedValue; value uniform 0;",           # Eq. (16)
           "topITO": "type fixedValue; value uniform 0;"})                # Fig. 2b


# ---------------------------------------------------------------- CHT 3D
def cht_case(case, mesh, sigma, q_mlh, h_fixed=0.0, h_top=None, h_bot=None):
    nx, (ny1, ny2, ny3), nz = MESHES[mesh]
    y1, y2, y3 = H_GB * 1e6, (H_GB + H_CH) * 1e6, (H_GB + H_CH + H_GT) * 1e6
    lz = L_Z * 1e6
    bm = hdr("dictionary", "system", "blockMeshDict") + f"""
scale 1e-6;
vertices
(
    (0 0 0) (100 0 0) (100 {y1} 0) (0 {y1} 0)
    (0 {y2} 0) (100 {y2} 0) (100 {y3} 0) (0 {y3} 0)
    (0 0 {lz}) (100 0 {lz}) (100 {y1} {lz}) (0 {y1} {lz})
    (0 {y2} {lz}) (100 {y2} {lz}) (100 {y3} {lz}) (0 {y3} {lz})
);
blocks
(
    hex (0 1 2 3 8 9 10 11) glassBottom ({nx} {ny1} {nz}) simpleGrading (1 {GRADING_GB} {GRADING_Z})
    hex (3 2 5 4 11 10 13 12) fluid ({nx} {ny2} {nz}) simpleGrading (1 1 {GRADING_Z})
    hex (4 5 6 7 12 13 14 15) glassTop ({nx} {ny3} {nz}) simpleGrading (1 {GRADING_GT} {GRADING_Z})
);
boundary
(
    inlet  {{ type patch; faces ((0 3 2 1) (3 4 5 2) (4 7 6 5)); }}
    outlet {{ type patch; faces ((8 9 10 11) (11 10 13 12) (12 13 14 15)); }}
    outerBottom {{ type wall; faces ((0 1 9 8)); }}
    outerTop    {{ type wall; faces ((7 15 14 6)); }}
    sides {{ type symmetry; faces ((0 8 11 3) (3 11 12 4) (4 12 15 7) (1 2 10 9) (2 5 13 10) (5 6 14 13)); }}
);
"""
    write(f"{case}/system/blockMeshDict", bm)
    steady_iters = 400
    write(f"{case}/system/controlDict", hdr("dictionary", "system", "controlDict") + f"""
application electroThermalCHTFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {steady_iters}; deltaT 1;
writeControl timeStep; writeInterval 100000; writeFormat ascii; writePrecision 10;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
""")
    write(f"{case}/system/fvSchemes", hdr("dictionary", "system", "fvSchemes") + """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phiH,T) bounded Gauss linearUpwind grad(T); }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    write(f"{case}/system/fvSolution", hdr("dictionary", "system", "fvSolution") + """
solvers
{
    T { solver GAMG; smoother DILUGaussSeidel; tolerance 1e-11; relTol 1e-3; maxIter 200; }
}
""")
    p = dict(PROPS)
    p.update(sigmaF=sigma, Tamb=T0, hFixed=h_fixed, hRelax=0.5, convergenceTolerance=1e-8)
    if h_top is not None:
        p.update(hFixedTop=h_top, hFixedBot=h_bot)
    s = hdr("dictionary", "constant", "chtProperties") + "\n"
    for k, v in p.items():
        s += f"{k:22s} {v:.10g};\n"
    s += f"// Q = {q_mlh} mL/h, mesh {mesh}\n"
    write(f"{case}/constant/chtProperties", s)

    def field(name, cls, dims, internal, bcs):
        out = hdr(cls, "0", name) + f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n"
        for pn, b in bcs.items():
            out += f"    {pn} {{ {b} }}\n"
        out += "    sides { type symmetry; }\n}\n"
        write(f"{case}/0/{name}", out)

    field("T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {T0}",
          {"inlet": f"type fixedValue; value uniform {T0};",          # Fig. 2a, z = 0
           "outlet": "type zeroGradient;",                            # free-developing
           "outerBottom": f"type mixed; refValue uniform {T0}; refGradient uniform 0; valueFraction uniform 0; value uniform {T0};",
           "outerTop": f"type mixed; refValue uniform {T0}; refGradient uniform 0; valueFraction uniform 0; value uniform {T0};"})


def read_vol_field(path):
    """Read internalField of an ascii OpenFOAM vol field (scalar or vector)."""
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(", txt)
    n = int(m.group(2))
    start = m.end()
    body = txt[start:]
    if m.group(1) == "vector":
        vals = re.findall(r"\(([^()]+)\)", body[: body.find("\n)\n") + 3])
        arr = np.array([[float(x) for x in v.split()] for v in vals[:n]])
    else:
        end = body.find(")")
        arr = np.array([float(x) for x in body[:end].split()])
    assert len(arr) == n, (path, len(arr), n)
    return arr


def write_nonuniform(case, name, cls, dims, values, bcs):
    if cls == "volScalarField":
        data = "\n".join(f"{v:.10g}" for v in values)
        internal = f"nonuniform List<scalar>\n{len(values)}\n(\n{data}\n)"
    else:
        data = "\n".join(f"({a:.10g} {b:.10g} {c:.10g})" for a, b, c in values)
        internal = f"nonuniform List<vector>\n{len(values)}\n(\n{data}\n)"
    out = hdr(cls, "0", name) + f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n"
    for pn, b in bcs.items():
        out += f"    {pn} {{ {b} }}\n"
    out += "    sides { type symmetry; }\n}\n"
    write(f"{case}/0/{name}", out)


def fields(case, ecase, q_mlh):
    C = read_vol_field(f"{case}/0/C") * 1e6        # um
    Ce = read_vol_field(f"{ecase}/0/C") * 1e6
    tdirs = sorted([d for d in os.listdir(ecase) if re.fullmatch(r"[0-9.]+", d) and d != "0"], key=float)
    E2e = read_vol_field(f"{ecase}/{tdirs[-1]}/E2")
    # uniform electric grid -> 2D array [iy, ix]
    xe = np.unique(np.round(Ce[:, 0], 6))
    ye = np.unique(np.round(Ce[:, 1], 6))
    dxe = xe[1] - xe[0]
    ix = np.rint((Ce[:, 0] - xe[0]) / dxe).astype(int)
    iy = np.rint((Ce[:, 1] - ye[0]) / dxe).astype(int)
    grid = np.zeros((len(ye), len(xe)))
    grid[iy, ix] = E2e
    # CHT fluid cells: uniform in x and in channel y
    y0 = H_GB * 1e6
    fluid = (C[:, 1] > y0) & (C[:, 1] < y0 + H_CH * 1e6)
    xc = np.unique(np.round(C[fluid, 0], 6))
    yc = np.unique(np.round(C[fluid, 1], 6))
    dxc = 100.0 / len(xc)
    dyc = 500.0 / len(yc)
    fx = int(round(dxc / dxe))
    fy = int(round(dyc / dxe))
    assert abs(fx * dxe - dxc) < 1e-6 and abs(fy * dxe - dyc) < 1e-6, "grids not nested"
    coarse = grid.reshape(len(yc), fy, len(xc), fx).mean(axis=(1, 3))   # exact cell average
    E2 = np.zeros(len(C))
    jx = np.rint((C[fluid, 0] - dxc / 2) / dxc).astype(int)
    jy = np.rint((C[fluid, 1] - y0 - dyc / 2) / dyc).astype(int)
    E2[fluid] = coarse[jy, jx]
    ind = fluid.astype(float)
    # Poiseuille cell-average velocity (Eq. 1 with Um = Q/(B H))
    um = q_mlh * 1e-6 / 3600.0 / (B_CH * H_CH)
    a = (C[fluid, 1] - y0 - dyc / 2) * 1e-6
    b = (C[fluid, 1] - y0 + dyc / 2) * 1e-6
    Hh = H_CH
    uavg = 6 * um / Hh**2 * (Hh * (b**2 - a**2) / 2 - (b**3 - a**3) / 3) / (b - a)
    U = np.zeros((len(C), 3))
    U[fluid, 2] = uavg
    zg = {"inlet": "type zeroGradient;", "outlet": "type zeroGradient;",
          "outerBottom": "type zeroGradient;", "outerTop": "type zeroGradient;"}
    write_nonuniform(case, "E2", "volScalarField", "[2 2 -6 0 0 -2 0]", E2, zg)
    write_nonuniform(case, "fluidIndicator", "volScalarField", "[0 0 0 0 0 0 0]", ind, zg)
    write_nonuniform(case, "U", "volVectorField", "[0 1 -1 0 0 0 0]", U,
                     {"inlet": "type zeroGradient;", "outlet": "type zeroGradient;",
                      "outerBottom": "type fixedValue; value uniform (0 0 0);",
                      "outerTop": "type fixedValue; value uniform (0 0 0);"})
    # diagnostics
    vol = dxc * dyc * 1e-12  # per unit length, m^2
    flow_strip = np.sum(uavg[np.rint(C[fluid, 2]) == np.rint(C[fluid, 2]).min()]) * vol
    print(f"Um = {um:.6e} m/s; strip flow = {flow_strip:.6e} m3/s (target {um*H_CH*W_X:.6e})")
    print(f"int E2 dA over cross-section (CHT cells) = {coarse.sum()*vol:.6e} V^2; "
          f"(electric grid) = {grid.sum()*(dxe*1e-6)**2:.6e} V^2")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "electric":
        electric_case(sys.argv[2], float(sys.argv[3]))
    elif cmd == "cht":
        hf = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
        ht = float(sys.argv[7]) if len(sys.argv) > 8 else None
        hb = float(sys.argv[8]) if len(sys.argv) > 8 else None
        cht_case(sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), hf, ht, hb)
    elif cmd == "fields":
        fields(sys.argv[2], sys.argv[3], float(sys.argv[4]))
    else:
        raise SystemExit(__doc__)
