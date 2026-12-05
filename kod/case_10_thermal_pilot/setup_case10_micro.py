"""
setup_case10_micro.py -- coupled electro-thermal-flow IDE unit cell (cross-section normal to the fingers)
for electroThermalDEPFoam_v2 (verified solver; ACET wedge verification).

Geometry and mesh: identical to the verified case_08 unit cell (setup_case08.py): x in [0, 40 um]
(half electrode +, gap, half electrode -), y in [0, H = 40 um]; mesh level m: 25 m cells per x block,
100 m cells in y, graded to the electrode edges.
Fingers are parallel to the main flow (U arms of the Zhang serpentine), so the axial Poiseuille flow is
normal to the plane and does not enter the in-plane problem; the in-plane velocity is the ACET flow
(with buoyancy neglected; checked separately).
Boundary conditions (named modelling choices):
  phiE: +-V_rms/2 on the electrodes, zero normal gradient on the gap and the PDMS top (insulating);
  T:    electrode plane held at the local wall temperature T0 (glass conducts the periodic part of the
        heat; k_glass/k_water = 1.75 and the glass is 25 periods thick), top (PDMS) adiabatic;
        no axial-advection sink -> conduction-limited local hot spot (upper-bound type for the local
        temperature excess and its gradient);
  U:    no slip on the bottom and top; sides x = 0, 40 um: symmetry planes (electrode centre lines).
Properties: sigma(T) = sigma0 exp(0.02 dT), eps(T) = eps exp(-0.004 dT), mu = mu0 exp(-0.02 dT).

Usage (WSL):  python3 setup_case10_micro.py <caseDir> <level> <sigma> <Vpp>
"""
import os
import sys
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import setup_case08 as s8
from params_case10 import T0, RHO, CP, KW, MU, ALPHA_SIG, ALPHA_EPS, B_VISC, EPS_M, OMEGA, vrms


def setup(case, level, sigma, vpp):
    m = int(level)
    nx, nz = 25 * m, 100 * m
    P = s8.P
    w2 = P["w"] / 2
    xs = [0.0, w2, w2 + P["g"] / 2, w2 + P["g"], P["w"] + P["g"]]
    Rx, Rz = P["Rx"], P["Rz"]
    s8.blockmesh(case, xs, [0.0, P["H"]], [nx] * 4, [nz],
                 [1 / Rx, Rx, 1 / Rx, Rx], [Rz],
                 {"elecP": ("wall", [("ymin", (0, 0))]),
                  "gap": ("wall", [("ymin", (1, 0)), ("ymin", (2, 0))]),
                  "elecM": ("wall", [("ymin", (3, 0))]),
                  "top": ("wall", [("ymax", (i, 0)) for i in range(4)]),
                  "sideL": ("symmetryPlane", [("xmin", (0, 0))]),
                  "sideR": ("symmetryPlane", [("xmax", (3, 0))])})
    s8.write(f"{case}/system/controlDict", s8.hdr("dictionary", "controlDict") + """
application electroThermalDEPFoam_v2;
startFrom startTime; startTime 0; stopAt endTime; endTime 20000;
deltaT 1; writeControl timeStep; writeInterval 1000; purgeWrite 1;
writeFormat ascii; writePrecision 12; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false;
""")
    s8.write(f"{case}/system/fvSchemes", s8.hdr("dictionary", "fvSchemes") + """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    s8.write(f"{case}/system/fvSolution", s8.hdr("dictionary", "fvSolution") + """
solvers
{
    "(phiE|phiEFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0.01; maxIter 50000; }
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0.01; maxIter 300; }
    "(U|T|UFinal|TFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0.01; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 1; nCorrectors 1;
    nNonOrthogonalCorrectors 1; pRefCell 0; pRefValue 0;
    residualControl { phiE 1e-10; U 1e-8; T 1e-9; }
}
relaxationFactors { fields { p 0.3; } equations { U 0.7; T 1; } }
""")
    s8.write(f"{case}/constant/electroThermalProperties", s8.hdr("dictionary", "electroThermalProperties") + f"""
rho [1 -3 0 0 0 0 0] {RHO};
cp [0 2 -2 -1 0 0 0] {CP};
k [1 1 -3 -1 0 0 0] {KW};
mu0 [1 -1 -1 0 0 0 0] {MU};
bVisc [0 0 0 -1 0 0 0] {B_VISC};
T0 [0 0 0 1 0 0 0] {T0};
sigma0 [-1 -3 3 0 0 2 0] {sigma:.8e};
alphaSigma [0 0 0 -1 0 0 0] {ALPHA_SIG};
epsM [-1 -3 4 0 0 2 0] {EPS_M:.8e};
alphaEps [0 0 0 -1 0 0 0] {ALPHA_EPS};
omega [0 0 -1 0 0 0 0] {OMEGA:.8e};
propertyModel exponential;
TvalidMin 273.15; TvalidMax 373.15;
""")
    pats = ("elecP", "gap", "elecM", "top")
    ns, zg = "type noSlip;", "type zeroGradient;"
    ffp = "type fixedFluxPressure; value uniform 0;"
    sym = "type symmetryPlane;"

    def field(name, cls, dims, internal, entries):
        bf = "\n".join(f"    {k} {{ {v} }}" for k, v in entries.items())
        s8.write(f"{case}/0/{name}", s8.hdr(cls, name) +
                 f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n{bf}\n    frontAndBack {{ type empty; }}\n}}\n")

    U = {k: ns for k in pats}; U["sideL"] = U["sideR"] = sym
    p = {k: ffp for k in pats}; p["sideL"] = p["sideR"] = sym
    T = {k: f"type fixedValue; value uniform {T0};" for k in ("elecP", "gap", "elecM")}
    T["top"] = zg; T["sideL"] = T["sideR"] = sym
    v = vrms(vpp) / 2
    ph = dict(elecP=f"type fixedValue; value uniform {v:.10g};", elecM=f"type fixedValue; value uniform {-v:.10g};",
              gap=zg, top=zg, sideL=sym, sideR=sym)
    field("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", U)
    field("p", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0", p)
    field("T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {T0}", T)
    field("phiE", "volScalarField", "[1 2 -3 0 0 -1 0]", "uniform 0", ph)
    info = dict(level=m, cells=4 * nx * nz, sigma=sigma, Vpp=vpp, V_rms_diff=vrms(vpp),
                h_edge_x=s8.first_cell(P["w"] / 2, nx, Rx), h_wall_y=s8.first_cell(P["H"], nz, Rz))
    json.dump(info, open(f"{case}/case_params.json", "w"), indent=1)


if __name__ == "__main__":
    setup(sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]))
