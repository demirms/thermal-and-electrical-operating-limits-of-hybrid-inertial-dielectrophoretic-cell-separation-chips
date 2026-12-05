"""
setup_buoy_slot.py -- verification case of the Boussinesq term of electroThermalDEPFoam_v3.

Vertical slot between two isothermal walls (x = 0 at T0 + dT/2, x = d at T0 - dT/2), periodic (cyclic) in the
vertical direction y, gravity gVec = (0 -9.81 0), no electric field (phiE = 0), constant viscosity (bVisc = 0).
Exact fully developed solution (zero net flux):
    u_y(xi) = s (xi/12 - xi^2/4 + xi^3/6),  xi = x/d,  s = betaT g dT d^2 / nu.

Usage: python3 setup_buoy_slot.py <caseDir> [nx]
"""
import json
import os
import sys

HDR = "FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n"
D, LY, T0, DT, BETA = 40e-6, 40e-6, 298.15, 10.0, 2.57e-4


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w").write(text)


def main(case, nx=40):
    nx, ny = int(nx), 4
    write(f"{case}/system/blockMeshDict", HDR.format(cls="dictionary", obj="blockMeshDict") + f"""
convertToMeters 1;
vertices ((0 0 0) ({D} 0 0) ({D} {LY} 0) (0 {LY} 0) (0 0 1e-6) ({D} 0 1e-6) ({D} {LY} 1e-6) (0 {LY} 1e-6));
blocks (hex (0 1 2 3 4 5 6 7) ({nx} {ny} 1) simpleGrading (1 1 1));
edges ();
boundary
(
    hot {{ type wall; faces ((0 4 7 3)); }}
    cold {{ type wall; faces ((1 2 6 5)); }}
    bottom {{ type cyclic; neighbourPatch top; faces ((0 1 5 4)); }}
    top {{ type cyclic; neighbourPatch bottom; faces ((3 7 6 2)); }}
    frontAndBack {{ type empty; faces ((0 3 2 1) (4 5 6 7)); }}
);
""")

    def fld(name, cls, dims, internal, bcs):
        b = "\n".join(f"    {k} {{ {v} }}" for k, v in bcs.items())
        write(f"{case}/0/{name}", HDR.format(cls=cls, obj=name) +
              f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n{b}\n"
              "    bottom { type cyclic; }\n    top { type cyclic; }\n    frontAndBack { type empty; }\n}\n")

    fld("T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {T0}",
        {"hot": f"type fixedValue; value uniform {T0 + DT / 2};",
         "cold": f"type fixedValue; value uniform {T0 - DT / 2};"})
    fld("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
        {"hot": "type noSlip;", "cold": "type noSlip;"})
    fld("p", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0",
        {"hot": "type fixedFluxPressure; value uniform 0;", "cold": "type fixedFluxPressure; value uniform 0;"})
    fld("phiE", "volScalarField", "[1 2 -3 0 0 -1 0]", "uniform 0",
        {"hot": "type fixedValue; value uniform 0;", "cold": "type fixedValue; value uniform 0;"})
    write(f"{case}/constant/electroThermalProperties", HDR.format(cls="dictionary", obj="electroThermalProperties") + f"""
rho [1 -3 0 0 0 0 0] 1000.0;
cp [0 2 -2 -1 0 0 0] 4184.0;
k [1 1 -3 -1 0 0 0] 0.6;
mu0 [1 -1 -1 0 0 0 0] 0.001;
bVisc [0 0 0 -1 0 0 0] 0;
T0 [0 0 0 1 0 0 0] {T0};
sigma0 [-1 -3 3 0 0 2 0] 0.04;
alphaSigma [0 0 0 -1 0 0 0] 0.02;
epsM [-1 -3 4 0 0 2 0] 6.90626649e-10;
alphaEps [0 0 0 -1 0 0 0] -0.004;
omega [0 0 -1 0 0 0 0] 6.28318531e+06;
propertyModel exponential;
TvalidMin 273.15; TvalidMax 373.15;
acetForce on;
buoyancy on;
betaT {BETA};
gVec (0 -9.81 0);
""")
    write(f"{case}/constant/physicalProperties", HDR.format(cls="dictionary", obj="physicalProperties") +
          "\nviscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-6;\n")
    write(f"{case}/system/controlDict", HDR.format(cls="dictionary", obj="controlDict") + """
application electroThermalDEPFoam_v3;
startFrom startTime; startTime 0; stopAt endTime; endTime 20000;
deltaT 1; writeControl timeStep; writeInterval 20000; purgeWrite 0;
writeFormat ascii; writePrecision 12; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false;
""")
    write(f"{case}/system/fvSchemes", HDR.format(cls="dictionary", obj="fvSchemes") + """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    write(f"{case}/system/fvSolution", HDR.format(cls="dictionary", obj="fvSolution") + """
solvers
{
    "(phiE|phiEFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0.01; maxIter 50000; }
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-20; relTol 0.01; maxIter 300; }
    "(U|T|UFinal|TFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-20; relTol 0.01; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 1; nCorrectors 1;
    nNonOrthogonalCorrectors 1; pRefCell 0; pRefValue 0;
    residualControl { phiE 1e-10; U 1e-9; T 1e-9; }
}
relaxationFactors { fields { p 0.3; } equations { U 0.7; T 1; } }
""")
    json.dump(dict(d=D, Ly=LY, T0=T0, dT=DT, betaT=BETA, g=9.81, nu=1e-6, nx=nx, ny=ny),
              open(f"{case}/case_params.json", "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
