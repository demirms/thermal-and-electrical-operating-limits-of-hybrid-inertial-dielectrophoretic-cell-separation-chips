"""
setup_g2_adiabatic.py -- G2 verification case for electroThermalCHTFoam_v2 (sigma(T) Joule source).

Adiabatic plane channel, plug flow U = 0.625 m/s, uniform field E2 over the whole length L = 13.5 mm,
H = 40 um, water only (fluidIndicator = 1). Source q = sigma0 f(T) E2 with sigma0 = 0.04 S/m and E2 chosen
so that the constant-sigma bulk rise Theta_b = q0 L/(rho c_p U) = 18.5 K (the P2/48 load of the pilot).
With T uniform over the depth (plug flow, adiabatic walls) and negligible axial conduction
(Pe_L = U L / alpha ~ 6e4) the outlet rise is
    exponential sigma: T_out - T0 = -ln(1 - a Theta_b)/a ;  linear sigma: (exp(a Theta_b) - 1)/a,  a = 0.02 1/K.

Usage: python3 setup_g2_adiabatic.py <caseDir> <exponential|linear> [nx]
"""
import json
import os
import sys

HDR = "FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n"
RHO, CP, KW = 1000.0, 4184.0, 0.6
T0, L, H, U, SIG0, A, THETA = 298.15, 13.5e-3, 40e-6, 0.625, 0.04, 0.02, 18.5


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w").write(text)


def main(case, model, nx=1350):
    nx, ny = int(nx), 4
    q0 = THETA * RHO * CP * U / L
    e2 = q0 / SIG0
    write(f"{case}/system/blockMeshDict", HDR.format(cls="dictionary", obj="blockMeshDict") + f"""
convertToMeters 1;
vertices ((0 0 0) ({L} 0 0) ({L} {H} 0) (0 {H} 0) (0 0 1e-5) ({L} 0 1e-5) ({L} {H} 1e-5) (0 {H} 1e-5));
blocks (hex (0 1 2 3 4 5 6 7) ({nx} {ny} 1) simpleGrading (1 1 1));
edges ();
boundary
(
    inlet {{ type patch; faces ((0 4 7 3)); }}
    outlet {{ type patch; faces ((1 2 6 5)); }}
    outerBottom {{ type wall; faces ((0 1 5 4)); }}
    outerTop {{ type wall; faces ((3 7 6 2)); }}
    frontAndBack {{ type empty; faces ((0 3 2 1) (4 5 6 7)); }}
);
""")
    mixed = f"type mixed; refValue uniform {T0}; refGradient uniform 0; valueFraction uniform 0; value uniform {T0};"

    def fld(name, cls, dims, internal, bcs):
        b = "\n".join(f"    {k} {{ {v} }}" for k, v in bcs.items())
        write(f"{case}/0/{name}", HDR.format(cls=cls, obj=name) +
              f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n{b}\n    frontAndBack {{ type empty; }}\n}}\n")

    zg = {k: "type zeroGradient;" for k in ("inlet", "outlet", "outerBottom", "outerTop")}
    fld("T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {T0}",
        {"inlet": f"type fixedValue; value uniform {T0};", "outlet": "type zeroGradient;",
         "outerBottom": mixed, "outerTop": mixed})
    fld("U", "volVectorField", "[0 1 -1 0 0 0 0]", f"uniform ({U} 0 0)",
        {"inlet": f"type fixedValue; value uniform ({U} 0 0);", "outlet": "type zeroGradient;",
         "outerBottom": "type slip;", "outerTop": "type slip;"})
    fld("E2", "volScalarField", "[2 2 -6 0 0 -2 0]", f"uniform {e2:.10e}", zg)
    fld("fluidIndicator", "volScalarField", "[0 0 0 0 0 0 0]", "uniform 1", zg)
    write(f"{case}/system/controlDict", HDR.format(cls="dictionary", obj="controlDict") + """
application electroThermalCHTFoam_v2;
startFrom startTime; startTime 0; stopAt endTime; endTime 3000; deltaT 1;
writeControl timeStep; writeInterval 100000; writeFormat ascii; writePrecision 12;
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
    T { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 1e-4; maxIter 5000; }
}
""")
    p = dict(rhoF=RHO, cpF=CP, kF=KW, rhoG=2200.0, cpG=840.0, kG=1.05,
             kAir=2.57e-2, betaAir=3.41e-3, nuAir=1.50e-5, PrAir=0.71, Lchar=6.0e-2, Ctop=0.1, Cbot=0.1,
             g=9.81, sigmaF=SIG0, Tamb=T0, hFixed=1e-30, hRelax=1.0, convergenceTolerance=1e-10,
             alphaSigmaF=A)
    s = HDR.format(cls="dictionary", obj="chtProperties") + "\n"
    s += "".join(f"{k:22s} {v:.10g};\n" for k, v in p.items())
    s += f"sigmaModel             {model};\n"
    write(f"{case}/constant/chtProperties", s)
    json.dump(dict(model=model, nx=nx, ny=ny, L=L, H=H, U=U, sigma0=SIG0, alpha=A, Theta_b=THETA,
                   E2=e2, q0=q0, T0=T0), open(f"{case}/case_params.json", "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
