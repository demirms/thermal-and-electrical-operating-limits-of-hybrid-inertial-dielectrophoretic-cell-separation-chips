"""
setup_bc_slab.py -- check of the outer-face Robin condition of electroThermalCHTFoam_v2 when the solid
next to the outer face is not glass (useKLocal, k = 0.15 W/mK, PDMS-like) -- fix of 2026-12-03.

1D slab 0 < y < d (d = 1 mm, ny cells, one cell in x), no flow, uniform volumetric source q.
Bottom: Robin h_b = 1e9 (near-isothermal sink), top: Robin h_t = 10 W/m2K, ambient T0.
'kG' in chtProperties is kept at the glass value 1.05 so that the old code (kG in the value fraction)
would be visibly wrong. Closed solution of -k T'' = q, k T'(0) = h_b th(0), -k T'(d) = h_t th(d):
    th(y) = A + B y - q y^2/(2k),  B = h_b A / k,
    A from the top condition: -k (B - q d/k) = h_t (A + B d - q d^2/(2k)).
Usage: python3 setup_bc_slab.py <caseDir> [ny]
"""
import json
import os
import sys

HDR = "FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n"
T0, D, KS, Q3, HB, HT = 298.15, 1e-3, 0.15, 1e5, 1e9, 10.0


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w").write(text)


def closed():
    # A + B d - q d^2/(2k) = th_d ; B = hb A/k ; -k B + q d = ht th_d
    # => -hb A + q d = ht (A (1 + hb d/k) - q d^2/(2k))
    A = (Q3 * D + HT * Q3 * D ** 2 / (2 * KS)) / (HB + HT * (1 + HB * D / KS))
    B = HB * A / KS
    thd = A + B * D - Q3 * D ** 2 / (2 * KS)
    return dict(th_bottom=A, th_top=thd, q_top=HT * thd, q_bottom=HB * A, q_total=Q3 * D)


def main(case, ny=200):
    ny = int(ny)
    e2 = Q3 / 1.0   # sigmaF = 1
    write(f"{case}/system/blockMeshDict", HDR.format(cls="dictionary", obj="blockMeshDict") + f"""
convertToMeters 1;
vertices ((0 0 0) (1e-5 0 0) (1e-5 {D} 0) (0 {D} 0) (0 0 1e-5) (1e-5 0 1e-5) (1e-5 {D} 1e-5) (0 {D} 1e-5));
blocks (hex (0 1 2 3 4 5 6 7) (1 {ny} 1) simpleGrading (1 1 1));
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
        {"inlet": "type zeroGradient;", "outlet": "type zeroGradient;", "outerBottom": mixed, "outerTop": mixed})
    fld("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", zg)
    fld("E2", "volScalarField", "[2 2 -6 0 0 -2 0]", f"uniform {e2:.10e}", zg)
    fld("fluidIndicator", "volScalarField", "[0 0 0 0 0 0 0]", "uniform 1", zg)
    fld("kLocal", "volScalarField", "[1 1 -3 -1 0 0 0]", f"uniform {KS}", zg)
    write(f"{case}/system/controlDict", HDR.format(cls="dictionary", obj="controlDict") + """
application electroThermalCHTFoam_v2;
startFrom startTime; startTime 0; stopAt endTime; endTime 200; deltaT 1;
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
    T { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
""")
    p = dict(rhoF=1000.0, cpF=4184.0, kF=KS, rhoG=2200.0, cpG=840.0, kG=1.05,
             kAir=2.57e-2, betaAir=3.41e-3, nuAir=1.50e-5, PrAir=0.71, Lchar=6.0e-2, Ctop=0.1, Cbot=0.1,
             g=9.81, sigmaF=1.0, Tamb=T0, hFixed=HB, hFixedBot=HB, hFixedTop=HT,
             hRelax=1.0, convergenceTolerance=1e-10)
    s = HDR.format(cls="dictionary", obj="chtProperties") + "\n"
    s += "".join(f"{k:22s} {v:.10g};\n" for k, v in p.items())
    s += "sigmaModel             constant;\nuseKLocal              true;\ndivCorrection          false;\n"
    write(f"{case}/constant/chtProperties", s)
    info = dict(ny=ny, d=D, k=KS, q=Q3, h_b=HB, h_t=HT, T0=T0, closed=closed())
    json.dump(info, open(f"{case}/case_params.json", "w"), indent=1)
    print(json.dumps(info, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
