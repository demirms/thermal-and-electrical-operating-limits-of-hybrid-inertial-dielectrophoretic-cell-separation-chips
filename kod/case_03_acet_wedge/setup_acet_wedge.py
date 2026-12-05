"""
setup_acet_wedge.py -- writes an OpenFOAM case for the ACET electrode-pair
wedge verification (exact solution in acet_wedge_exact.py) for the solver
electroThermalDEPFoam_v2.

Geometry: half annulus r1 <= r <= r2, 0 <= theta <= pi (2D, one cell thick),
electrode at potential V (RMS) on theta = 0, grounded electrode on theta = pi,
gap at r = 0 outside the domain. Inner and outer arcs carry the exact phiE,
T and U (Dirichlet); electrodes: T = T0, no slip; p: fixedFluxPressure.

Usage (inside WSL, OpenFOAM environment not needed):
  python3 setup_acet_wedge.py mesh <caseDir> <Ntheta> <Nr> <V>
      -> system/, constant/ (run blockMesh and writeCellCentres afterwards)
  python3 setup_acet_wedge.py fields <caseDir> <V> [exactInit]
      -> 0/ fields (needs 0/C from foamPostProcess -func writeCellCentres)
"""
import os
import sys
import json
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

R1, R2, DZ = 10e-6, 200e-6, 5e-6
PROPS = dict(rho=1000.0, cp=4184.0, k=0.6, mu=1.0e-3, bVisc=0.02, T0=298.15,
             sigma=0.01, alpha_sigma=0.02, eps=7.08e-10, alpha_eps=-0.004,
             omega=2 * np.pi * 1.0e5)
HEADER = """FoamFile
{{
    format      ascii;
    class       {cls};
    object      {obj};
}}
"""


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(text)


def mesh_files(case, nth, nr, V):
    P = PROPS
    nb = nth // 2
    grading = (R2 / R1) ** ((nr - 1) / nr)
    c45, c135 = np.cos(np.pi / 4), np.cos(3 * np.pi / 4)
    pts = [(R1, 0), (R2, 0), (0, R2), (0, R1), (-R2, 0), (-R1, 0)]
    v = "\n".join(f"    ({x:.10e} {y:.10e} 0)" for x, y in pts)
    v += "\n" + "\n".join(f"    ({x:.10e} {y:.10e} {DZ:.3e})" for x, y in pts)
    def arc(a, b, rad, ang):
        return f"    arc {a} {b} ({rad*np.cos(ang):.10e} {rad*np.sin(ang):.10e} {{z}})"
    edges = []
    for z, off in ((0, 0), (DZ, 6)):
        for a, b, rad, ang in ((0, 3, R1, np.pi / 4), (1, 2, R2, np.pi / 4),
                               (3, 5, R1, 3 * np.pi / 4), (2, 4, R2, 3 * np.pi / 4)):
            edges.append(arc(a + off, b + off, rad, ang).replace("{z}", f"{z:.3e}"))
    bm = HEADER.format(cls="dictionary", obj="blockMeshDict") + f"""
convertToMeters 1;
vertices
(
{v}
);
blocks
(
    hex (0 1 2 3 6 7 8 9) ({nr} {nb} 1) simpleGrading ({grading:.8f} 1 1)
    hex (3 2 4 5 9 8 10 11) ({nr} {nb} 1) simpleGrading ({grading:.8f} 1 1)
);
edges
(
{chr(10).join(edges)}
);
boundary
(
    electrodeV   {{ type wall;  faces ( (0 1 7 6) ); }}
    electrodeGnd {{ type wall;  faces ( (4 5 11 10) ); }}
    innerArc     {{ type patch; faces ( (0 6 9 3) (3 9 11 5) ); }}
    outerArc     {{ type patch; faces ( (1 2 8 7) (2 4 10 8) ); }}
    frontAndBack {{ type empty; faces ( (0 3 2 1) (3 5 4 2) (6 7 8 9) (9 8 10 11) ); }}
);
"""
    write(f"{case}/system/blockMeshDict", bm)
    write(f"{case}/system/controlDict", HEADER.format(cls="dictionary", obj="controlDict") + """
application     electroThermalDEPFoam_v2;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         20000;
deltaT          1;
writeControl    timeStep;
writeInterval   250;
purgeWrite      0;
writeFormat     ascii;
writePrecision  12;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
""")
    write(f"{case}/system/fvSchemes", HEADER.format(cls="dictionary", obj="fvSchemes") + """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    write(f"{case}/system/fvSolution", HEADER.format(cls="dictionary", obj="fvSolution") + """
solvers
{
    "(phiE|phiEFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0.01; }
    "(p|pFinal)"       { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0.01; maxIter 300; }
    "(U|T|UFinal|TFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0.01; }
}
PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors      1;
    nNonOrthogonalCorrectors 1;
    pRefCell         0;
    pRefValue        0;
    residualControl
    {
        phiE 1e-10;
        U    1e-8;
        T    1e-9;
    }
}
relaxationFactors
{
    fields { p 0.3; }
    equations { U 0.7; T 1; }
}
""")
    write(f"{case}/constant/electroThermalProperties",
          HEADER.format(cls="dictionary", obj="electroThermalProperties") + f"""
rho         [1 -3 0 0 0 0 0] {P['rho']};
cp          [0 2 -2 -1 0 0 0] {P['cp']};
k           [1 1 -3 -1 0 0 0] {P['k']};
mu0         [1 -1 -1 0 0 0 0] {P['mu']};
bVisc       [0 0 0 -1 0 0 0] {P['bVisc']};
T0          [0 0 0 1 0 0 0] {P['T0']};
sigma0      [-1 -3 3 0 0 2 0] {P['sigma']};
alphaSigma  [0 0 0 -1 0 0 0] {P['alpha_sigma']};
epsM        [-1 -3 4 0 0 2 0] {P['eps']};
alphaEps    [0 0 0 -1 0 0 0] {P['alpha_eps']};
omega       [0 0 -1 0 0 0 0] {P['omega']};
propertyModel exponential;
TvalidMin   273.15;
TvalidMax   333.15;
""")
    json.dump(dict(nth=nth, nr=nr, V=V, r1=R1, r2=R2, **PROPS),
              open(f"{case}/case_params.json", "w"), indent=1)


def read_vector_boundary(path, patch):
    """Read the boundary value list of patch from an ascii volVectorField."""
    txt = open(path).read()
    i = txt.index("boundaryField")
    j = txt.index(patch, i)
    k = txt.index("value", j)
    n0 = txt.index("nonuniform List<vector>", k) + len("nonuniform List<vector>")
    s = txt[n0:].lstrip()
    n = int(s.split(None, 1)[0])
    body = s[s.index("(") + 1:]
    vals = []
    for line in body.splitlines():
        line = line.strip()
        if line.startswith("(") and len(vals) < n:
            vals.append([float(x) for x in line.strip("()").split()])
        if len(vals) == n:
            break
    return np.array(vals)


def nonuniform(kind, arr):
    if kind == "scalar":
        body = "\n".join(f"{a:.12e}" for a in arr)
        return f"nonuniform List<scalar> {len(arr)}\n(\n{body}\n)"
    body = "\n".join(f"({a[0]:.12e} {a[1]:.12e} 0)" for a in arr)
    return f"nonuniform List<vector> {len(arr)}\n(\n{body}\n)"


def field_files(case, V, exact_init=False):
    """exact_init: initial internal fields = exact solution at the cell centres
    (initial guess only; the converged steady discrete solution does not depend on it)."""
    from acet_wedge_exact import exact
    P = dict(PROPS, V=V)
    ini = dict(phi="uniform 0", T=f"uniform {P['T0']}", U="uniform (0 0 0)", p="uniform 0")
    if exact_init:
        from post_acet_wedge import read_internal
        e = exact(read_internal(f"{case}/0/C")[:, :2], P)
        ini = dict(phi=nonuniform("scalar", e["phi"]), T=nonuniform("scalar", e["T"]),
                   U=nonuniform("vector", np.c_[e["Ux"], e["Uy"]]),
                   p=nonuniform("scalar", e["p"] / P["rho"]))
    bc = {}
    for patch in ("innerArc", "outerArc"):
        xy = read_vector_boundary(f"{case}/0/C", patch)[:, :2]
        bc[patch] = exact(xy, P)
    T0 = P['T0']
    def f(name, cls, dims, internal, entries):
        bf = "\n".join(f"    {k}\n    {{\n{v}\n    }}" for k, v in entries.items())
        write(f"{case}/0/{name}", HEADER.format(cls=cls, obj=name) +
              f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n{bf}\n    frontAndBack {{ type empty; }}\n}}\n")
    fv = lambda kind, a: f"        type fixedValue;\n        value {nonuniform(kind, a)};"
    f("phiE", "volScalarField", "[1 2 -3 0 0 -1 0]", ini["phi"], {
        "electrodeV": f"        type fixedValue;\n        value uniform {V};",
        "electrodeGnd": "        type fixedValue;\n        value uniform 0;",
        "innerArc": fv("scalar", bc["innerArc"]["phi"]),
        "outerArc": fv("scalar", bc["outerArc"]["phi"])})
    f("T", "volScalarField", "[0 0 0 1 0 0 0]", ini["T"], {
        "electrodeV": f"        type fixedValue;\n        value uniform {T0};",
        "electrodeGnd": f"        type fixedValue;\n        value uniform {T0};",
        "innerArc": fv("scalar", bc["innerArc"]["T"]),
        "outerArc": fv("scalar", bc["outerArc"]["T"])})
    uv = lambda b: np.c_[b["Ux"], b["Uy"]]
    f("U", "volVectorField", "[0 1 -1 0 0 0 0]", ini["U"], {
        "electrodeV": "        type noSlip;",
        "electrodeGnd": "        type noSlip;",
        "innerArc": fv("vector", uv(bc["innerArc"])),
        "outerArc": fv("vector", uv(bc["outerArc"]))})
    ffp = "        type fixedFluxPressure;\n        value uniform 0;"
    f("p", "volScalarField", "[0 2 -2 0 0 0 0]", ini["p"], {
        "electrodeV": ffp, "electrodeGnd": ffp, "innerArc": ffp, "outerArc": ffp})


if __name__ == "__main__":
    if sys.argv[1] == "mesh":
        mesh_files(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]))
    else:
        field_files(sys.argv[2], float(sys.argv[3]),
                    len(sys.argv) > 4 and sys.argv[4] == "exactInit")
