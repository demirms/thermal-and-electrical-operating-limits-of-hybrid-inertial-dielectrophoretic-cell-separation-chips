"""
setup_case09.py -- 2D periodic interdigitated-electrode (IDE) unit cell in the geometry of the
published Schwarz-Christoffel solution of Sun, Green and Morgan (2008, J. Phys.: Conf. Ser. 142,
012029, Fig. 1(c); also Sun, Morgan and Green 2008, 012011, Fig. 1): electrode width w = gap
g = 20 um, channel height h = 60 um (read from the axes of Fig. 1(c)), insulating gap and lid.
Written for electroThermalDEPFoam_v2 (isothermal: alphaSigma = alphaEps = bVisc = 0, no flow).
Derived from kod/case_08_zhang2018/setup_case08.py; only H (40 -> 60 um) and the number of
z cells (100 m -> 150 m, same grading ratio 20 toward z = 0) differ.

Geometry (x along the electrode period, z vertical from the electrode plane):
  x in [0, 40 um]: half electrode (+) [0, 10], gap [10, 30], half electrode (-) [30, 40];
  x = 0 and x = 40 um are electrode centre lines -> zero normal gradient of phiE;
  top wall and gap: zero normal gradient (insulating, as in the published model);
  phiE = +0.5 / -0.5 V on the electrodes (V = 0.5 V in the published notation, gap centre 0 V).

Usage (WSL, numpy only):
  python3 setup_case09.py mesh   <caseDir> <level>
  python3 setup_case09.py fields <caseDir>
"""
import os
import sys
import json
import numpy as np

HDR = "FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n"
DZ = 5e-6
T0 = 298.15
P = dict(w=20e-6, g=20e-6, H=60e-6, V=0.5, sigma=1.5e-4, eps=78 * 8.8541878128e-12,
         omega=2 * np.pi * 1.0e6, Rx=20.0, Rz=20.0)


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def hdr(cls, obj):
    return HDR.format(cls=cls, obj=obj)


def blockmesh(case, xs, ys, nxs, nys, gxs, gys, patches):
    nX, nY = len(xs), len(ys)
    vid = lambda i, j, k: k * nX * nY + j * nX + i
    verts = []
    for k in (0, 1):
        for j in range(nY):
            for i in range(nX):
                verts.append(f"    ({xs[i]:.12e} {ys[j]:.12e} {k*DZ:.3e})")
    blocks, faces = [], {}
    for j in range(nY - 1):
        for i in range(nX - 1):
            v = [vid(i, j, 0), vid(i + 1, j, 0), vid(i + 1, j + 1, 0), vid(i, j + 1, 0),
                 vid(i, j, 1), vid(i + 1, j, 1), vid(i + 1, j + 1, 1), vid(i, j + 1, 1)]
            blocks.append(f"    hex ({' '.join(map(str, v))}) ({nxs[i]} {nys[j]} 1) "
                          f"simpleGrading ({gxs[i]:.10g} {gys[j]:.10g} 1)")
            faces[(i, j)] = dict(xmin=(v[0], v[4], v[7], v[3]), xmax=(v[1], v[2], v[6], v[5]),
                                 ymin=(v[0], v[1], v[5], v[4]), ymax=(v[3], v[7], v[6], v[2]),
                                 front=(v[0], v[3], v[2], v[1]), back=(v[4], v[5], v[6], v[7]))
    bnd = []
    for name, (typ, lst) in patches.items():
        fl = " ".join("(" + " ".join(map(str, faces[b][s])) + ")" for s, b in lst)
        bnd.append(f"    {name} {{ type {typ}; faces ( {fl} ); }}")
    fb = " ".join("(" + " ".join(map(str, f[s])) + ")" for f in faces.values() for s in ("front", "back"))
    bnd.append(f"    frontAndBack {{ type empty; faces ( {fb} ); }}")
    write(f"{case}/system/blockMeshDict", hdr("dictionary", "blockMeshDict") +
          "convertToMeters 1;\nvertices\n(\n" + "\n".join(verts) + "\n);\nblocks\n(\n" +
          "\n".join(blocks) + "\n);\nedges ();\nboundary\n(\n" + "\n".join(bnd) + "\n);\n")


def first_cell(L, n, R):
    """size of the smallest cell of a block of length L, n cells, last/first ratio R"""
    if n == 1 or R == 1:
        return L / n
    r = R ** (1.0 / (n - 1))
    return L * (r - 1) / (r ** n - 1)


def mesh_case(case, level):
    m = int(level)
    nx, nz = 25 * m, 150 * m
    w2 = P["w"] / 2
    xs = [0.0, w2, w2 + P["g"] / 2, w2 + P["g"], P["w"] + P["g"]]
    Rx, Rz = P["Rx"], P["Rz"]
    blockmesh(case, xs, [0.0, P["H"]], [nx] * 4, [nz],
              [1 / Rx, Rx, 1 / Rx, Rx], [Rz],
              {"elecP": ("wall", [("ymin", (0, 0))]),
               "gap": ("wall", [("ymin", (1, 0)), ("ymin", (2, 0))]),
               "elecM": ("wall", [("ymin", (3, 0))]),
               "top": ("wall", [("ymax", (i, 0)) for i in range(4)]),
               "sides": ("wall", [("xmin", (0, 0)), ("xmax", (3, 0))])})
    write(f"{case}/system/controlDict", hdr("dictionary", "controlDict") + """
application electroThermalDEPFoam_v2;
startFrom startTime; startTime 0; stopAt endTime; endTime 2;
deltaT 1; writeControl timeStep; writeInterval 2; purgeWrite 2;
writeFormat ascii; writePrecision 14; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false;
""")
    write(f"{case}/system/fvSchemes", hdr("dictionary", "fvSchemes") + """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    write(f"{case}/system/fvSolution", hdr("dictionary", "fvSolution") + """
solvers
{
    "(phiE|phiEFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 50000; }
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0.01; maxIter 2000; }
    "(U|T|UFinal|TFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0.001; maxIter 2000; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 1; nCorrectors 1;
    nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0;
    residualControl { phiE 1e-14; }
}
relaxationFactors { fields { p 0.3; } equations { U 0.7; T 1; } }
""")
    write(f"{case}/constant/electroThermalProperties", hdr("dictionary", "electroThermalProperties") + f"""
rho [1 -3 0 0 0 0 0] 1000;
cp [0 2 -2 -1 0 0 0] 4184;
k [1 1 -3 -1 0 0 0] 0.6;
mu0 [1 -1 -1 0 0 0 0] 1e-3;
bVisc [0 0 0 -1 0 0 0] 0;
T0 [0 0 0 1 0 0 0] {T0};
sigma0 [-1 -3 3 0 0 2 0] {P['sigma']};
alphaSigma [0 0 0 -1 0 0 0] 0;
epsM [-1 -3 4 0 0 2 0] {P['eps']:.6e};
alphaEps [0 0 0 -1 0 0 0] 0;
omega [0 0 -1 0 0 0 0] {P['omega']:.6e};
propertyModel exponential;
TvalidMin 273.15; TvalidMax 333.15;
""")
    info = dict(level=m, nx_block=nx, nz=nz, cells=4 * nx * nz,
                h_edge_x=first_cell(P["w"] / 2, nx, Rx), h_wall_z=first_cell(P["H"], nz, Rz),
                h_max_x=first_cell(P["w"] / 2, nx, Rx) * Rx, h_max_z=first_cell(P["H"], nz, Rz) * Rz)
    info.update(P)
    json.dump(info, open(f"{case}/case_params.json", "w"), indent=1)


def field(case, name, cls, dims, internal, entries):
    bf = "\n".join(f"    {k} {{ {v} }}" for k, v in entries.items())
    write(f"{case}/0/{name}", hdr(cls, name) +
          f"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n{bf}\n    frontAndBack {{ type empty; }}\n}}\n")


def fields_case(case):
    pats = ("elecP", "gap", "elecM", "top", "sides")
    ns, zg = "type noSlip;", "type zeroGradient;"
    ffp = "type fixedFluxPressure; value uniform 0;"
    field(case, "U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", {k: ns for k in pats})
    field(case, "p", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0", {k: ffp for k in pats})
    field(case, "T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {T0}",
          {k: f"type fixedValue; value uniform {T0};" for k in pats})
    field(case, "phiE", "volScalarField", "[1 2 -3 0 0 -1 0]", "uniform 0",
          dict(elecP=f"type fixedValue; value uniform {P['V']};",
               elecM=f"type fixedValue; value uniform {-P['V']};",
               gap=zg, top=zg, sides=zg))


if __name__ == "__main__":
    if sys.argv[1] == "mesh":
        mesh_case(sys.argv[2], sys.argv[3])
    else:
        fields_case(sys.argv[2])
