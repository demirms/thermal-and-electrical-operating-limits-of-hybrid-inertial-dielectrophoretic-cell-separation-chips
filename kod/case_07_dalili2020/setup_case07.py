"""setup_case07.py -- writes the 2D OpenFOAM case of the electric field in the cross-section
normal to the tilted electrode pair of Dalili et al. (2020, Sci. Rep. 10:11718) for
electroThermalDEPFoam_v2 (isothermal: alphaSigma = alphaEps = bVisc = 0, Joule source off
through rho*cp = 1e30, no flow).

Usage (WSL, OpenFOAM 14 sourced):
    python3 setup_case07.py mesh   <caseDir> <h_um> <M1|M2|M3>   # blockMeshDict, dictionaries
    python3 setup_case07.py fields <caseDir>                     # 0/ fields
    python3 setup_case07.py count  <h_um> <M1|M2|M3>             # cell count only

Geometry (paper p. 3-5, Methods p. 8): channel height h, two coplanar electrodes of width w
on the bottom wall separated by a gap g = 10 um; w = 40, 40, 60, 80 um for h = 25, 40, 60,
75 um (the widths chosen by the authors). Coordinates: x normal to the electrode edges
(x = 0 at the gap centre), z vertical (z = 0 bottom). The domain extends Lout = max(250 um,
8 h) beyond the outer electrode edges; the outer vertical faces are insulating.
Potential: the paper's simulation boundary values, +-1 V amplitude (paper p. 8; the paper
labels this "2 V peak to peak", p. 3) -> +-0.70711 V RMS (v2 convention: phiE boundary values
are RMS); every other boundary insulating (zero normal current). PHYS['Vpp'] = 2 is that
label: the potential difference between the electrodes has amplitude 2 V, i.e. it equals a
generator output of 4 Vpp. traj_case07.py scales the field accordingly (Vpp_ref = 4 V).
Mesh: structured, five blocks along x (outer, electrode, gap, electrode, outer), one block
in z; geometric refinement towards the four electrode edges (first cell h0, ratio r, cap
hmax; outer blocks coarsen to hout) and towards the bottom wall (same h0, r, hmax).
"""
import json
import os
import sys

import numpy as np

MESH = dict(M1=dict(h0=0.05e-6, r=1.08, hmax=0.5e-6, hout=2.0e-6),
            M2=dict(h0=0.025e-6, r=1.05, hmax=0.3e-6, hout=2.0e-6),
            M3=dict(h0=0.0125e-6, r=1.04, hmax=0.2e-6, hout=1.5e-6))
WIDTH = {25: 40e-6, 40: 40e-6, 60: 60e-6, 75: 80e-6}
GAP = 10e-6
PHYS = dict(Vpp=2.0, sigma=2.03e-3, eps_r=76.4, eps0=8.8541878128e-12, mu=1.0e-3,
            rho=1000.0, T0=293.15)
DZ = 1.0e-6

HDR = """FoamFile
{{
    format ascii;
    class {cls};
    object {obj};
}}
"""


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def hdr(cls, obj):
    return HDR.format(cls=cls, obj=obj)


def zone(h0, r, hmax, Lmax):
    """largest geometric zone (first cell h0, ratio r, last cell <= hmax, length <= Lmax)"""
    n = 0
    while True:
        m = n + 1
        Lz = h0 * (r ** m - 1) / (r - 1)
        if h0 * r ** (m - 1) > hmax or Lz > Lmax:
            break
        n = m
    return n, h0 * (r ** n - 1) / (r - 1), h0 * r ** max(n - 1, 0)


def two_sided(L, h0, r, hmax):
    n, Lz, hl = zone(h0, r, hmax, 0.45 * L)
    rem = L - 2 * Lz
    nm = max(1, int(round(rem / hl)))
    e = r ** (n - 1)
    return [(Lz / L, n, e), (rem / L, nm, 1.0), (Lz / L, n, 1.0 / e)]


def one_sided(L, h0, r, hmax, fine_at_end=True):
    n, Lz, hl = zone(h0, r, hmax, 0.9 * L)
    rem = L - Lz
    nm = max(1, int(round(rem / hl)))
    e = r ** (n - 1)
    secs = [(rem / L, nm, 1.0), (Lz / L, n, 1.0 / e)]
    return secs if fine_at_end else [(s[0], s[1], 1.0 / s[2]) for s in secs[::-1]]


def ncell(secs):
    return sum(s[1] for s in secs)


def gstr(secs):
    if len(secs) == 1:
        return f"{secs[0][2]:.10g}"
    n = ncell(secs)
    return "(" + " ".join(f"({s[0]:.12g} {s[1] / n:.12g} {s[2]:.12g})" for s in secs) + ")"


def geometry(h_um):
    h = h_um * 1e-6
    w = WIDTH[int(h_um)]
    a1, a2 = GAP / 2, GAP / 2 + w
    Lout = max(250e-6, 8 * h)
    xb = [-a2 - Lout, -a2, -a1, a1, a2, a2 + Lout]
    return h, w, xb


def mesh_case(case, h_um, level):
    m = MESH[level]
    h, w, xb = geometry(h_um)
    h0, r, hmax, hout = m["h0"], m["r"], m["hmax"], m["hout"]
    xs = [one_sided(xb[1] - xb[0], h0, r, hout, True),
          two_sided(xb[2] - xb[1], h0, r, hmax),
          two_sided(xb[3] - xb[2], h0, r, hmax),
          two_sided(xb[4] - xb[3], h0, r, hmax),
          one_sided(xb[5] - xb[4], h0, r, hout, False)]
    zs = one_sided(h, h0, r, hmax, False)
    nz = ncell(zs)
    ncells = sum(ncell(s) for s in xs) * nz
    if case is None:
        return ncells
    verts = []
    for k in (0, 1):
        for zz in (0.0, h):
            for x in xb:
                verts.append((x, zz, k * DZ))
    # vertex index: k*12 + j*6 + i  (j = 0 bottom, 1 top)

    def v(i, j, k):
        return k * 12 + j * 6 + i
    hexes, faces = [], {}
    bottom = ["walls", "elecA", "walls", "elecB", "walls"]
    for i in range(5):
        vv = [v(i, 0, 0), v(i + 1, 0, 0), v(i + 1, 1, 0), v(i, 1, 0),
              v(i, 0, 1), v(i + 1, 0, 1), v(i + 1, 1, 1), v(i, 1, 1)]
        hexes.append(f"    hex ({' '.join(map(str, vv))}) ({ncell(xs[i])} {nz} 1) "
                     f"simpleGrading ({gstr(xs[i])} {gstr(zs)} 1)")
        faces.setdefault(bottom[i], []).append((vv[0], vv[1], vv[5], vv[4]))
        faces.setdefault("walls", []).append((vv[3], vv[7], vv[6], vv[2]))
        faces.setdefault("frontAndBack", []).append((vv[0], vv[3], vv[2], vv[1]))
        faces.setdefault("frontAndBack", []).append((vv[4], vv[5], vv[6], vv[7]))
    faces.setdefault("sides", []).append((v(0, 0, 0), v(0, 0, 1), v(0, 1, 1), v(0, 1, 0)))
    faces["sides"].append((v(5, 0, 0), v(5, 1, 0), v(5, 1, 1), v(5, 0, 1)))
    bnd = []
    for name, fl in faces.items():
        typ = {"frontAndBack": "empty", "sides": "patch"}.get(name, "wall")
        fs = " ".join("(" + " ".join(map(str, f)) + ")" for f in fl)
        bnd.append(f"    {name} {{ type {typ}; faces ( {fs} ); }}")
    write(f"{case}/system/blockMeshDict", hdr("dictionary", "blockMeshDict") +
          "convertToMeters 1;\nvertices\n(\n" +
          "\n".join(f"    ({x:.12e} {y:.12e} {z:.3e})" for x, y, z in verts) +
          "\n);\nblocks\n(\n" + "\n".join(hexes) + "\n);\nedges ();\nboundary\n(\n" +
          "\n".join(bnd) + "\n);\n")
    write(f"{case}/system/controlDict", hdr("dictionary", "controlDict") + """
application electroThermalDEPFoam_v2;
startFrom startTime; startTime 0; stopAt endTime; endTime 60;
deltaT 1; writeControl timeStep; writeInterval 1000000; purgeWrite 0;
writeFormat ascii; writePrecision 12; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false;
""")
    write(f"{case}/constant/physicalProperties", hdr("dictionary", "physicalProperties") +
          "viscosityModel constant;\n" +
          f"nu [0 2 -1 0 0 0 0] {PHYS['mu'] / PHYS['rho']:.10e};\n")
    write(f"{case}/constant/momentumTransport", hdr("dictionary", "momentumTransport") +
          "simulationType laminar;\n")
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
    "(phiE|phiEFinal)" { solver GAMG; smoother DICGaussSeidel; tolerance 1e-13; relTol 0; maxIter 1000; }
    "(p|pFinal)" { solver GAMG; smoother DICGaussSeidel; tolerance 1e-12; relTol 0.05; maxIter 200; }
    "(U|T|UFinal|TFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0.01; maxIter 500; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 1; nCorrectors 1;
    nNonOrthogonalCorrectors 1; pRefCell 0; pRefValue 0;
    residualControl { phiE 1e-11; }
}
relaxationFactors { fields { p 0.3; } equations { U 0.7; T 1; } }
""")
    ph = PHYS
    write(f"{case}/constant/electroThermalProperties",
          hdr("dictionary", "electroThermalProperties") + f"""
rho [1 -3 0 0 0 0 0] {ph['rho']};
cp [0 2 -2 -1 0 0 0] 1e30;
k [1 1 -3 -1 0 0 0] 0.6;
mu0 [1 -1 -1 0 0 0 0] {ph['mu']};
bVisc [0 0 0 -1 0 0 0] 0;
T0 [0 0 0 1 0 0 0] {ph['T0']};
sigma0 [-1 -3 3 0 0 2 0] {ph['sigma']};
alphaSigma [0 0 0 -1 0 0 0] 0;
epsM [-1 -3 4 0 0 2 0] {ph['eps_r'] * ph['eps0']:.10e};
alphaEps [0 0 0 -1 0 0 0] 0;
omega [0 0 -1 0 0 0 0] 0;
propertyModel exponential;
TvalidMin 273.15; TvalidMax 333.15;
""")
    json.dump(dict(h_um=h_um, level=level, mesh=m, w=w, gap=GAP, xb=xb, phys=PHYS,
                   ncells=ncells, nx=[ncell(s) for s in xs], nz=nz,
                   patches=sorted(faces)), open(f"{case}/case_params.json", "w"), indent=1)
    print("cells", ncells)


def fields_case(case):
    info = json.load(open(f"{case}/case_params.json"))
    pats = [p for p in info["patches"] if p != "frontAndBack"]
    Vrms = 0.5 * PHYS["Vpp"] / np.sqrt(2.0)
    DIM = dict(U="[0 1 -1 0 0 0 0]", p="[0 2 -2 0 0 0 0]", T="[0 0 0 1 0 0 0]",
               phiE="[1 2 -3 0 0 -1 0]")

    def fld(name, cls, internal, bc):
        ent = "\n".join(f"    {k} {{ {v} }}" for k, v in bc.items())
        write(f"{case}/0/{name}", hdr(cls, name) + f"dimensions {DIM[name]};\n"
              f"internalField {internal};\nboundaryField\n{{\n{ent}\n"
              "    frontAndBack { type empty; }\n}\n")
    U, p, T, ph = {}, {}, {}, {}
    for k in pats:
        if k == "sides":
            U[k] = "type fixedValue; value uniform (0 0 0);"
            p[k] = "type fixedValue; value uniform 0;"
        else:
            U[k] = "type noSlip;"
            p[k] = "type zeroGradient;"
        T[k] = f"type fixedValue; value uniform {PHYS['T0']};"
        if k == "elecA":
            ph[k] = f"type fixedValue; value uniform {Vrms:.12e};"
        elif k == "elecB":
            ph[k] = f"type fixedValue; value uniform {-Vrms:.12e};"
        else:
            ph[k] = "type zeroGradient;"
    fld("U", "volVectorField", "uniform (0 0 0)", U)
    fld("p", "volScalarField", "uniform 0", p)
    fld("T", "volScalarField", f"uniform {PHYS['T0']}", T)
    fld("phiE", "volScalarField", "uniform 0", ph)


if __name__ == "__main__":
    if sys.argv[1] == "mesh":
        mesh_case(sys.argv[2], float(sys.argv[3]), sys.argv[4])
    elif sys.argv[1] == "count":
        print(sys.argv[2], sys.argv[3], mesh_case(None, float(sys.argv[2]), sys.argv[3]))
    else:
        fields_case(sys.argv[2])
