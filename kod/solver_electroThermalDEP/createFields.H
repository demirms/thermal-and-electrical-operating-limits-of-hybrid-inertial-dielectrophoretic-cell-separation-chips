Info<< "Reading transport and electro-thermal properties\n" << endl;

IOdictionary electroThermalProperties
(
    IOobject
    (
        "electroThermalProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

const dimensionedScalar rho("rho", dimDensity, electroThermalProperties);
const dimensionedScalar cp("cp", dimensionSet(0, 2, -2, -1, 0, 0, 0), electroThermalProperties);
const dimensionedScalar kTherm("k", dimensionSet(1, 1, -3, -1, 0, 0, 0), electroThermalProperties);
const dimensionedScalar mu0("mu0", dimDynamicViscosity, electroThermalProperties);
const dimensionedScalar bVisc("bVisc", dimensionSet(0, 0, 0, -1, 0, 0, 0), electroThermalProperties);
const dimensionedScalar T0("T0", dimTemperature, electroThermalProperties);
const dimensionedScalar sigma0("sigma0", dimensionSet(-1, -3, 3, 0, 0, 2, 0), electroThermalProperties);
const dimensionedScalar alphaSigma("alphaSigma", dimensionSet(0, 0, 0, -1, 0, 0, 0), electroThermalProperties);
const dimensionedScalar epsM("epsM", dimensionSet(-1, -3, 4, 0, 0, 2, 0), electroThermalProperties);
const dimensionedScalar alphaEps("alphaEps", dimensionSet(0, 0, 0, -1, 0, 0, 0), electroThermalProperties);
const dimensionedScalar omega("omega", dimensionSet(0, 0, -1, 0, 0, 0, 0), electroThermalProperties);

Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field T\n" << endl;
volScalarField T
(
    IOobject
    (
        "T",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field phi (RMS electric potential)\n" << endl;
volScalarField phiE
(
    IOobject
    (
        "phiE",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"

volScalarField sigma
(
    IOobject
    (
        "sigma",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    sigma0*(scalar(1) + alphaSigma*(T - T0))
);

volScalarField nu
(
    IOobject
    (
        "nu",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    (mu0/rho)*exp(-bVisc*(T - T0))
);

volVectorField E
(
    IOobject
    (
        "E",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    -fvc::grad(phiE)
);

volScalarField E2
(
    IOobject
    (
        "E2",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    magSqr(E)
);

volVectorField gradE2
(
    IOobject
    (
        "gradE2",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    fvc::grad(E2)
);

volVectorField FET
(
    IOobject
    (
        "FET",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector(dimForce/dimVolume, Zero)
);

pressureReference pressureReference(p, pimple.dict());
mesh.schemes().setFluxRequired(p.name());
