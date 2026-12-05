// createFields.H -- electroThermalDEPFoam_v2
// All electric quantities (phiE, E, E2, gradE2) are RMS values of the
// time-harmonic field: the phiE boundary values must be RMS potentials
// (amplitude / sqrt(2)).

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

// Property model for sigma(T) and eps(T) (named modelling choice):
//   exponential: s = s0*exp(alpha*(T - T0))   => grad(s)/s = alpha*grad(T)
//   linear:      s = s0*(1 + alpha*(T - T0))  => grad(s)/s = alpha*grad(T)/(1 + alpha*(T - T0))
const word propertyModel
(
    electroThermalProperties.lookupOrDefault<word>("propertyModel", "exponential")
);
if (propertyModel != "exponential" && propertyModel != "linear")
{
    FatalErrorInFunction
        << "propertyModel must be 'exponential' or 'linear', not "
        << propertyModel << exit(FatalError);
}
const bool linearProps = (propertyModel == "linear");

// Validity range of the property models (warning only)
const dimensionedScalar TvalidMin
(
    "TvalidMin", dimTemperature,
    electroThermalProperties.lookupOrDefault<scalar>("TvalidMin", 273.15)
);
const dimensionedScalar TvalidMax
(
    "TvalidMax", dimTemperature,
    electroThermalProperties.lookupOrDefault<scalar>("TvalidMax", 333.15)
);

// Form of the transpose viscous stress term div(nu (grad U)^T)
const word stressTransposeForm
(
    electroThermalProperties.lookupOrDefault<word>("stressTransposeForm", "gradNu")
);
if (stressTransposeForm != "gradNu" && stressTransposeForm != "dev2")
{
    FatalErrorInFunction
        << "stressTransposeForm must be 'gradNu' or 'dev2', not "
        << stressTransposeForm << exit(FatalError);
}
const bool stressTransposeDev2 = (stressTransposeForm == "dev2");

// v3 switches: mechanism decomposition
//   acetForce (default on): time-averaged ACET body force in the momentum equation
//   buoyancy (default off): Boussinesq body force per unit mass -betaT (T - T0) gVec
const Switch acetForce
(
    electroThermalProperties.lookupOrDefault<Switch>("acetForce", true)
);
const Switch buoyancy
(
    electroThermalProperties.lookupOrDefault<Switch>("buoyancy", false)
);
const dimensionedScalar betaT
(
    "betaT", dimensionSet(0, 0, 0, -1, 0, 0, 0),
    electroThermalProperties.lookupOrDefault<scalar>("betaT", 0.0)
);
const dimensionedVector gVec
(
    "gVec", dimAcceleration,
    electroThermalProperties.lookupOrDefault<vector>("gVec", vector(0, -9.81, 0))
);
Info<< "    acetForce = " << acetForce << ", buoyancy = " << buoyancy
    << " (betaT = " << betaT.value() << " 1/K, g = " << gVec.value() << ")" << nl;

Info<< "    stressTransposeForm = " << stressTransposeForm << nl;
Info<< "    propertyModel = " << propertyModel
    << ", validity range " << TvalidMin.value() << " - "
    << TvalidMax.value() << " K" << nl
    << "    phiE boundary values are interpreted as RMS potentials" << nl
    << endl;

Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject("p", runTime.name(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject("U", runTime.name(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

Info<< "Reading field T\n" << endl;
volScalarField T
(
    IOobject("T", runTime.name(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

Info<< "Reading field phiE (RMS electric potential)\n" << endl;
volScalarField phiE
(
    IOobject("phiE", runTime.name(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

#include "createPhi.H"

// sigma(T), eps(T) and the logarithmic gradients grad(s)/s
volScalarField sigma
(
    IOobject("sigma", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    sigma0
);

volScalarField eps
(
    IOobject("eps", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    epsM
);

volScalarField nu
(
    IOobject("nu", runTime.name(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    (mu0/rho)*exp(-bVisc*(T - T0))
);

volVectorField E
(
    IOobject("E", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    -fvc::grad(phiE)
);

volScalarField E2
(
    IOobject("E2", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    magSqr(E)
);

// grad|E_rms|^2, original form: cell-centred gradient of the cell-centred |E|^2
volVectorField gradE2
(
    IOobject("gradE2", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    fvc::grad(E2)
);

// grad|E_rms|^2, alternative form: 2 (grad E) . E  (uses grad E symmetric, curl E = 0)
volVectorField gradE2Alt
(
    IOobject("gradE2Alt", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    2.0*(fvc::grad(E) & E)
);

volVectorField FET
(
    IOobject("FET", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedVector(dimForce/dimVolume, Zero)
);

pressureReference pressureReference(p, pimple.dict());
mesh.schemes().setFluxRequired(p.name());
