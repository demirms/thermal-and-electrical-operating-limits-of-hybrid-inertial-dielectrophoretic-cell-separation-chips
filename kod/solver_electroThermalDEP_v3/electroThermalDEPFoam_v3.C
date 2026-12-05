/*---------------------------------------------------------------------------*\
Application
    electroThermalDEPFoam_v3

Description
    Laminar incompressible electro-thermal-flow solver for microfluidic
    dielectrophoresis with Joule heating and the time-averaged AC
    electrothermal (ACET) body force (OpenFOAM 14).

    Version 3 (2026-12-03): version 2 plus two switches for the mechanism
    decomposition: acetForce (default on) removes the ACET
    body force when off; buoyancy (default off) adds the Boussinesq body force
    per unit mass -betaT (T - T0) gVec. With the defaults the equations are
    those of version 2 (regression test G1).

    Version 2 of electroThermalDEPFoam (the original is kept unchanged).
    Changes with respect to version 1:
      1. Momentum: variable-viscosity stress div(nu*(grad U + grad U^T)):
         the explicit transpose part div(nu (grad U)^T) is added, either as
         (grad U).grad(nu) (stressTransposeForm gradNu, default; exact for
         div U = 0) or as fvc::div(nu*dev2(T(grad U))) (dev2).
      2. Property model for sigma(T), eps(T) selectable (propertyModel
         exponential | linear); the ACET force uses grad(sigma)/sigma and
         grad(eps)/eps consistent with the selected model, eps(T) and
         tau = eps/sigma are computed from the fields.
      3. Coupling: phiE, U-p and T are solved inside the PIMPLE outer loop;
         convergence of the coupled loop is controlled with
         PIMPLE.outerCorrectorResidualControl (transient) and
         PIMPLE.residualControl (steady / pseudo-transient end criterion);
         p.relax() added so that steady runs (ddtSchemes steadyState,
         relaxationFactors U, p) work as SIMPLE.
      4. Warning when T leaves the validity range of the property models
         (TvalidMin, TvalidMax); fatal error if a linear property becomes
         non-positive.
      5. Second form of grad|E|^2: gradE2Alt = 2 (grad E).E (written next to
         the original gradE2 = grad(|E|^2)).
      (also) constrainPressure is called, so fixedFluxPressure can be used
         on walls where the body force does not vanish.
      6. Electric problem: div(sigma grad phiE) = 0, i.e. conduction-
         dominated quasi-electrostatics (omega*tau << 1 for the potential);
         the force keeps the full 1/(1 + (omega tau)^2) factor.

    Electric quantities are RMS values: phiE boundary values must be RMS
    potentials. Time-averaged ACET force (RMS field E):
        F = - eps [(grad sigma/sigma - grad eps/eps).E] E / (1 + (omega tau)^2)
            - 0.5 |E|^2 grad eps
    Joule heating: sigma |E|^2.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvm.H"
#include "fvc.H"
#include "pimpleControl.H"
#include "pressureReference.H"
#include "findRefCell.H"
#include "constrainPressure.H"
#include "constrainHbyA.H"
#include "adjustPhi.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    pimpleControl pimple(mesh);

    #include "createFields.H"
    #include "initContinuityErrs.H"

    Info<< "\nStarting electro-thermal-DEP loop (v3)\n" << endl;

    while (pimple.run(runTime))
    {
        runTime++;

        Info<< "Time = " << runTime.userTimeName() << nl << endl;

        while (pimple.loop())
        {
            // 1. Temperature-dependent properties from the current T
            const volScalarField dT("dT", T - T0);
            const volVectorField gradT("gradT", fvc::grad(T));

            volVectorField gradLnSigma("gradLnSigma", alphaSigma*gradT);
            volVectorField gradLnEps("gradLnEps", alphaEps*gradT);

            if (linearProps)
            {
                const volScalarField fS(scalar(1) + alphaSigma*dT);
                const volScalarField fE(scalar(1) + alphaEps*dT);
                if (min(fS).value() <= 0 || min(fE).value() <= 0)
                {
                    FatalErrorInFunction
                        << "Linear sigma(T) or eps(T) became non-positive: "
                        << "T is outside the range of the linear model"
                        << exit(FatalError);
                }
                sigma = sigma0*fS;
                eps = epsM*fE;
                gradLnSigma = alphaSigma*gradT/fS;
                gradLnEps = alphaEps*gradT/fE;
            }
            else
            {
                sigma = sigma0*exp(alphaSigma*dT);
                eps = epsM*exp(alphaEps*dT);
            }

            nu = (mu0/rho)*exp(-bVisc*dT);

            // 2. RMS electric potential: div(sigma(T) grad phiE) = 0
            fvScalarMatrix phiEEqn
            (
                fvm::laplacian(sigma, phiE)
            );
            phiEEqn.solve();

            E = -fvc::grad(phiE);
            E2 = magSqr(E);
            gradE2 = fvc::grad(E2);
            gradE2Alt = 2.0*(fvc::grad(E) & E);

            // 3. Time-averaged ACET body force (RMS field)
            const volScalarField omegaTau2(sqr(omega*eps/sigma));
            FET =
              - eps*((gradLnSigma - gradLnEps) & E)*E/(scalar(1) + omegaTau2)
              - scalar(0.5)*E2*eps*gradLnEps;
            if (!acetForce)
            {
                FET = dimensionedVector(FET.dimensions(), Zero);
            }

            // Boussinesq body force per unit mass (zero unless buoyancy on)
            volVectorField fBuoy("fBuoy", -betaT*(T - T0)*gVec);
            if (!buoyancy)
            {
                fBuoy = dimensionedVector(fBuoy.dimensions(), Zero);
            }

            // 4. Momentum with variable-viscosity stress and ACET force
            // Transpose part of the viscous stress, div(nu (grad U)^T):
            //   gradNu: (grad U).grad(nu)  -- exact for div U = 0, vanishes
            //           identically for uniform nu (default)
            //   dev2:   div(nu dev2((grad U)^T)) -- generic OpenFOAM form
            const volTensorField gradU(fvc::grad(U));
            const volVectorField divNuGradUT
            (
                "divNuGradUT",
                stressTransposeDev2
              ? fvc::div(nu*dev2(Foam::T(gradU)))()
              : (gradU & fvc::grad(nu))()
            );

            fvVectorMatrix UEqn
            (
                fvm::ddt(U)
              + fvm::div(phi, U)
              - fvm::laplacian(nu, U)
              - divNuGradUT
             ==
                FET/rho + fBuoy
            );

            UEqn.relax();

            if (pimple.momentumPredictor())
            {
                solve(UEqn == -fvc::grad(p));
            }

            while (pimple.correct())
            {
                volScalarField rAU(1.0/UEqn.A());
                volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p));
                surfaceScalarField phiHbyA
                (
                    "phiHbyA",
                    fvc::flux(HbyA)
                  + fvc::interpolate(rAU)*fvc::ddtCorr(U, phi)
                );

                adjustPhi(phiHbyA, U, p);

                // Update fixedFluxPressure patches (wall-normal pressure
                // gradient balancing the body force at no-slip walls)
                constrainPressure(p, U, phiHbyA, rAU);

                while (pimple.correctNonOrthogonal())
                {
                    fvScalarMatrix pEqn
                    (
                        fvm::laplacian(rAU, p) == fvc::div(phiHbyA)
                    );

                    pEqn.setReference
                    (
                        pressureReference.refCell(),
                        pressureReference.refValue()
                    );
                    pEqn.solve();

                    if (pimple.finalNonOrthogonalIter())
                    {
                        phi = phiHbyA - pEqn.flux();
                    }
                }

                #include "continuityErrs.H"

                // Explicit pressure relaxation (no-op unless a p relaxation
                // factor is given; used for steady SIMPLE-type runs)
                p.relax();

                U = HbyA - rAU*fvc::grad(p);
                U.correctBoundaryConditions();
            }

            // 5. Energy with Joule heating sigma(T) |E_rms|^2
            fvScalarMatrix TEqn
            (
                fvm::ddt(T)
              + fvm::div(phi, T)
              - fvm::laplacian(kTherm/(rho*cp), T)
             ==
                (sigma*E2)/(rho*cp)
            );
            TEqn.relax();
            TEqn.solve();
        }

        // Validity range of the property models
        const scalar Tmax = gMax(T.primitiveField());
        const scalar Tmin = gMin(T.primitiveField());
        if (Tmax > TvalidMax.value() || Tmin < TvalidMin.value())
        {
            WarningInFunction
                << "T = [" << Tmin << ", " << Tmax << "] K leaves the "
                << "validity range [" << TvalidMin.value() << ", "
                << TvalidMax.value() << "] K of the property models"
                << endl;
        }

        runTime.write();

        Info<< "T min/max = " << Tmin << " / " << Tmax
            << " K | |E| max = " << max(mag(E)).value() << " V/m"
            << " | |U| max = " << max(mag(U)).value() << " m/s" << nl
            << "ExecutionTime = " << runTime.elapsedCpuTime() << " s" << nl
            << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}
