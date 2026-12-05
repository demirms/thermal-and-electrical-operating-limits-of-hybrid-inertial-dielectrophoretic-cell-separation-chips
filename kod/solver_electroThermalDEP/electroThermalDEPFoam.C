/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
Application
    electroThermalDEPFoam

Description
    Transient/steady laminar incompressible electro-thermal-fluidic solver
    for microfluidic dielectrophoresis (DEP) with Joule heating and AC
    electrothermal (ACET) body force. Outputs E, E2, and gradE2 for DEP
    particle trajectory integration.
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

    Info<< "\nStarting electro-thermal-DEP loop\n" << endl;

    while (pimple.run(runTime))
    {
        runTime++;

        Info<< "Time = " << runTime.userTimeName() << nl << endl;

        while (pimple.loop())
        {
            // 1. Update temperature-dependent electrical conductivity & viscosity
            sigma = sigma0*(scalar(1) + alphaSigma*(T - T0));
            nu = (mu0/rho)*exp(-bVisc*(T - T0));

            // 2. Solve RMS electric potential: div(sigma(T) * grad(phiE)) = 0
            fvScalarMatrix phiEEqn
            (
                fvm::laplacian(sigma, phiE)
            );
            phiEEqn.solve();

            E = -fvc::grad(phiE);
            E2 = magSqr(E);
            gradE2 = fvc::grad(E2);

            // 3. Compute time-averaged AC electrothermal body force (FET)
            volScalarField tau = epsM/sigma;
            volScalarField omegaTau2 = sqr(omega*tau);
            volVectorField gradT = fvc::grad(T);
            FET = epsM*
            (
                ((alphaEps - alphaSigma)/(scalar(1) + omegaTau2))*(gradT & E)*E
              - scalar(0.5)*alphaEps*E2*gradT
            );

            // 4. Solve Momentum (Navier-Stokes + ACET force)
            fvVectorMatrix UEqn
            (
                fvm::ddt(U)
              + fvm::div(phi, U)
              - fvm::laplacian(nu, U)
             ==
                FET/rho
            );

            UEqn.relax();

            if (pimple.momentumPredictor())
            {
                solve(UEqn == -fvc::grad(p));
            }

            // PISO pressure-velocity coupling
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

                while (pimple.correctNonOrthogonal())
                {
                    fvScalarMatrix pEqn
                    (
                        fvm::laplacian(rAU, p) == fvc::div(phiHbyA)
                    );

                    pEqn.setReference(pressureReference.refCell(), pressureReference.refValue());
                    pEqn.solve();

                    if (pimple.finalNonOrthogonalIter())
                    {
                        phi = phiHbyA - pEqn.flux();
                    }
                }

                #include "continuityErrs.H"

                U = HbyA - rAU*fvc::grad(p);
                U.correctBoundaryConditions();
            }

            // 5. Solve Energy equation with Joule heating: sigma * |E_rms|^2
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

        runTime.write();

        Info<< "T min/max = " << min(T).value() << " / " << max(T).value()
            << " K | |E| max = " << max(mag(E)).value() << " V/m" << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}
