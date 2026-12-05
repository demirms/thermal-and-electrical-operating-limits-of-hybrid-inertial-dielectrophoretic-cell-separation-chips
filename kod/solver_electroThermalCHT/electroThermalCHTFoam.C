/*---------------------------------------------------------------------------*\
Application
    electroThermalCHTFoam

Description
    Single-domain conjugate heat transfer (fluid channel + glass substrates)
    with Joule heating for the Seki & Tada (Sensors 2024, 24, 7098) DEP
    device. Variant of electroThermalDEPFoam used for validation case_02b.

    Named modelling choices (as in the reference paper):
      - one-way electro-thermal coupling: sigma_f constant, the RMS field
        magnitude E2 = |E_rms|^2 is computed beforehand (2D Laplace problem in
        the channel cross-section, electroThermalDEPFoam) and read from 0/E2;
      - prescribed fully developed Poiseuille velocity (read from 0/U,
        zero in the glass); the momentum equation is not solved;
      - single mesh, region-wise properties through the indicator field
        0/fluidIndicator (1 in fluid, 0 in glass); interface continuity of
        T and normal heat flux is enforced by the distance-weighted
        harmonic (series-resistance) face conductivity, exact for any
        cell-size ratio at the interface (corrected 2026-12-02);
      - outer faces (patches outerBottom, outerTop; type mixed in 0/T):
        Robin condition -k_g dT/dn = h (T_w - T_amb) with the natural
        convection correlation h = (k_a/L) C Ra^(1/4),
        Ra = g beta |T_w - T_amb| L^3 Pr / nu^2  (Seki Eqs. 6-12), or a
        constant h when hFixed > 0.

    Energy equation:
        rhoCp dT/dt + div(rhoCp_f U T) = div(k grad T) + sigma_f E2 * ind

    Steady runs: ddtSchemes steadyState; the run stops when the initial
    residual of T falls below convergenceTolerance.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvm.H"
#include "fvc.H"
#include "mixedFvPatchFields.H"
#include "harmonic.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    IOdictionary props
    (
        IOobject
        (
            "chtProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const scalar rhoF = props.lookup<scalar>("rhoF");
    const scalar cpF = props.lookup<scalar>("cpF");
    const scalar kF = props.lookup<scalar>("kF");
    const scalar rhoG = props.lookup<scalar>("rhoG");
    const scalar cpG = props.lookup<scalar>("cpG");
    const scalar kG = props.lookup<scalar>("kG");
    const scalar sigmaF = props.lookup<scalar>("sigmaF");
    const scalar Tamb = props.lookup<scalar>("Tamb");
    const scalar kAir = props.lookup<scalar>("kAir");
    const scalar Lchar = props.lookup<scalar>("Lchar");
    const scalar Ctop = props.lookup<scalar>("Ctop");
    const scalar Cbot = props.lookup<scalar>("Cbot");
    const scalar betaAir = props.lookup<scalar>("betaAir");
    const scalar nuAir = props.lookup<scalar>("nuAir");
    const scalar PrAir = props.lookup<scalar>("PrAir");
    const scalar gAcc = props.lookup<scalar>("g");
    const scalar hFixed = props.lookup<scalar>("hFixed");
    // optional face-specific constant h (heat-path model)
    const scalar hFixedBot = props.lookupOrDefault<scalar>("hFixedBot", hFixed);
    const scalar hFixedTop = props.lookupOrDefault<scalar>("hFixedTop", hFixed);
    const scalar hRelax = props.lookup<scalar>("hRelax");
    const scalar convTol = props.lookup<scalar>("convergenceTolerance");

    volScalarField T
    (
        IOobject("T", runTime.name(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );
    volVectorField U
    (
        IOobject("U", runTime.name(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );
    volScalarField E2
    (
        IOobject("E2", runTime.name(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );
    volScalarField ind
    (
        IOobject("fluidIndicator", runTime.name(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );

    const dimensionSet dimK(1, 1, -3, -1, 0, 0, 0);
    const dimensionSet dimRhoCp(1, -1, -2, -1, 0, 0, 0);

    volScalarField kappa
    (
        IOobject("kappa", runTime.name(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        dimensionedScalar(dimK, kG) + dimensionedScalar(dimK, kF - kG)*ind
    );
    volScalarField rhoCp
    (
        IOobject("rhoCp", runTime.name(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        dimensionedScalar(dimRhoCp, rhoG*cpG)
      + dimensionedScalar(dimRhoCp, rhoF*cpF - rhoG*cpG)*ind
    );

    // Face conductivity = exact series (distance-weighted harmonic) value.
    //
    // Previous version (until 2026-12-02):
    //     scalar(1)/fvc::interpolate(scalar(1)/kappa)
    // With the linear scheme the owner weight is w = |fN|/|PN|, which gives
    // 1/kf = (|fN|/k_P + |Pf|/k_N)/|PN|: the distances are swapped, and the
    // value is the series resistance only when |Pf| = |fN| (equal cells at
    // the interface).
    //
    // Correct series resistance of the two half-cells P-f and f-N:
    //     1/kf = (|Pf|/k_P + |fN|/k_N)/|PN| = (1 - w)/k_P + w/k_N,
    // with w = mesh.weights() (owner weight of linear interpolation).
    // On boundary faces the boundary value of kappa is used (as before).
    surfaceScalarField kappaf
    (
        "kappaf",
        fvc::interpolate(kappa)   // sizes and boundary layout; overwritten
    );
    {
        const surfaceScalarField& w = mesh.weights();
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        forAll(own, facei)
        {
            const scalar wP = w[facei];
            kappaf[facei] =
                1.0/((1.0 - wP)/kappa[own[facei]] + wP/kappa[nei[facei]]);
        }
        forAll(kappaf.boundaryField(), patchi)
        {
            kappaf.boundaryFieldRef()[patchi] = kappa.boundaryField()[patchi];
        }

        // Cross-check against OpenFOAM's 'harmonic' scheme
        // (1/reverseLinear(1/kappa)) and the old linear form
        const surfaceScalarField kfHarm(harmonic(mesh).interpolate(kappa));
        const surfaceScalarField kfOld(scalar(1)/fvc::interpolate(scalar(1)/kappa));
        Info<< "kappaf: min = " << gMin(kappaf.primitiveField())
            << "  max = " << gMax(kappaf.primitiveField()) << nl
            << "  max |kappaf - harmonic|/kappaf = "
            << gMax(mag(kappaf.primitiveField() - kfHarm.primitiveField())
                   /kappaf.primitiveField()) << nl
            << "  max |kappaf - old linear form|/kappaf = "
            << gMax(mag(kappaf.primitiveField() - kfOld.primitiveField())
                   /kappaf.primitiveField()) << nl << endl;
    }

    // Heat-capacity flux of the prescribed velocity [W/K]
    surfaceScalarField phiH
    (
        "phiH",
        dimensionedScalar(dimRhoCp, rhoF*cpF)*fvc::flux(U)
    );

    volScalarField qJoule
    (
        IOobject("qJoule", runTime.name(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        dimensionedScalar(dimensionSet(-1, -3, 3, 0, 0, 2, 0), sigmaF)*E2*ind
    );

    // Write cell centres once for post-processing
    volVectorField Cc
    (
        IOobject("Cc", runTime.name(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh.C()
    );
    Cc.write();

    const label patchBot = mesh.boundary().findIndex("outerBottom");
    const label patchTop = mesh.boundary().findIndex("outerTop");
    const label patchIn = mesh.boundary().findIndex("inlet");
    const label patchOut = mesh.boundary().findIndex("outlet");

    scalarField hBot(mesh.boundary()[patchBot].size(), 0.0);
    scalarField hTop(mesh.boundary()[patchTop].size(), 0.0);

    const scalar Pjoule = gSum(qJoule.primitiveField()*mesh.V());
    Info<< "Total Joule power in domain [W] = " << Pjoule << nl << endl;

    bool converged = false;

    while (runTime.loop())
    {
        // Update the natural-convection Robin coefficients
        forAll(T.boundaryField(), patchi)
        {
            if (patchi != patchBot && patchi != patchTop) continue;

            mixedFvPatchScalarField& Tp =
                refCast<mixedFvPatchScalarField>(T.boundaryFieldRef()[patchi]);
            const scalarField& dC = mesh.boundary()[patchi].deltaCoeffs();
            scalarField& hp = (patchi == patchBot) ? hBot : hTop;
            const scalar Ccoef = (patchi == patchBot) ? Cbot : Ctop;

            const scalarField Tw(Tp);
            forAll(hp, facei)
            {
                const scalar hFix = (patchi == patchBot) ? hFixedBot : hFixedTop;
                scalar hNew = hFix;
                if (hFix <= 0)
                {
                    const scalar Ra =
                        gAcc*betaAir*mag(Tw[facei] - Tamb)*pow3(Lchar)
                       *PrAir/sqr(nuAir);
                    hNew = kAir/Lchar*Ccoef*Foam::pow(max(Ra, small), scalar(0.25));
                }
                hp[facei] = hRelax*hNew + (1 - hRelax)*hp[facei];
            }
            Tp.refValue() = Tamb;
            Tp.refGrad() = 0.0;
            Tp.valueFraction() = hp/(hp + kG*dC);
        }

        fvScalarMatrix TEqn
        (
            fvm::ddt(rhoCp, T)
          + fvm::div(phiH, T)
          - fvm::laplacian(kappaf, T)
         ==
            qJoule
        );

        const scalar initRes = TEqn.solve().initialResidual();

        // Diagnostics: energy balance [W]
        const scalar Qout = gSum(phiH.boundaryField()[patchOut]*(T.boundaryField()[patchOut] - Tamb));
        const scalar Qin = gSum(phiH.boundaryField()[patchIn]*(T.boundaryField()[patchIn] - Tamb));
        const scalar QcondIn = -gSum
        (
            kappaf.boundaryField()[patchIn]*T.boundaryField()[patchIn].snGrad()
           *mesh.magSf().boundaryField()[patchIn]
        );
        const scalar QlossBot = gSum
        (
            hBot*(T.boundaryField()[patchBot] - Tamb)*mesh.magSf().boundaryField()[patchBot]
        );
        const scalar QlossTop = gSum
        (
            hTop*(T.boundaryField()[patchTop] - Tamb)*mesh.magSf().boundaryField()[patchTop]
        );

        Info<< "Iter " << runTime.userTimeName()
            << "  res(T) = " << initRes
            << "  Tmax = " << max(T).value()
            << "  hBot(mean) = " << gAverage(hBot)
            << "  hTop(mean) = " << gAverage(hTop) << nl
            << "  balance [W]: Joule = " << Pjoule
            << "  advected out-in = " << Qout - Qin
            << "  conducted out at inlet = " << QcondIn
            << "  loss bottom = " << QlossBot
            << "  loss top = " << QlossTop
            << "  residual = "
            << Pjoule - (Qout - Qin) - QcondIn - QlossBot - QlossTop
            << nl << endl;

        if (initRes < convTol && runTime.timeIndex() > 5)
        {
            converged = true;
            T.write();
            qJoule.write();
            Info<< "Converged: initial residual " << initRes << " < "
                << convTol << nl << endl;
            break;
        }

        runTime.write();
    }

    if (!converged)
    {
        T.write();
        qJoule.write();
    }

    Info<< "End\n" << endl;
    return 0;
}
