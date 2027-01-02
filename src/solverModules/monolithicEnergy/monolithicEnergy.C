/*---------------------------------------------------------------------------*\
  Kabuto CFD modules for OpenFOAM-14
  Copyright (C) 2026-2027 Kabuto CFD
-------------------------------------------------------------------------------
License
    This file is part of kabuto-foam-modules, add-on libraries for OpenFOAM.

    It is free software: you can redistribute it and/or modify it under the
    terms of the GNU General Public License as published by the Free Software
    Foundation, either version 3 of the License, or (at your option) any later
    version.

    It is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
    details.

    You should have received a copy of the GNU General Public License along
    with it.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "monolithicEnergy.H"
#include "fvmDdt.H"
#include "fvmDiv.H"
#include "fvmLaplacian.H"
#include "fvmSup.H"
#include "fvcDiv.H"
#include "fvcGrad.H"
#include "surfaceInterpolate.H"
#include "fvModels.H"
#include "fvConstraints.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(monolithicEnergy, 0);
    addToRunTimeSelectionTable(solver, monolithicEnergy, fvMesh);
}
}

namespace
{

// Read either orthotropic Kappa (kx ky kz) or isotropic kappa k from a dict
Foam::vector readKappaVector
(
    const Foam::dictionary& dict,
    const Foam::vector& fallback,
    bool& isAniso
)
{
    if (dict.found("Kappa"))
    {
        const Foam::vector kv(dict.lookup<Foam::vector>("Kappa"));
        const Foam::scalar scale =
            Foam::max(Foam::mag(kv.x()), Foam::scalar(1));
        if
        (
            Foam::mag(kv.x() - kv.y()) > 1e-12*scale
         || Foam::mag(kv.x() - kv.z()) > 1e-12*scale
        )
        {
            isAniso = true;
        }
        return kv;
    }
    if (dict.found("kappa"))
    {
        const Foam::scalar k(dict.lookup<Foam::scalar>("kappa"));
        return Foam::vector(k, k, k);
    }
    return fallback;
}

} // End anonymous namespace


// * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

bool Foam::solvers::monolithicEnergy::dependenciesModified() const
{
    return runTime.controlDict().modified();
}


bool Foam::solvers::monolithicEnergy::read()
{
    solver::read();
    maxDeltaT_ =
        runTime.controlDict().found("maxDeltaT")
      ? runTime.controlDict().lookup<scalar>("maxDeltaT", runTime.userUnits())
      : vGreat;
    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::monolithicEnergy::monolithicEnergy(fvMesh& mesh)
:
    solver(mesh),
    maxDeltaT_(vGreat),

    solidProperties_
    (
        IOobject
        (
            "solidProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),

    fluidRegionName_
    (
        solidProperties_.lookupOrDefault<word>("fluidRegion", "fluid")
    ),
    interfacePatchName_
    (
        solidProperties_.lookupOrDefault<word>
        (
            "interfacePatch",
            "fluid_to_solid"
        )
    ),
    includeKineticEnergy_
    (
        solidProperties_.lookupOrDefault<bool>("includeKineticEnergy", true)
    ),
    includeBuoyancyWork_
    (
        solidProperties_.lookupOrDefault<bool>("includeBuoyancyWork", true)
    ),
    interfaceNonOrthoMask_
    (
        solidProperties_.lookupOrDefault<bool>("interfaceNonOrthoMask", true)
    ),
    kappaJumpMaskRatio_
    (
        solidProperties_.lookupOrDefault<scalar>("kappaJumpMaskRatio", 10)
    ),
    nonOrthoLimit_
    (
        solidProperties_.lookupOrDefault<scalar>("nonOrthoLimit", 0.5)
    ),
    qrName_
    (
        solidProperties_.lookupOrDefault<word>("qrName", "qr")
    ),
    qrRelax_
    (
        solidProperties_.lookupOrDefault<scalar>("qrRelax", 1)
    ),
    radLinearizationEmissivity_
    (
        solidProperties_.lookupOrDefault<scalar>
        (
            "radLinearizationEmissivity",
            0.5
        )
    ),

    T_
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
    ),

    U_
    (
        IOobject
        (
            "U",
            runTime.name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedVector(dimVelocity, Zero)
    ),

    kappaEff_
    (
        IOobject
        (
            "kappaEff",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/(dimLength*dimTemperature), 0.026)
    ),

    rhoC_
    (
        IOobject
        (
            "rhoC",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimEnergy/(dimVolume*dimTemperature), 1200)
    ),

    qVol_
    (
        IOobject
        (
            "qVol",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0)
    ),

    Sfluid_
    (
        IOobject
        (
            "Sfluid",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0)
    ),

    qr_
    (
        IOobject
        (
            qrName_,
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimArea, 0)
    ),

    radSu_
    (
        IOobject
        (
            "radSu",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0)
    ),

    radSp_
    (
        IOobject
        (
            "radSp",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/(dimVolume*dimTemperature), 0)
    ),

    shellSu_
    (
        IOobject
        (
            "shellSu",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0)
    ),

    shellSp_
    (
        IOobject
        (
            "shellSp",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/(dimVolume*dimTemperature), 0)
    ),

    phi_
    (
        IOobject
        (
            "phi",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimMass/dimTime, 0)
    ),

    phiCp_
    (
        IOobject
        (
            "phiCp",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimTemperature, 0)
    ),

    kappaFace_
    (
        IOobject
        (
            "kappaFace",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/(dimLength*dimTemperature), 0.026)
    ),

    ttmAdapter_
    (
        new monolithicThermophysicalTransport(mesh, T_, kappaEff_)
    ),
    radiationPtr_(nullptr),
    radiationChecked_(false),
    radiationActive_(false),
    rhoCInitialised_(false),

    isSolid_(mesh.nCells(), false),
    kappaSolidVec_(mesh.nCells(), vector(10, 10, 10)),
    rhoCSolid_(mesh.nCells(), 2e6),
    solidZoneTag_(mesh.nCells(), -1),
    hasAnisoSolid_(false),
    addressingReady_(false),
    fluidInterfacePatchID_(-1)
{
    const bool hasShells =
        solidProperties_.found("shells")
     && !solidProperties_.subDict("shells").empty();
    const wordList solidZones
    (
        solidProperties_.lookupOrDefault<wordList>("solidZones", wordList())
    );
    if (solidZones.empty() && !hasShells)
    {
        FatalIOErrorInFunction(solidProperties_)
            << "solidProperties must specify at least one solidZone or "
            << "one shell entry." << exit(FatalIOError);
    }

    scalar defRho = 2000;
    scalar defCv = 1000;
    vector defKappaVec(10, 10, 10);
    if (solidProperties_.found("default"))
    {
        const dictionary& defDict = solidProperties_.subDict("default");
        defRho = defDict.lookupOrDefault<scalar>("rho", 2000);
        defCv = defDict.lookupOrDefault<scalar>("Cv", 1000);
        if (!defDict.found("kappa") && !defDict.found("Kappa"))
        {
            FatalIOErrorInFunction(defDict)
                << "solidProperties::default must specify either 'kappa' or "
                << "'Kappa'." << exit(FatalIOError);
        }
        defKappaVec =
            readKappaVector(defDict, vector(10, 10, 10), hasAnisoSolid_);
    }
    else if (!solidZones.empty())
    {
        FatalIOErrorInFunction(solidProperties_)
            << "solidProperties::default is required when solidZones is "
            << "non-empty." << exit(FatalIOError);
    }

    kappaSolidVec_ = defKappaVec;
    rhoCSolid_ = defRho*defCv;

    DynamicList<word> tagNames;
    forAll(solidZones, zi)
    {
        const word& zName = solidZones[zi];
        const label tag = getOrAddZoneTag(tagNames, zName);
        const label zoneID = mesh.cellZones().findIndex(zName);
        if (zoneID != -1)
        {
            const labelList& cells = mesh.cellZones()[zoneID];
            forAll(cells, i)
            {
                isSolid_[cells[i]] = true;
                solidZoneTag_[cells[i]] = tag;
            }
        }
    }

    const scalarField& V = mesh.V().primitiveField();
    DynamicList<ZoneHeatSource*> srcList;

    if (solidProperties_.found("zones"))
    {
        const dictionary& zonesDict = solidProperties_.subDict("zones");
        forAllConstIter(dictionary, zonesDict, iter)
        {
            const word& zName = iter().keyword();
            const dictionary& zDict = iter().dict();
            const label tag = getOrAddZoneTag(tagNames, zName);
            const label zoneID = mesh.cellZones().findIndex(zName);
            const vector zKappaVec =
                readKappaVector(zDict, defKappaVec, hasAnisoSolid_);
            const scalar zRho = zDict.lookupOrDefault<scalar>("rho", defRho);
            const scalar zCv = zDict.lookupOrDefault<scalar>("Cv", defCv);

            scalar Vtot = 0;
            if (zoneID != -1)
            {
                const labelList& cells = mesh.cellZones()[zoneID];
                forAll(cells, i)
                {
                    const label c = cells[i];
                    isSolid_[c] = true;
                    solidZoneTag_[c] = tag;
                    kappaSolidVec_[c] = zKappaVec;
                    rhoCSolid_[c] = zRho*zCv;
                    Vtot += V[c];
                }
            }
            reduce(Vtot, sumOp<scalar>());

            if (zDict.found("Q"))
            {
                ZoneHeatSource* src = new ZoneHeatSource();
                src->zoneID = zoneID;
                src->Vtot = Vtot;
                src->isTotalPower = true;
                src->func =
                    Function1<scalar>::New
                    (
                        "Q",
                        runTime.userUnits(),
                        dimPower,
                        zDict
                    );
                const scalar Q0 = src->func->value(runTime.value());
                const scalar q0 = Q0/max(Vtot, vSmall);
                srcList.append(src);

                Info<< typeName << ": zone '" << zName
                    << "' Kappa=" << zKappaVec << " W/mK, Q(t0)=" << Q0
                    << " W (V=" << Vtot << " m^3, q=" << q0
                    << " W/m^3)" << endl;
            }
            else if (zDict.found("q"))
            {
                ZoneHeatSource* src = new ZoneHeatSource();
                src->zoneID = zoneID;
                src->Vtot = Vtot;
                src->isTotalPower = false;
                src->func =
                    Function1<scalar>::New
                    (
                        "q",
                        runTime.userUnits(),
                        dimPower/dimVolume,
                        zDict
                    );
                const scalar q0 = src->func->value(runTime.value());
                srcList.append(src);

                Info<< typeName << ": zone '" << zName
                    << "' Kappa=" << zKappaVec << " W/mK, q(t0)=" << q0
                    << " W/m^3" << endl;
            }
            else
            {
                Info<< typeName << ": zone '" << zName
                    << "' Kappa=" << zKappaVec << " W/mK" << endl;
            }
        }
    }
    solidZoneNames_.transfer(tagNames);

    heatSources_.setSize(srcList.size());
    forAll(srcList, i)
    {
        heatSources_.set(i, srcList[i]);
    }
    updateHeatSources();

    scalarField& kCell = kappaEff_.primitiveFieldRef();
    scalarField& rcCell = rhoC_.primitiveFieldRef();
    forAll(isSolid_, c)
    {
        if (isSolid_[c])
        {
            const vector& kv = kappaSolidVec_[c];
            kCell[c] = (kv.x() + kv.y() + kv.z())/3;
            rcCell[c] = rhoCSolid_[c];
        }
    }

    if (solidProperties_.found("shells"))
    {
        const dictionary& shellsDict = solidProperties_.subDict("shells");
        DynamicList<monolithicShellRegion*> sList;
        forAllConstIter(dictionary, shellsDict, iter)
        {
            const word& sName = iter().keyword();
            const dictionary& sDict = iter().dict();
            sList.append(new monolithicShellRegion(mesh, sName, sDict, T_));
        }
        shells_.setSize(sList.size());
        forAll(sList, i)
        {
            shells_.set(i, sList[i]);
        }
    }

    read();

    if (runTime.foundObject<fvMesh>(fluidRegionName_))
    {
        initRadiation();
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::monolithicEnergy::~monolithicEnergy()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::solvers::monolithicEnergy::maxDeltaT() const
{
    return min(fvModels().maxDeltaT(), maxDeltaT_);
}


void Foam::solvers::monolithicEnergy::preSolve()
{
    fvModels().preUpdateMesh();
    mesh_.update();
}


void Foam::solvers::monolithicEnergy::moveMesh()
{}


void Foam::solvers::monolithicEnergy::motionCorrector()
{}


void Foam::solvers::monolithicEnergy::prePredictor()
{}


void Foam::solvers::monolithicEnergy::momentumTransportPredictor()
{}


void Foam::solvers::monolithicEnergy::thermophysicalTransportPredictor()
{}


void Foam::solvers::monolithicEnergy::momentumPredictor()
{}


void Foam::solvers::monolithicEnergy::updateHeatSources()
{
    scalarField& qCells = qVol_.primitiveFieldRef();
    qCells = 0;

    const scalar t = runTime.value();
    forAll(heatSources_, i)
    {
        const ZoneHeatSource& src = heatSources_[i];
        if (src.zoneID == -1)
        {
            continue;
        }
        const scalar val = src.func->value(t);
        const scalar qDensity =
            src.isTotalPower ? val/max(src.Vtot, vSmall) : val;
        const labelList& cells = mesh.cellZones()[src.zoneID];
        forAll(cells, ci)
        {
            qCells[cells[ci]] += qDensity;
        }
    }
}


void Foam::solvers::monolithicEnergy::thermophysicalPredictor()
{
    initAddressing();
    updateHeatSources();
    updateCoefficients();
    updateRadiation();

    T_.storePrevIter();

    while (pimple.correctNonOrthogonal())
    {
        const tmp<volVectorField> tGradT = computeInterfaceAwareGradT();
        const tmp<surfaceVectorField> tGradTf = fvc::interpolate(tGradT());
        const surfaceVectorField& gradTf = tGradTf();

        tmp<surfaceScalarField> tNonOrthoFlux
        (
            kappaFace_*mesh.magSf()
           *(mesh.nonOrthCorrectionVectors() & gradTf)
        );
        surfaceScalarField& nonOrthoFlux = tNonOrthoFlux.ref();

        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalarField& TInt = T_.primitiveField();
        const scalarField& kFace = kappaFace_.primitiveField();
        const scalarField& magSf = mesh.magSf().primitiveField();
        const scalarField& nonOrthDelta =
            mesh.nonOrthDeltaCoeffs().primitiveField();

        scalarField& nofInt = nonOrthoFlux.primitiveFieldRef();
        forAll(nonOrthoMask_, fi)
        {
            if (nonOrthoMask_[fi])
            {
                nofInt[fi] = 0;
            }
            else if (nonOrthoLimit_ >= 0)
            {
                const scalar orth =
                    kFace[fi]*magSf[fi]*nonOrthDelta[fi]
                   *(TInt[nei[fi]] - TInt[own[fi]]);
                const scalar cap = nonOrthoLimit_*mag(orth);
                if (mag(nofInt[fi]) > cap)
                {
                    nofInt[fi] = sign(nofInt[fi])*cap;
                }
            }
        }

        // Tangential anisotropic cross-diffusion on unmasked internal faces
        if (hasAnisoSolid_ && !anisoCrossFaces_.empty())
        {
            const vectorField& gradTInt = gradTf.primitiveField();
            forAll(anisoCrossFaces_, idx)
            {
                const AnisoCrossFace& ac = anisoCrossFaces_[idx];
                nofInt[ac.fullFacei] +=
                    (ac.tK & gradTInt[ac.fullFacei])*magSf[ac.fullFacei];
            }
        }

        // Mask coupled (processor) interfaces & limit non-orthogonal flux
        const surfaceScalarField::Boundary& nonOrthDeltaBf =
            mesh.nonOrthDeltaCoeffs().boundaryField();
        forAll(mesh.boundary(), pi)
        {
            const fvPatch& fvp = mesh.boundary()[pi];
            if (!fvp.coupled())
            {
                continue;
            }
            fvsPatchScalarField& nofP = nonOrthoFlux.boundaryFieldRef()[pi];
            const label start = fvp.start();
            tmp<scalarField> tOwnT;
            tmp<scalarField> tNeiT;
            if (nonOrthoLimit_ >= 0)
            {
                tOwnT = T_.boundaryField()[pi].patchInternalField();
                tNeiT = T_.boundaryField()[pi].patchNeighbourField();
            }
            const fvsPatchScalarField& kfP = kappaFace_.boundaryField()[pi];
            const scalarField& magSfP = mesh.magSf().boundaryField()[pi];
            const scalarField& nodP = nonOrthDeltaBf[pi];
            forAll(nofP, lf)
            {
                const label bfi = (start + lf) - mesh.nInternalFaces();
                if (nonOrthoMaskBoundary_[bfi])
                {
                    nofP[lf] = 0;
                }
                else if (nonOrthoLimit_ >= 0)
                {
                    const scalar orth =
                        kfP[lf]*magSfP[lf]*nodP[lf]
                       *(tNeiT()[lf] - tOwnT()[lf]);
                    const scalar cap = nonOrthoLimit_*mag(orth);
                    if (mag(nofP[lf]) > cap)
                    {
                        nofP[lf] = sign(nofP[lf])*cap;
                    }
                }
            }
        }
        if (hasAnisoSolid_ && Pstream::parRun() && !procSolidFaces_.empty())
        {
            forAll(procSolidFaces_, idx)
            {
                const ProcSolidFace& rec = procSolidFaces_[idx];
                if (mag(rec.tK) > 1e-12)
                {
                    const vector g =
                        gradTf.boundaryField()[rec.patchi][rec.localFacei];
                    const scalar a =
                        mesh.magSf().boundaryField()
                            [rec.patchi][rec.localFacei];
                    nonOrthoFlux.boundaryFieldRef()[rec.patchi][rec.localFacei]
                        += (rec.tK & g)*a;
                }
            }
        }

        shellSu_ = dimensionedScalar(shellSu_.dimensions(), 0);
        shellSp_ = dimensionedScalar(shellSp_.dimensions(), 0);
        forAll(shells_, si)
        {
            shells_[si].solveAndCouple
            (
                T_,
                isSolid_,
                kappaEff_,
                kappaSolidVec_,
                shellSu_,
                shellSp_
            );
        }

        fvScalarMatrix TEqn
        (
            fvm::ddt(rhoC_, T_)
          + fvm::div(phiCp_, T_, "div(phiCp,T)")
          - fvm::laplacian(kappaFace_, T_, "laplacian(kappaFace,T)")
         ==
            qVol_
          + Sfluid_
          + radSu_
          + fvm::Sp(radSp_, T_)
          + shellSu_
          + fvm::Sp(shellSp_, T_)
          + fvc::div(nonOrthoFlux)
          + fvModels().source(rhoC_, T_)
        );

        TEqn.relax();

        fvConstraints().constrain(TEqn);

        TEqn.solve();

        fvConstraints().constrain(T_);
    }

    // Optional explicit field relaxation (safe for high-k metals)
    T_.relax();

    forAll(shells_, si)
    {
        shells_[si].postUpdate
        (
            T_,
            isSolid_,
            kappaEff_,
            kappaSolidVec_,
            runTime.writeTime() || runTime.timeIndex() <= 1
        );
    }

    syncFluidThermo();
}


void Foam::solvers::monolithicEnergy::pressureCorrector()
{}


void Foam::solvers::monolithicEnergy::momentumTransportCorrector()
{}


void Foam::solvers::monolithicEnergy::thermophysicalTransportCorrector()
{}


void Foam::solvers::monolithicEnergy::postSolve()
{
    if (!addressingReady_)
    {
        return;
    }

    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fluidRegionName_);
    const volVectorField& fU = fluidMesh.lookupObject<volVectorField>("U");
    vectorField& uFull = U_.primitiveFieldRef();
    uFull = Zero;
    const vectorField& uFluid = fU.primitiveField();
    forAll(fluidToFullCell_, fc)
    {
        uFull[fluidToFullCell_[fc]] = uFluid[fc];
    }
}


// ************************************************************************* //
