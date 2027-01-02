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
#include "monolithicInterfaceMath.H"
#include "monolithicPhaseChangeMath.H"
#include "zeroGradientFvPatchFields.H"
#include "fvmDdt.H"
#include "fvmDiv.H"
#include "fvmLaplacian.H"
#include "fvmSup.H"
#include "fvcDiv.H"
#include "fvcGrad.H"
#include "surfaceInterpolate.H"
#include "syncTools.H"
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

// Check if a Function1 varies with temperature (any non-constant Function1)
bool isTempDependent(const Foam::Function1<Foam::scalar>& f)
{
    return f.type() != "constant";
}


// Read isotropic kappa(T), diagonal/rotated Kappa, or full KappaTensor
Foam::symmTensor readKappaSpec
(
    const Foam::dictionary& dict,
    const Foam::symmTensor& fallback,
    bool& isAniso,
    Foam::autoPtr<Foam::Function1<Foam::scalar>>& kappaFunc,
    bool& kappaIsMultiplier,
    bool& hasTempDepKappa
)
{
    kappaIsMultiplier = false;
    Foam::symmTensor K = fallback;

    if (dict.found("KappaTensor"))
    {
        if (dict.found("coordinateSystem"))
        {
            FatalIOErrorInFunction(dict)
                << "Specify either 'KappaTensor' (global frame) or "
                << "'Kappa' with 'coordinateSystem', not both."
                << Foam::exit(Foam::FatalIOError);
        }
        K = dict.lookup<Foam::symmTensor>("KappaTensor");
    }
    else if (dict.found("Kappa"))
    {
        const Foam::vector kv(dict.lookup<Foam::vector>("Kappa"));
        if (kv.x() <= 0 || kv.y() <= 0 || kv.z() <= 0)
        {
            FatalIOErrorInFunction(dict)
                << "Kappa principal conductivities must all be > 0, got "
                << kv << Foam::exit(Foam::FatalIOError);
        }
        if (dict.found("coordinateSystem"))
        {
            const Foam::dictionary& cs = dict.subDict("coordinateSystem");
            const Foam::vector e1(cs.lookup<Foam::vector>("e1"));
            Foam::vector e3(0, 0, 1);
            if (cs.found("e3"))
            {
                e3 = cs.lookup<Foam::vector>("e3");
            }
            else if (cs.found("e2"))
            {
                const Foam::vector e2(cs.lookup<Foam::vector>("e2"));
                e3 = e1 ^ e2;
            }
            else
            {
                FatalIOErrorInFunction(cs)
                    << "coordinateSystem must specify 'e1' and either "
                    << "'e3' or 'e2'." << Foam::exit(Foam::FatalIOError);
            }
            const Foam::scalar m1 = Foam::mag(e1);
            const Foam::scalar m3 = Foam::mag(e3);
            if
            (
                m1 <= Foam::vSmall
             || m3 <= Foam::vSmall
             || Foam::mag(e1 ^ e3) <= Foam::scalar(1e-9)*m1*m3
            )
            {
                FatalIOErrorInFunction(cs)
                    << "coordinateSystem axes must be non-zero and "
                    << "non-collinear (e1=" << e1 << ", e3=" << e3 << ")."
                    << Foam::exit(Foam::FatalIOError);
            }
            K = Foam::monolithicCHT::rotatedKappaTensor(kv, e1, e3);
        }
        else
        {
            K = Foam::monolithicCHT::diagKappaTensor(kv);
        }
    }
    else if (dict.found("kappa"))
    {
        Foam::autoPtr<Foam::Function1<Foam::scalar>> kf
        (
            Foam::Function1<Foam::scalar>::New
            (
                "kappa",
                Foam::dimTemperature,
                Foam::dimPower/(Foam::dimLength*Foam::dimTemperature),
                dict
            )
        );
        const Foam::scalar k0 = kf->value(300);
        if (k0 <= 0)
        {
            FatalIOErrorInFunction(dict)
                << "kappa must be > 0, got " << k0
                << Foam::exit(Foam::FatalIOError);
        }
        K = Foam::symmTensor(k0, 0, 0, k0, 0, k0);
        if (isTempDependent(kf()))
        {
            kappaFunc.reset(kf.ptr());
            kappaIsMultiplier = false;
            hasTempDepKappa = true;
        }
    }

    if (dict.found("kappaScale"))
    {
        Foam::autoPtr<Foam::Function1<Foam::scalar>> sf
        (
            Foam::Function1<Foam::scalar>::New
            (
                "kappaScale",
                Foam::dimTemperature,
                Foam::dimless,
                dict
            )
        );
        if (isTempDependent(sf()))
        {
            kappaFunc.reset(sf.ptr());
            kappaIsMultiplier = true;
            hasTempDepKappa = true;
        }
        else
        {
            const Foam::scalar sv = sf->value(300);
            if (sv <= 0)
            {
                FatalIOErrorInFunction(dict)
                    << "kappaScale must be > 0, got " << sv
                    << Foam::exit(Foam::FatalIOError);
            }
            K *= sv;
        }
    }

    if (!Foam::monolithicCHT::isPositiveDefiniteTensor(K))
    {
        FatalIOErrorInFunction(dict)
            << "Solid conductivity tensor " << K
            << " is not strictly positive definite."
            << Foam::exit(Foam::FatalIOError);
    }

    if (Foam::monolithicCHT::isAnisotropicTensor(K))
    {
        isAniso = true;
    }
    return K;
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

    fluidRegionNames_(),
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

    qVolSp_
    (
        IOobject
        (
            "qVolSp",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/(dimVolume*dimTemperature), 0)
    ),

    pcmSu_
    (
        IOobject
        (
            "pcmSu",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0)
    ),

    pcmSp_
    (
        IOobject
        (
            "pcmSp",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/(dimVolume*dimTemperature), 0)
    ),

    condSu_
    (
        IOobject
        (
            "condSu",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0)
    ),

    condSp_
    (
        IOobject
        (
            "condSp",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/(dimVolume*dimTemperature), 0)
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
    rhoCInitialised_(false),

    isSolid_(mesh.nCells(), false),
    cellFluidRegion_(mesh.nCells(), -1),
    kappaSolid_(mesh.nCells(), symmTensor(10, 0, 0, 10, 0, 10)),
    rhoCSolid_(mesh.nCells(), 2e6),
    hasCustomKappa_(mesh.nCells(), false),
    hasCustomCv_(mesh.nCells(), false),
    solidZoneTag_(mesh.nCells(), -1),
    hasAnisoSolid_(false),
    hasTempDepKappa_(false),
    hasTempDepRhoC_(false),
    pcmDeltaTOld_(0),
    pcmHasOldOld_(false),
    pcmCurTimeIndex_(runTime.timeIndex()),
    pcmMaxIter_(1),
    pcmTol_(1e-5),
    condensation_(),
    wallBoiling_(),
    conv_(),
    addressingReady_(false)
{
    if (qrRelax_ <= 0 || qrRelax_ > 1)
    {
        FatalIOErrorInFunction(solidProperties_)
            << "qrRelax must be in (0, 1], got " << qrRelax_
            << exit(FatalIOError);
    }

    condensation_.active = false;
    condensation_.initialised = false;
    condensation_.fluidIdx = -1;
    condensation_.lastTotalQCond = 0;
    wallBoiling_.active = false;
    wallBoiling_.initialised = false;
    wallBoiling_.fluidIdx = -1;
    conv_.enabled = false;
    conv_.minIter = 20;
    conv_.window = 10;
    conv_.tempTol = 0.05;
    conv_.balanceTol = 0.01;
    conv_.writeFinal = true;
    conv_.iterCount = 0;
    conv_.histPos = 0;
    conv_.histFill = 0;
    if (solidProperties_.found("fluidRegions"))
    {
        fluidRegionNames_ =
            solidProperties_.lookup<wordList>("fluidRegions");
        if (fluidRegionNames_.empty())
        {
            FatalIOErrorInFunction(solidProperties_)
                << "solidProperties::fluidRegions must not be empty."
                << exit(FatalIOError);
        }
    }
    else
    {
        fluidRegionNames_.setSize(1);
        fluidRegionNames_[0] =
            solidProperties_.lookupOrDefault<word>("fluidRegion", "fluid");
    }

    fluidViews_.setSize(fluidRegionNames_.size());
    forAll(fluidRegionNames_, ri)
    {
        FluidRegionView* fv = new FluidRegionView();
        fv->name = fluidRegionNames_[ri];
        fv->interfacePatchName =
            (fluidRegionNames_.size() == 1)
          ? interfacePatchName_
          : word(fv->name + "_to_solid");
        fv->interfacePatchID = -1;
        fv->radiationChecked = false;
        fv->radiationActive = false;
        fv->qrIfaceInitialised = false;
        fluidViews_.set(ri, fv);
    }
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
    symmTensor defKappa(10, 0, 0, 10, 0, 10);
    autoPtr<Function1<scalar>> defKappaFunc;
    bool defKappaIsMult = false;
    autoPtr<Function1<scalar>> defCvFunc;

    if (solidProperties_.found("default"))
    {
        const dictionary& defDict = solidProperties_.subDict("default");
        defRho = defDict.lookupOrDefault<scalar>("rho", 2000);
        if (defRho <= 0)
        {
            FatalIOErrorInFunction(defDict)
                << "solidProperties::default rho must be > 0, got " << defRho
                << exit(FatalIOError);
        }
        if (defDict.found("Cv"))
        {
            autoPtr<Function1<scalar>> cf
            (
                Function1<scalar>::New
                (
                    "Cv",
                    dimTemperature,
                    dimSpecificHeatCapacity,
                    defDict
                )
            );
            defCv = cf->value(300);
            if (defCv <= 0)
            {
                FatalIOErrorInFunction(defDict)
                    << "solidProperties::default Cv must be > 0, got " << defCv
                    << exit(FatalIOError);
            }
            if (isTempDependent(cf()))
            {
                defCvFunc.reset(cf.ptr());
                hasTempDepRhoC_ = true;
            }
        }
        if
        (
            !defDict.found("kappa")
         && !defDict.found("Kappa")
         && !defDict.found("KappaTensor")
        )
        {
            FatalIOErrorInFunction(defDict)
                << "solidProperties::default must specify 'kappa', 'Kappa', "
                << "or 'KappaTensor'." << exit(FatalIOError);
        }
        defKappa =
            readKappaSpec
            (
                defDict,
                symmTensor(10, 0, 0, 10, 0, 10),
                hasAnisoSolid_,
                defKappaFunc,
                defKappaIsMult,
                hasTempDepKappa_
            );
    }
    else if (!solidZones.empty())
    {
        FatalIOErrorInFunction(solidProperties_)
            << "solidProperties::default is required when solidZones is "
            << "non-empty." << exit(FatalIOError);
    }

    kappaSolid_ = defKappa;
    rhoCSolid_ = defRho*defCv;

    DynamicList<word> tagNames;
    forAll(solidZones, zi)
    {
        const word& zName = solidZones[zi];
        const label tag = getOrAddZoneTag(tagNames, zName);
        const label zoneID = mesh.cellZones().findIndex(zName);
        label foundAny = (zoneID != -1) ? 1 : 0;
        reduce(foundAny, sumOp<label>());
        if (foundAny == 0)
        {
            FatalIOErrorInFunction(solidProperties_)
                << "solidZones entry '" << zName
                << "' not found in mesh cellZones." << exit(FatalIOError);
        }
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
    DynamicList<ZoneTempProperty*> tpList;
    DynamicList<ZonePcm*> pcmList;

    if (defKappaFunc.valid() || defCvFunc.valid())
    {
        ZoneTempProperty* dtp = new ZoneTempProperty();
        dtp->zoneID = -1;
        dtp->isDefault = true;
        dtp->kappaBase = defKappa;
        dtp->kappaFunc.reset(defKappaFunc.ptr());
        dtp->kappaIsMultiplier = defKappaIsMult;
        dtp->rho = defRho;
        dtp->CvFunc.reset(defCvFunc.ptr());
        dtp->Vtot = 0;
        dtp->qTempIsTotalPower = false;
        tpList.append(dtp);
    }

    if (solidProperties_.found("zones"))
    {
        const dictionary& zonesDict = solidProperties_.subDict("zones");
        forAllConstIter(dictionary, zonesDict, iter)
        {
            const word& zName = iter().keyword();
            const dictionary& zDict = iter().dict();
            const label tag = getOrAddZoneTag(tagNames, zName);
            const label zoneID = mesh.cellZones().findIndex(zName);
            label foundAny = (zoneID != -1) ? 1 : 0;
            reduce(foundAny, sumOp<label>());
            if (foundAny == 0)
            {
                FatalIOErrorInFunction(zDict)
                    << "solidProperties::zones entry '" << zName
                    << "' not found in mesh cellZones." << exit(FatalIOError);
            }

            const bool setsCustomK =
                zDict.found("kappa")
             || zDict.found("Kappa")
             || zDict.found("KappaTensor")
             || zDict.found("kappaScale");
            const bool setsCustomCv = zDict.found("Cv");

            autoPtr<Function1<scalar>> zKappaFunc;
            bool zKappaIsMult = false;
            const symmTensor zKappa =
                readKappaSpec
                (
                    zDict,
                    defKappa,
                    hasAnisoSolid_,
                    zKappaFunc,
                    zKappaIsMult,
                    hasTempDepKappa_
                );
            const scalar zRho = zDict.lookupOrDefault<scalar>("rho", defRho);
            if (zRho <= 0)
            {
                FatalIOErrorInFunction(zDict)
                    << "Zone '" << zName << "' rho must be > 0, got " << zRho
                    << exit(FatalIOError);
            }
            scalar zCv = defCv;
            autoPtr<Function1<scalar>> zCvFunc;
            if (setsCustomCv)
            {
                autoPtr<Function1<scalar>> cf
                (
                    Function1<scalar>::New
                    (
                        "Cv",
                        dimTemperature,
                        dimSpecificHeatCapacity,
                        zDict
                    )
                );
                zCv = cf->value(300);
                if (zCv <= 0)
                {
                    FatalIOErrorInFunction(zDict)
                        << "Zone '" << zName << "' Cv must be > 0, got " << zCv
                        << exit(FatalIOError);
                }
                if (isTempDependent(cf()))
                {
                    zCvFunc.reset(cf.ptr());
                    hasTempDepRhoC_ = true;
                }
            }

            scalar Vtot = 0;
            if (zoneID != -1)
            {
                const labelList& cells = mesh.cellZones()[zoneID];
                forAll(cells, i)
                {
                    const label c = cells[i];
                    isSolid_[c] = true;
                    solidZoneTag_[c] = tag;
                    kappaSolid_[c] = zKappa;
                    rhoCSolid_[c] = zRho*zCv;
                    if (setsCustomK)
                    {
                        hasCustomKappa_[c] = true;
                    }
                    if (setsCustomCv)
                    {
                        hasCustomCv_[c] = true;
                    }
                    Vtot += V[c];
                }
            }
            reduce(Vtot, sumOp<scalar>());

            if (zDict.found("phaseChange"))
            {
                const dictionary& pc = zDict.subDict("phaseChange");
                const scalar L = pc.lookup<scalar>("L");
                if (L <= 0)
                {
                    FatalIOErrorInFunction(pc)
                        << "phaseChange::L must be positive for zone '"
                        << zName << "'." << exit(FatalIOError);
                }
                scalar Ts = 0;
                scalar Tl = 0;
                if (pc.found("Tsolidus") && pc.found("Tliquidus"))
                {
                    Ts = pc.lookup<scalar>("Tsolidus");
                    Tl = pc.lookup<scalar>("Tliquidus");
                }
                else
                {
                    const scalar Tm = pc.lookup<scalar>("Tm");
                    const scalar dTm =
                        pc.lookupOrDefault<scalar>("dTmushy", 1);
                    Ts = Tm - scalar(0.5)*dTm;
                    Tl = Tm + scalar(0.5)*dTm;
                }
                if (Tl <= Ts)
                {
                    FatalIOErrorInFunction(pc)
                        << "phaseChange requires Tliquidus > Tsolidus in zone '"
                        << zName << "'." << exit(FatalIOError);
                }

                ZonePcm* zp = new ZonePcm();
                zp->zoneID = zoneID;
                zp->rho = zRho;
                zp->CvSolid = zCv;
                zp->CvLiquid =
                    pc.found("CvLiquid")
                  ? pc.lookup<scalar>("CvLiquid")
                  : zDict.lookupOrDefault<scalar>("CvLiquid", zCv);
                if (zp->CvLiquid <= 0)
                {
                    FatalIOErrorInFunction(pc)
                        << "phaseChange CvLiquid must be > 0 for zone '"
                        << zName << "'." << exit(FatalIOError);
                }
                zp->kappaSolid = zKappa;
                if (pc.found("kappaLiquid"))
                {
                    const scalar kl = pc.lookup<scalar>("kappaLiquid");
                    if (kl <= 0)
                    {
                        FatalIOErrorInFunction(pc)
                            << "phaseChange kappaLiquid must be > 0."
                            << exit(FatalIOError);
                    }
                    zp->kappaLiquid = symmTensor(kl, 0, 0, kl, 0, kl);
                }
                else if (zDict.found("kappaLiquid"))
                {
                    const scalar kl = zDict.lookup<scalar>("kappaLiquid");
                    if (kl <= 0)
                    {
                        FatalIOErrorInFunction(zDict)
                            << "kappaLiquid must be > 0."
                            << exit(FatalIOError);
                    }
                    zp->kappaLiquid = symmTensor(kl, 0, 0, kl, 0, kl);
                }
                else
                {
                    zp->kappaLiquid = zKappa;
                }
                zp->L = L;
                zp->Tsolidus = Ts;
                zp->Tliquidus = Tl;
                zp->relax = pc.lookupOrDefault<scalar>("relax", 0.5);
                zp->maxIter = pc.lookupOrDefault<label>("maxIter", 40);
                zp->tol = pc.lookupOrDefault<scalar>("tol", 1e-5);
                pcmList.append(zp);

                Info<< typeName << ": PCM zone '" << zName
                    << "' L=" << L << " J/kg, T=[" << Ts << ", " << Tl
                    << "] K" << endl;
            }

            autoPtr<Function1<scalar>> zQTempFunc;
            bool zQTempIsPower = false;
            if (zDict.found("QofT"))
            {
                zQTempIsPower = true;
                zQTempFunc =
                    Function1<scalar>::New
                    (
                        "QofT",
                        dimTemperature,
                        dimPower,
                        zDict
                    );
            }
            else if (zDict.found("qofT"))
            {
                zQTempIsPower = false;
                zQTempFunc =
                    Function1<scalar>::New
                    (
                        "qofT",
                        dimTemperature,
                        dimPower/dimVolume,
                        zDict
                    );
            }

            if (zKappaFunc.valid() || zCvFunc.valid() || zQTempFunc.valid())
            {
                ZoneTempProperty* ztp = new ZoneTempProperty();
                ztp->zoneID = zoneID;
                ztp->isDefault = false;
                ztp->kappaBase = zKappa;
                ztp->kappaFunc.reset(zKappaFunc.ptr());
                ztp->kappaIsMultiplier = zKappaIsMult;
                ztp->rho = zRho;
                ztp->CvFunc.reset(zCvFunc.ptr());
                ztp->Vtot = Vtot;
                ztp->qTempIsTotalPower = zQTempIsPower;
                ztp->qTempFunc.reset(zQTempFunc.ptr());
                tpList.append(ztp);
            }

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
                if (mag(Q0) > small && Vtot <= small)
                {
                    FatalIOErrorInFunction(zDict)
                        << "Zone '" << zName << "' has Q=" << Q0
                        << " W but 0 solid cells (Vtot=0). Check createZones."
                        << exit(FatalIOError);
                }
                const scalar q0 = (Vtot > small) ? Q0/Vtot : scalar(0);
                srcList.append(src);

                Info<< typeName << ": zone '" << zName
                    << "' Kappa=" << zKappa << " W/mK, Q(t0)=" << Q0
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
                    << "' Kappa=" << zKappa << " W/mK, q(t0)=" << q0
                    << " W/m^3" << endl;
            }
            else
            {
                Info<< typeName << ": zone '" << zName
                    << "' Kappa=" << zKappa << " W/mK" << endl;
            }
        }
    }
    solidZoneNames_.transfer(tagNames);

    heatSources_.setSize(srcList.size());
    forAll(srcList, i)
    {
        heatSources_.set(i, srcList[i]);
    }
    tempProps_.setSize(tpList.size());
    forAll(tpList, i)
    {
        tempProps_.set(i, tpList[i]);
    }
    pcmZones_.setSize(pcmList.size());
    forAll(pcmList, i)
    {
        pcmZones_.set(i, pcmList[i]);
        pcmMaxIter_ = max(pcmMaxIter_, pcmZones_[i].maxIter);
        pcmTol_ = min(pcmTol_, pcmZones_[i].tol);
    }

    if (!pcmZones_.empty())
    {
        typeIOobject<volScalarField> alphaIO
        (
            "alphaL",
            runTime.name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        );
        const bool hadOnDisk = alphaIO.headerOk();
        alphaLPtr_.reset
        (
            new volScalarField
            (
                alphaIO,
                mesh,
                dimensionedScalar(dimless, 0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
        if (!hadOnDisk)
        {
            const scalarField& TInt = T_.primitiveField();
            scalarField& aInt = alphaLPtr_->primitiveFieldRef();
            forAll(pcmZones_, zi)
            {
                const ZonePcm& zp = pcmZones_[zi];
                if (zp.zoneID == -1)
                {
                    continue;
                }
                const labelList& cells = mesh.cellZones()[zp.zoneID];
                forAll(cells, ci)
                {
                    const label c = cells[ci];
                    aInt[c] =
                        monolithicCHT::pcmLiquidFraction
                        (
                            TInt[c],
                            zp.Tsolidus,
                            zp.Tliquidus
                        );
                }
            }
            alphaLPtr_->correctBoundaryConditions();
        }
        alphaPrevStep_ = alphaLPtr_->primitiveField();
        alphaOldOld_ = alphaPrevStep_;
        hasTempDepKappa_ = true;
    }

    updateSolidProperties();
    updateHeatSources();

    scalarField& kCell = kappaEff_.primitiveFieldRef();
    scalarField& rcCell = rhoC_.primitiveFieldRef();
    forAll(isSolid_, c)
    {
        if (isSolid_[c])
        {
            kCell[c] = monolithicCHT::meanConductivity(kappaSolid_[c]);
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

    if (solidProperties_.found("condensation"))
    {
        const dictionary& cd = solidProperties_.subDict("condensation");
        condensation_.active = cd.lookupOrDefault<bool>("active", true);
        condensation_.fluidRegionName =
            cd.lookupOrDefault<word>("fluidRegion", fluidRegionNames_[0]);
        condensation_.YvInlet = cd.lookupOrDefault<scalar>("YvInlet", 0.015);
        condensation_.Sc = cd.lookupOrDefault<scalar>("Sc", 0.6);
        condensation_.Sct = cd.lookupOrDefault<scalar>("Sct", 0.7);
        condensation_.hfg = cd.lookupOrDefault<scalar>("hfg", 2.45e6);
        condensation_.pRef = cd.lookupOrDefault<scalar>("pRef", 101325);
        condensation_.relax = cd.lookupOrDefault<scalar>("relax", 0.5);
        condensation_.extraPatches =
            cd.lookupOrDefault<wordList>("patches", wordList());
        if
        (
            condensation_.Sc <= 0
         || condensation_.Sct <= 0
         || condensation_.hfg <= 0
         || condensation_.relax <= 0
         || condensation_.relax > 1
        )
        {
            FatalIOErrorInFunction(cd)
                << "condensation requires Sc > 0, Sct > 0, hfg > 0, and "
                << "0 < relax <= 1." << exit(FatalIOError);
        }
    }

    if (solidProperties_.found("wallBoiling"))
    {
        const dictionary& bd = solidProperties_.subDict("wallBoiling");
        wallBoiling_.active = bd.lookupOrDefault<bool>("active", true);
        wallBoiling_.fluidRegionName =
            bd.lookupOrDefault<word>("fluidRegion", fluidRegionNames_[0]);
        wallBoiling_.Tsat = bd.lookupOrDefault<scalar>("Tsat", 373.15);
        wallBoiling_.hfg = bd.lookupOrDefault<scalar>("hfg", 2.257e6);
        wallBoiling_.rhoV = bd.lookupOrDefault<scalar>("rhoV", 0.598);
        wallBoiling_.sigma = bd.lookupOrDefault<scalar>("sigma", 0.0589);
        wallBoiling_.Csf = bd.lookupOrDefault<scalar>("Csf", 0.013);
        wallBoiling_.nExp = bd.lookupOrDefault<scalar>("n", 1.0);
        wallBoiling_.gMag = bd.lookupOrDefault<scalar>("g", 9.81);
        wallBoiling_.suppression =
            bd.lookupOrDefault<scalar>("suppression", 1.0);
        wallBoiling_.qCHF = bd.lookupOrDefault<scalar>("qCHF", 1.2e6);
        wallBoiling_.relax = bd.lookupOrDefault<scalar>("relax", 0.4);
        if
        (
            wallBoiling_.hfg <= 0
         || wallBoiling_.rhoV <= 0
         || wallBoiling_.sigma <= 0
         || wallBoiling_.Csf <= 0
         || wallBoiling_.gMag < 0
         || wallBoiling_.relax <= 0
         || wallBoiling_.relax > 1
        )
        {
            FatalIOErrorInFunction(bd)
                << "wallBoiling requires positive hfg/rhoV/sigma/Csf, g >= 0, "
                << "and 0 < relax <= 1." << exit(FatalIOError);
        }
    }

    if (solidProperties_.found("convergenceControl"))
    {
        const dictionary& cc = solidProperties_.subDict("convergenceControl");
        conv_.enabled = cc.lookupOrDefault<bool>("enabled", true);
        conv_.minIter = max(label(1), cc.lookupOrDefault<label>("minIter", 20));
        conv_.window = max(label(2), cc.lookupOrDefault<label>("window", 10));
        conv_.tempTol =
            max(scalar(1e-9), cc.lookupOrDefault<scalar>("tempTol", 0.05));
        conv_.balanceTol = cc.lookupOrDefault<scalar>("balanceTol", 0.01);
        conv_.writeFinal = cc.lookupOrDefault<bool>("writeFinal", true);
        if (conv_.enabled)
        {
            const label nMon = max(label(1), solidZoneNames_.size());
            conv_.zoneTHistory.setSize(conv_.window);
            forAll(conv_.zoneTHistory, wi)
            {
                conv_.zoneTHistory[wi].setSize(nMon, 0);
            }
            Info<< typeName << ": steady convergenceControl active (minIter="
                << conv_.minIter << ", window=" << conv_.window
                << ", tempTol=" << conv_.tempTol << " K, balanceTol="
                << conv_.balanceTol << ")." << endl;
        }
    }

    read();

    bool anyFluidReady = false;
    forAll(fluidViews_, ri)
    {
        if (runTime.foundObject<fvMesh>(fluidViews_[ri].name))
        {
            anyFluidReady = true;
            break;
        }
    }
    if (anyFluidReady)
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


void Foam::solvers::monolithicEnergy::updateSolidProperties()
{
    if (!hasTempDepKappa_ && !hasTempDepRhoC_)
    {
        return;
    }

    const scalarField& TInt = T_.primitiveField();

    forAll(tempProps_, i)
    {
        const ZoneTempProperty& tp = tempProps_[i];
        if (!tp.kappaFunc.valid() && !tp.CvFunc.valid())
        {
            continue;
        }

        if (tp.isDefault)
        {
            forAll(isSolid_, c)
            {
                if (!isSolid_[c])
                {
                    continue;
                }
                const scalar Tc = TInt[c];
                if (tp.kappaFunc.valid() && !hasCustomKappa_[c])
                {
                    const scalar val =
                        max(tp.kappaFunc->value(Tc), scalar(1e-30));
                    kappaSolid_[c] =
                        tp.kappaIsMultiplier
                      ? tp.kappaBase*val
                      : symmTensor(val, 0, 0, val, 0, val);
                }
                if (tp.CvFunc.valid() && !hasCustomCv_[c])
                {
                    rhoCSolid_[c] =
                        tp.rho*max(tp.CvFunc->value(Tc), scalar(1e-30));
                }
            }
        }
        else if (tp.zoneID != -1)
        {
            const labelList& cells = mesh.cellZones()[tp.zoneID];
            forAll(cells, ci)
            {
                const label c = cells[ci];
                if (!isSolid_[c])
                {
                    continue;
                }
                const scalar Tc = TInt[c];
                if (tp.kappaFunc.valid())
                {
                    const scalar val =
                        max(tp.kappaFunc->value(Tc), scalar(1e-30));
                    kappaSolid_[c] =
                        tp.kappaIsMultiplier
                      ? tp.kappaBase*val
                      : symmTensor(val, 0, 0, val, 0, val);
                }
                if (tp.CvFunc.valid())
                {
                    rhoCSolid_[c] =
                        tp.rho*max(tp.CvFunc->value(Tc), scalar(1e-30));
                }
            }
        }
    }

    if (hasTempDepKappa_ && addressingReady_)
    {
        refreshInterfaceSolidKappa();
    }
}


void Foam::solvers::monolithicEnergy::refreshInterfaceSolidKappa()
{
    if (!addressingReady_)
    {
        return;
    }

    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& w = mesh.weights().primitiveField();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    forAll(fluidViews_, ri)
    {
        FluidRegionView& fv = fluidViews_[ri];
        forAll(fv.ifaceFaces, idx)
        {
            InterfaceFace& rec = fv.ifaceFaces[idx];
            const vector nf =
                Sf[rec.fullFacei]/max(magSf[rec.fullFacei], vSmall);
            rec.kappaSNormal =
                monolithicCHT::normalConductivity
                (
                    kappaSolid_[rec.solidCelli],
                    nf
                );
        }
    }

    forAll(solidContactFaces_, idx)
    {
        SolidContactFace& sc = solidContactFaces_[idx];
        const label fi = sc.fullFacei;
        const vector nf = Sf[fi]/max(magSf[fi], vSmall);
        sc.kappaOwnNormal =
            monolithicCHT::normalConductivity(kappaSolid_[own[fi]], nf);
        sc.kappaNeiNormal =
            monolithicCHT::normalConductivity(kappaSolid_[nei[fi]], nf);
    }

    if (hasAnisoSolid_)
    {
        forAll(anisoCrossFaces_, idx)
        {
            AnisoCrossFace& ac = anisoCrossFaces_[idx];
            const label fi = ac.fullFacei;
            const vector nf = Sf[fi]/max(magSf[fi], vSmall);
            const vector tOwn =
                monolithicCHT::anisoTangentialVector(kappaSolid_[own[fi]], nf);
            const vector tNei =
                monolithicCHT::anisoTangentialVector(kappaSolid_[nei[fi]], nf);
            ac.tK = w[fi]*tOwn + (scalar(1) - w[fi])*tNei;
        }
    }

    bool localProcIface = !procSolidFaces_.empty();
    forAll(fluidViews_, ri)
    {
        if (!fluidViews_[ri].procIfaceFaces.empty())
        {
            localProcIface = true;
            break;
        }
    }
    const bool anyProcIface =
        Pstream::parRun() && returnReduce(localProcIface, orOp<bool>());
    if (anyProcIface)
    {
        symmTensorField neiKappa;
        syncTools::swapBoundaryCellList(mesh, kappaSolid_, neiKappa);
        const surfaceScalarField::Boundary& wBf =
            mesh.weights().boundaryField();

        forAll(fluidViews_, ri)
        {
            FluidRegionView& fv = fluidViews_[ri];
            forAll(fv.procIfaceFaces, idx)
            {
                ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
                const vector nf =
                    mesh.Sf().boundaryField()[rec.patchi][rec.localFacei]
                   /max
                    (
                        mesh.magSf().boundaryField()
                            [rec.patchi][rec.localFacei],
                        vSmall
                    );
                const symmTensor& kS =
                    rec.ownerIsFluid
                  ? neiKappa[rec.bfi]
                  : kappaSolid_[rec.ownerCelli];
                rec.kappaSNormal = monolithicCHT::normalConductivity(kS, nf);
            }
        }

        forAll(procSolidFaces_, idx)
        {
            ProcSolidFace& rec = procSolidFaces_[idx];
            const label fullF =
                mesh.boundary()[rec.patchi].start() + rec.localFacei;
            const label bfi = fullF - mesh.nInternalFaces();
            const vector nf =
                mesh.Sf().boundaryField()[rec.patchi][rec.localFacei]
               /max
                (
                    mesh.magSf().boundaryField()[rec.patchi][rec.localFacei],
                    vSmall
                );
            rec.kappaOwnNormal =
                monolithicCHT::normalConductivity
                (
                    kappaSolid_[rec.ownerCelli],
                    nf
                );
            rec.kappaNeiNormal =
                monolithicCHT::normalConductivity(neiKappa[bfi], nf);
            if (hasAnisoSolid_)
            {
                if (nonOrthoMaskBoundary_[bfi])
                {
                    rec.tK = Zero;
                }
                else
                {
                    const scalar pw = wBf[rec.patchi][rec.localFacei];
                    const vector tOwn =
                        monolithicCHT::anisoTangentialVector
                        (
                            kappaSolid_[rec.ownerCelli],
                            nf
                        );
                    const vector tNei =
                        monolithicCHT::anisoTangentialVector(neiKappa[bfi], nf);
                    rec.tK = pw*tOwn + (scalar(1) - pw)*tNei;
                }
            }
        }
    }
}


void Foam::solvers::monolithicEnergy::updateHeatSources()
{
    scalarField& qCells = qVol_.primitiveFieldRef();
    scalarField& qSpCells = qVolSp_.primitiveFieldRef();
    qCells = 0;
    qSpCells = 0;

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
            const label c = cells[ci];
            if (!isSolid_[c])
            {
                continue;
            }
            qCells[c] += qDensity;
        }
    }

    const scalarField& TInt = T_.primitiveField();
    const scalar dT = scalar(1e-3);
    forAll(tempProps_, i)
    {
        const ZoneTempProperty& tp = tempProps_[i];
        if (!tp.qTempFunc.valid() || tp.isDefault || tp.zoneID == -1)
        {
            continue;
        }
        const scalar invScale =
            tp.qTempIsTotalPower ? scalar(1)/max(tp.Vtot, vSmall) : scalar(1);
        const labelList& cells = mesh.cellZones()[tp.zoneID];
        forAll(cells, ci)
        {
            const label c = cells[ci];
            if (!isSolid_[c])
            {
                continue;
            }
            const scalar Tc = TInt[c];
            const scalar q0 = tp.qTempFunc->value(Tc)*invScale;
            const scalar qPlus = tp.qTempFunc->value(Tc + dT)*invScale;
            const scalar qMinus = tp.qTempFunc->value(Tc - dT)*invScale;
            const scalar dqdt = (qPlus - qMinus)/(scalar(2)*dT);
            if (dqdt < 0)
            {
                qSpCells[c] += dqdt;
                qCells[c] += q0 - dqdt*Tc;
            }
            else
            {
                qCells[c] += q0;
            }
        }
    }
}


void Foam::solvers::monolithicEnergy::thermophysicalPredictor()
{
    initAddressing();
    updateSolidProperties();
    updateHeatSources();
    updateCoefficients();
    updateRadiation();
    updateCondensation();
    updateWallBoiling();

    T_.storePrevIter();

    const bool hasPcm = !pcmZones_.empty() && alphaLPtr_.valid();
    scalarField alphaOld;
    scalar pcmC0 = 1;
    scalar pcmC1 = 1;
    scalar pcmC2 = 0;
    if (hasPcm)
    {
        if (runTime.timeIndex() != pcmCurTimeIndex_)
        {
            const scalarField& alphaStepOld =
                alphaLPtr_->oldTime().primitiveField();
            if (pcmCurTimeIndex_ > 0)
            {
                alphaOldOld_ = alphaPrevStep_;
                pcmDeltaTOld_ = runTime.deltaT0Value();
                pcmHasOldOld_ = (pcmDeltaTOld_ > vSmall);
            }
            else
            {
                alphaOldOld_ = alphaStepOld;
            }
            alphaPrevStep_ = alphaStepOld;
            pcmCurTimeIndex_ = runTime.timeIndex();
        }
        alphaOld = alphaPrevStep_;

        ITstream ddtStream(mesh.schemes().ddt("ddt(T)"));
        const word ddtName(ddtStream);
        if (ddtName == "backward" && pcmHasOldOld_ && pcmDeltaTOld_ > vSmall)
        {
            const scalar r = runTime.deltaTValue()/pcmDeltaTOld_;
            pcmC0 = (scalar(1) + scalar(2)*r)/(scalar(1) + r);
            pcmC1 = scalar(1) + r;
            pcmC2 = -r*r/(scalar(1) + r);
        }
    }

    // Check whether div(phiCp,T) uses OpenFOAM's bounded wrapper
    bool divIsBounded = false;
    {
        ITstream divStream(mesh.schemes().div("div(phiCp,T)"));
        if (!divStream.empty() && divStream[0].isWord())
        {
            divIsBounded = (divStream[0].wordToken() == "bounded");
        }
    }

    const label nPcmLoops = hasPcm ? pcmMaxIter_ : 1;
    bool pcmConverged = true;
    scalar lastMaxDAlpha = 0;

    for (label pcmIter = 0; pcmIter < nPcmLoops; ++pcmIter)
    {
        if (hasPcm)
        {
            assemblePcmSources(alphaOld, alphaOldOld_, pcmC0, pcmC1, pcmC2);
            refreshInterfaceSolidKappa();
            updateCoefficients();
            updateWallBoiling();
        }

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
                if (nonOrthoMask_[fi] || kFace[fi] <= vSmall)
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
                    if (kFace[ac.fullFacei] > vSmall)
                    {
                        nofInt[ac.fullFacei] +=
                            (ac.tK & gradTInt[ac.fullFacei])
                           *magSf[ac.fullFacei];
                    }
                }
            }

            // Mask/zero boundary non-orthogonal flux on coupled and uncoupled
            // patches (prevents spurious heat leaks on skewed adiabatic walls)
            const surfaceScalarField::Boundary& nonOrthDeltaBf =
                mesh.nonOrthDeltaCoeffs().boundaryField();
            forAll(mesh.boundary(), pi)
            {
                const fvPatch& fvp = mesh.boundary()[pi];
                fvsPatchScalarField& nofP =
                    nonOrthoFlux.boundaryFieldRef()[pi];
                const fvsPatchScalarField& kfP = kappaFace_.boundaryField()[pi];
                const scalarField& magSfP = mesh.magSf().boundaryField()[pi];
                const scalarField& nodP = nonOrthDeltaBf[pi];

                if (!fvp.coupled())
                {
                    const fvPatchScalarField& tP = T_.boundaryField()[pi];
                    if (!tP.fixesValue())
                    {
                        nofP = 0;
                    }
                    else if (nonOrthoLimit_ >= 0)
                    {
                        const tmp<scalarField> tOwnT = tP.patchInternalField();
                        const scalarField& ownT = tOwnT();
                        forAll(nofP, lf)
                        {
                            const scalar orth =
                                kfP[lf]*magSfP[lf]*nodP[lf]
                               *(tP[lf] - ownT[lf]);
                            const scalar cap = nonOrthoLimit_*mag(orth);
                            if (mag(nofP[lf]) > cap)
                            {
                                nofP[lf] = sign(nofP[lf])*cap;
                            }
                        }
                    }
                    continue;
                }

                const label start = fvp.start();
                tmp<scalarField> tOwnT;
                tmp<scalarField> tNeiT;
                if (nonOrthoLimit_ >= 0)
                {
                    tOwnT = T_.boundaryField()[pi].patchInternalField();
                    tNeiT = T_.boundaryField()[pi].patchNeighbourField();
                }
                forAll(nofP, lf)
                {
                    const label bfi = (start + lf) - mesh.nInternalFaces();
                    if (nonOrthoMaskBoundary_[bfi] || kfP[lf] <= vSmall)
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
                    if
                    (
                        mag(rec.tK) > 1e-12
                     && kappaFace_.boundaryField()[rec.patchi][rec.localFacei]
                            > vSmall
                    )
                    {
                        const vector g =
                            gradTf.boundaryField()[rec.patchi][rec.localFacei];
                        const scalar a =
                            mesh.magSf().boundaryField()
                                [rec.patchi][rec.localFacei];
                        nonOrthoFlux.boundaryFieldRef()
                            [rec.patchi][rec.localFacei] += (rec.tK & g)*a;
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
                    kappaSolid_,
                    qr_,
                    shellSu_,
                    shellSp_
                );
            }

            fvScalarMatrix TEqn
            (
                rhoC_()*fvm::ddt(T_)
              + fvm::div(phiCp_, T_, "div(phiCp,T)")
              - fvm::laplacian(kappaFace_, T_, "laplacian(kappaFace,T)")
             ==
                qVol_
              + fvm::Sp(qVolSp_, T_)
              + pcmSu_
              + fvm::Sp(pcmSp_, T_)
              + condSu_
              + fvm::Sp(condSp_, T_)
              + Sfluid_
              + radSu_
              + fvm::Sp(radSp_, T_)
              + shellSu_
              + fvm::Sp(shellSp_, T_)
              + fvc::div(nonOrthoFlux)
              + fvModels().source(rhoC_, T_)
            );
            if (!divIsBounded)
            {
                TEqn -= fvm::Sp(fvc::div(phiCp_), T_);
            }

            TEqn.relax();

            fvConstraints().constrain(TEqn);

            TEqn.solve();

            fvConstraints().constrain(T_);
        }

        if (hasPcm)
        {
            lastMaxDAlpha = updatePcmLiquidFraction();
            if (lastMaxDAlpha < pcmTol_)
            {
                pcmConverged = true;
                break;
            }
            pcmConverged = false;
        }
    }

    if (hasPcm && !pcmConverged)
    {
        WarningInFunction
            << "PCM latent-heat inner loop did not converge within "
            << nPcmLoops << " iterations (maxDAlpha=" << lastMaxDAlpha
            << " > tol=" << pcmTol_ << "). Consider increasing maxIter or "
            << "reducing deltaT." << endl;
    }

    // Optional explicit field relaxation (safe for high-k metals)
    T_.relax();
    T_.correctBoundaryConditions();
    if (hasPcm && mesh.solution().relaxField(T_.name()))
    {
        updatePcmLiquidFraction();
    }

    forAll(shells_, si)
    {
        shells_[si].postUpdate
        (
            T_,
            isSolid_,
            kappaEff_,
            kappaSolid_,
            qr_,
            runTime.writeTime() || runTime.timeIndex() <= 1
        );
    }

    syncFluidThermo();
    updateCondensationDiagnostics();
}


void Foam::solvers::monolithicEnergy::pressureCorrector()
{}


void Foam::solvers::monolithicEnergy::momentumTransportCorrector()
{}


void Foam::solvers::monolithicEnergy::thermophysicalTransportCorrector()
{}


void Foam::solvers::monolithicEnergy::checkConvergence()
{
    if (!conv_.enabled || !addressingReady_ || !mesh.schemes().steady())
    {
        return;
    }

    const label nZones = solidZoneNames_.size();
    const label nMon = max(label(1), nZones);
    if (conv_.zoneTHistory.size() != conv_.window)
    {
        conv_.zoneTHistory.setSize(conv_.window);
        forAll(conv_.zoneTHistory, wi)
        {
            conv_.zoneTHistory[wi].setSize(nMon, 0);
        }
    }

    const scalarField& V = mesh.V().primitiveField();
    const scalarField& TInt = T_.primitiveField();

    scalarField volSum(nMon, 0);
    scalarField tVolSum(nMon, 0);
    if (nZones > 0)
    {
        forAll(TInt, c)
        {
            const label z = solidZoneTag_[c];
            if (z >= 0 && z < nZones)
            {
                volSum[z] += V[c];
                tVolSum[z] += V[c]*TInt[c];
            }
        }
    }
    else
    {
        forAll(TInt, c)
        {
            volSum[0] += V[c];
            tVolSum[0] += V[c]*TInt[c];
        }
    }

    forAll(volSum, z)
    {
        reduce(volSum[z], sumOp<scalar>());
        reduce(tVolSum[z], sumOp<scalar>());
    }

    scalarField& slot = conv_.zoneTHistory[conv_.histPos];
    forAll(slot, z)
    {
        slot[z] = (volSum[z] > vSmall) ? (tVolSum[z]/volSum[z]) : scalar(0);
    }

    conv_.iterCount++;
    conv_.histPos = (conv_.histPos + 1) % conv_.window;
    if (conv_.histFill < conv_.window)
    {
        conv_.histFill++;
    }

    if (conv_.iterCount < conv_.minIter || conv_.histFill < conv_.window)
    {
        return;
    }

    scalar maxSwing = 0;
    for (label z = 0; z < nMon; ++z)
    {
        if (volSum[z] <= vSmall)
        {
            continue;
        }
        scalar tMin = great;
        scalar tMax = -great;
        for (label w = 0; w < conv_.window; ++w)
        {
            const scalar tv = conv_.zoneTHistory[w][z];
            tMin = min(tMin, tv);
            tMax = max(tMax, tv);
        }
        maxSwing = max(maxSwing, tMax - tMin);
    }

    scalar qIn = 0;
    scalar qOut = 0;
    scalar qAbsFlux = 0;
    scalar relBal = 0;
    if (conv_.balanceTol > 0 && nZones > 0)
    {
        const scalarField& qv = qVol_.primitiveField();
        const scalarField& qsp = qVolSp_.primitiveField();
        const scalarField& csu = condSu_.primitiveField();
        const scalarField& csp = condSp_.primitiveField();
        const scalarField& ssu = shellSu_.primitiveField();
        const scalarField& ssp = shellSp_.primitiveField();
        forAll(TInt, c)
        {
            if (isSolid_[c])
            {
                qIn += V[c]*(qv[c] + qsp[c]*TInt[c]);
                qIn += V[c]*(csu[c] + csp[c]*TInt[c]);
                const scalar qSh = V[c]*(ssu[c] + ssp[c]*TInt[c]);
                qOut -= qSh;
                qAbsFlux += mag(qSh);
            }
        }
        reduce(qIn, sumOp<scalar>());

        forAll(fluidViews_, ri)
        {
            const FluidRegionView& fv = fluidViews_[ri];
            const fvMesh& fMesh = runTime.lookupObject<fvMesh>(fv.name);
            const label pi = fv.interfacePatchID;
            if (pi < 0 || fMesh.boundary()[pi].size() == 0)
            {
                continue;
            }
            const volScalarField& fT =
                fMesh.lookupObject<volScalarField>("T");
            const thermophysicalTransportModel& fTTM =
                fMesh.lookupObject<thermophysicalTransportModel>
                (
                    thermophysicalTransportModel::typeName
                );
            const tmp<scalarField> tkEff = fTTM.kappaEff(pi);
            const tmp<scalarField> tSn = fT.boundaryField()[pi].snGrad();
            const scalarField& magSf =
                fMesh.magSf().boundaryField()[pi];
            const scalarField qConv(tkEff()*magSf*tSn());
            qOut += sum(qConv);
            qAbsFlux += sum(mag(qConv));

            if
            (
                wallBoiling_.active
             && wallBoiling_.initialised
             && wallBoiling_.fluidIdx == ri
             && wallBoiling_.qBoilingPtr.valid()
            )
            {
                const scalarField& qBoilP =
                    wallBoiling_.qBoilingPtr->boundaryField()[pi];
                const scalar qB = sum(qBoilP*magSf);
                qOut += qB;
                qAbsFlux += mag(qB);
            }

            if
            (
                fv.radiationActive
             && fMesh.foundObject<volScalarField>(qrName_)
            )
            {
                const volScalarField& qrF =
                    fMesh.lookupObject<volScalarField>(qrName_);
                const scalarField qRad(qrF.boundaryField()[pi]*magSf);
                qOut -= sum(qRad);
                qAbsFlux += sum(mag(qRad));
            }
        }

        const fvBoundaryMesh& bMesh = mesh.boundary();
        forAll(bMesh, pi)
        {
            const fvPatch& fvp = bMesh[pi];
            if (fvp.coupled() || fvp.size() == 0)
            {
                continue;
            }
            const labelUList& fc = fvp.faceCells();
            const scalarField& magSf = mesh.magSf().boundaryField()[pi];
            const scalarField& kP = kappaEff_.boundaryField()[pi];
            const tmp<scalarField> tSn = T_.boundaryField()[pi].snGrad();
            const scalarField& sn = tSn();
            forAll(fc, lf)
            {
                if (isSolid_[fc[lf]])
                {
                    const scalar qExt = -kP[lf]*magSf[lf]*sn[lf];
                    qOut += qExt;
                    qAbsFlux += mag(qExt);
                }
            }
        }

        reduce(qOut, sumOp<scalar>());
        reduce(qAbsFlux, sumOp<scalar>());
        const scalar denom = max(mag(qIn), qAbsFlux);
        if (denom > small)
        {
            relBal = mag(qIn - qOut)/denom;
        }
    }

    const bool tempOk = (maxSwing <= conv_.tempTol);
    const bool balOk = (conv_.balanceTol <= 0 || relBal <= conv_.balanceTol);

    if (tempOk && balOk)
    {
        Info<< typeName << ": converged at time " << runTime.name()
            << " (iter=" << conv_.iterCount
            << ", maxZoneSwing=" << maxSwing << " K <= " << conv_.tempTol
            << " K, relBalance=" << relBal
            << ", Qin=" << qIn << " W, Qout=" << qOut
            << " W): stopping run." << endl;

        Time& mutableTime = const_cast<Time&>(runTime);
        if (conv_.writeFinal)
        {
            mutableTime.writeAndEnd();
        }
        else
        {
            mutableTime.stopAt(Time::stopAtControl::noWriteNow);
        }
    }
}


void Foam::solvers::monolithicEnergy::postSolve()
{
    if (!addressingReady_)
    {
        return;
    }

    vectorField& uFull = U_.primitiveFieldRef();
    uFull = Zero;
    forAll(fluidViews_, ri)
    {
        const FluidRegionView& fv = fluidViews_[ri];
        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
        const volVectorField& fU = fluidMesh.lookupObject<volVectorField>("U");
        const vectorField& uFluid = fU.primitiveField();
        forAll(fv.fluidToFullCell, fc)
        {
            uFull[fv.fluidToFullCell[fc]] = uFluid[fc];
        }
    }

    checkConvergence();
}


// ************************************************************************* //
