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

    The structure follows the solver module solvers::solid of OpenFOAM
    (Copyright (C) 2022-2026 OpenFOAM Foundation).

Class
    Foam::solvers::monolithicEnergy

Description
    Solver module for foamMultiRun that solves the conjugate heat transfer
    (CHT) temperature equation monolithically across fluid and solid cells
    on the single full mesh (region0) in one linear system:

        ddt(rhoC, T) + div(phiCp, T) - laplacian(kappaFace, T)
      = qVol + Sfluid + div(nonOrthoFlux) + fvModels

    Features:
      - Exact series thermal conductance Gf at solid-fluid interfaces (serial
        and MPI processor-crossing) with optional contact resistance Rc.
      - Isotropic scalar kappa or orthotropic diagonal Kappa (kx ky kz) per
        solid cellZone (normal projection kappa_n = n.(K.n), harmonic mean
        across solid-solid interfaces, and explicit tangential cross-diffusion
        on non-axis-aligned faces).
      - Optional interfacial contact resistance [m^2 K / W] via
        uniformContactResistance, contactResistance (by faceZone), or
        zonePairContactResistance (by cellZone pairs, serial and MPI).
      - Masked explicit non-orthogonal flux at solid-fluid, contact-resistance,
        and high-contrast material interfaces.
      - Lightweight monolithicThermophysicalTransport adapter registered on
        region0 so standard externalTemperature BC and wallHeatFlux FO work
        unmodified on both fluid and solid walls.

Usage
    constant/regionProperties:
    \verbatim
    regions
    (
        fluid       monolithicFluid
        region0     monolithicEnergy
    );
    \endverbatim
    (foamMultiRun loads libmonolithicEnergySolver.so by that name;
    no libs entry is required.)

    constant/solidProperties:
    \table
        Property                 | Description                  | Req | Default
        fluidRegion              | Fluid sub-mesh region name   | no  | fluid
        interfacePatch           | Fluid interface patch | no  | fluid_to_solid
        solidZones               | Solid cellZone names         | yes |
        default                  | Default kappa/Kappa, rho, Cv | yes |
        zones                    | Per-zone kappa/Kappa, Q or q | no  |
        uniformContactResistance | Uniform solid-fluid Rc       | no  | 0
        contactResistance        | Dict: faceZone -> Rc         | no  |
        zonePairContactResistance| Dict: zoneA, zoneB, Rc       | no  |
        includeKineticEnergy     | Include -div(phi, K) source  | no  | true
        includeBuoyancyWork      | Include rho*(U & g) source   | no  | true
        interfaceNonOrthoMask    | Mask interface non-ortho     | no  | true
        kappaJumpMaskRatio       | Solid kappa ratio for mask   | no  | 10
        nonOrthoLimit            | Non-ortho flux cap (<0 off)  | no  | 0.5
        qrName                   | Fluid radiation flux field   | no  | qr
        qrRelax                  | Interface qr relaxation      | no  | 1
        radLinearizationEmissivity| Implicit 4*e*sigma*T^3 stab | no  | 0.5
        shells                   | Dict of 0-thickness shells   | no  |
    \endtable

    Important fvSchemes / fvSolution settings on region0:
    \verbatim
    laplacianSchemes
    {
        laplacian(kappaFace,T)  Gauss linear uncorrected;
    }
    solvers
    {
        T
        {
            solver          PBiCGStab;
            preconditioner
            {
                preconditioner  GAMG;
                smoother        DILUGaussSeidel;
            }
            tolerance       1e-8;
            relTol          0.01;
        }
    }
    relaxationFactors
    {
        // Never use Patankar implicit relax < 1 on high-k metals
        equations { T 1.0; }
        // Optional explicit relaxation for strong buoyancy:
        // fields { T 0.7; }
    }
    \endverbatim

SourceFiles
    monolithicEnergy.C
    monolithicEnergyAddressing.C
    monolithicEnergyCoefficients.C
    monolithicEnergyRadiation.C
    monolithicShellRegion.C
    monolithicThermophysicalTransport.C
    monolithicInterfaceMath.H
    monolithicShellMath.H

\*---------------------------------------------------------------------------*/

#ifndef monolithicEnergy_H
#define monolithicEnergy_H

#include "solver.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "Function1.H"
#include "radiationModel.H"
#include "monolithicThermophysicalTransport.H"
#include "monolithicShellRegion.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                       Class monolithicEnergy Declaration
\*---------------------------------------------------------------------------*/

class monolithicEnergy
:
    public solver
{
    // Private Types

        //- Internal solid-fluid interface face record
        struct InterfaceFace
        {
            label fullFacei;
            label fluidLocalFacei;
            label fluidCelli;
            label solidCelli;
            scalar deltaF;
            scalar deltaS;
            scalar kappaSNormal;
            scalar Rc;
            bool fluidIsOwner;
        };

        //- Internal solid-solid face with non-zero contact resistance
        struct SolidContactFace
        {
            label fullFacei;
            scalar deltaOwn;
            scalar deltaNei;
            scalar kappaOwnNormal;
            scalar kappaNeiNormal;
            scalar Rc;
        };

        //- Internal anisotropic solid face needing tangential cross-diffusion
        struct AnisoCrossFace
        {
            label fullFacei;
            vector tK;
        };

        //- Coupled (processor) solid-fluid interface face record
        struct ProcInterfaceFace
        {
            label patchi;
            label localFacei;
            label fullFacei;
            label bfi;
            label ownerCelli;
            label fluidLocalFacei;
            scalar deltaF;
            scalar deltaS;
            scalar kappaSNormal;
            scalar Rc;
            bool ownerIsFluid;
        };

        //- Coupled (processor) solid-solid face record
        struct ProcSolidFace
        {
            label patchi;
            label localFacei;
            label ownerCelli;
            scalar kappaOwnNormal;
            scalar kappaNeiNormal;
            scalar deltaOwn;
            scalar deltaNei;
            scalar Rc;
            vector tK;
        };

        //- Contact resistance specification between two cellZone tags
        struct ZonePairRc
        {
            label tagA;
            label tagB;
            scalar Rc;
        };

        //- Per-zone time-varying volumetric or total power heat source
        struct ZoneHeatSource
        {
            label zoneID;
            scalar Vtot;
            bool isTotalPower;
            autoPtr<Function1<scalar>> func;
        };

        //- Per-zone temperature-dependent conductivity, heat capacity, or
        //  temperature-dependent heat source QofT(T) / qofT(T)
        struct ZoneTempProperty
        {
            label zoneID;
            bool isDefault;
            symmTensor kappaBase;
            autoPtr<Function1<scalar>> kappaFunc;
            bool kappaIsMultiplier;
            scalar rho;
            autoPtr<Function1<scalar>> CvFunc;
            scalar Vtot;
            bool qTempIsTotalPower;
            autoPtr<Function1<scalar>> qTempFunc;
        };


        //- Per-zone solid PCM phase-change specification (Level 1)
        struct ZonePcm
        {
            label zoneID;
            scalar rho;
            scalar CvSolid;
            scalar CvLiquid;
            symmTensor kappaSolid;
            symmTensor kappaLiquid;
            scalar L;
            scalar Tsolidus;
            scalar Tliquidus;
            scalar relax;
            label maxIter;
            scalar tol;
        };

        //- Wall condensation & moist-air dew-point model state (Level 2A)
        struct CondensationModel
        {
            bool active;
            bool initialised;
            word fluidRegionName;
            label fluidIdx;
            scalar YvInlet;
            scalar Sc;
            scalar Sct;
            scalar hfg;
            scalar pRef;
            scalar relax;
            wordList extraPatches;
            autoPtr<volScalarField> YvPtr;
            autoPtr<volScalarField> TdewPtr;
            autoPtr<volScalarField> RHPtr;
            autoPtr<volScalarField> mDotCondPtr;
            scalarField qCondIface;
            scalarField qCondProcIface;
            List<scalarField> qCondExtraPatch;
            scalar lastTotalQCond;
        };

        //- Wall subcooled nucleate boiling model state (Level 2B, Rohsenow)
        struct WallBoilingModel
        {
            bool active;
            bool initialised;
            word fluidRegionName;
            label fluidIdx;
            scalar Tsat;
            scalar hfg;
            scalar rhoV;
            scalar sigma;
            scalar Csf;
            scalar nExp;
            scalar gMag;
            scalar suppression;
            scalar qCHF;
            scalar relax;
            autoPtr<volScalarField> qBoilingPtr;
            scalarField hBoilIface;
            scalarField hBoilProcIface;
        };

        //- Per-fluid-region addressing, interface records, and radiation state
        struct FluidRegionView
        {
            word name;
            word interfacePatchName;
            label interfacePatchID;
            labelList fluidToFullCell;
            labelList fluidToFullFace;
            boolList fluidFaceFlipped;
            labelList fullToFluidIface;
            List<InterfaceFace> ifaceFaces;
            List<ProcInterfaceFace> procIfaceFaces;
            autoPtr<radiationModel> radiationPtr;
            bool radiationChecked;
            bool radiationActive;
            bool qrIfaceInitialised;
            scalarField qrIface;
        };


        //- Steady-state automatic convergence stop control
        struct ConvergenceControl
        {
            bool enabled;
            label minIter;
            label window;
            scalar tempTol;
            scalar balanceTol;
            bool writeFinal;
            label iterCount;
            label histPos;
            label histFill;
            List<scalarField> zoneTHistory;
        };


    // Private Data

        scalar maxDeltaT_;

        IOdictionary solidProperties_;
        wordList fluidRegionNames_;
        word interfacePatchName_;
        bool includeKineticEnergy_;
        bool includeBuoyancyWork_;
        bool interfaceNonOrthoMask_;
        scalar kappaJumpMaskRatio_;
        scalar nonOrthoLimit_;
        word qrName_;
        scalar qrRelax_;
        scalar radLinearizationEmissivity_;

        volScalarField T_;
        volVectorField U_;
        volScalarField kappaEff_;
        volScalarField rhoC_;
        volScalarField qVol_;
        volScalarField qVolSp_;
        volScalarField pcmSu_;
        volScalarField pcmSp_;
        volScalarField condSu_;
        volScalarField condSp_;
        volScalarField Sfluid_;
        volScalarField qr_;
        volScalarField radSu_;
        volScalarField radSp_;
        volScalarField shellSu_;
        volScalarField shellSp_;
        surfaceScalarField phi_;
        surfaceScalarField phiCp_;
        surfaceScalarField kappaFace_;

        autoPtr<monolithicThermophysicalTransport> ttmAdapter_;
        bool rhoCInitialised_;
        PtrList<monolithicShellRegion> shells_;
        PtrList<FluidRegionView> fluidViews_;

        boolList isSolid_;
        labelList cellFluidRegion_;
        symmTensorField kappaSolid_;
        scalarField rhoCSolid_;
        boolList hasCustomKappa_;
        boolList hasCustomCv_;
        labelList solidZoneTag_;
        wordList solidZoneNames_;
        bool hasAnisoSolid_;
        bool hasTempDepKappa_;
        bool hasTempDepRhoC_;
        PtrList<ZoneHeatSource> heatSources_;
        PtrList<ZoneTempProperty> tempProps_;
        PtrList<ZonePcm> pcmZones_;
        autoPtr<volScalarField> alphaLPtr_;
        scalarField alphaPrevStep_;
        scalarField alphaOldOld_;
        scalar pcmDeltaTOld_;
        bool pcmHasOldOld_;
        label pcmCurTimeIndex_;
        label pcmMaxIter_;
        scalar pcmTol_;
        CondensationModel condensation_;
        WallBoilingModel wallBoiling_;
        ConvergenceControl conv_;

        bool addressingReady_;

        List<SolidContactFace> solidContactFaces_;
        List<AnisoCrossFace> anisoCrossFaces_;
        List<ProcSolidFace> procSolidFaces_;
        List<ZonePairRc> zonePairRcs_;

        boolList nonOrthoMask_;
        boolList nonOrthoMaskBoundary_;


    // Private Member Functions

        //- Find or append a solid zone tag in a list
        static label getOrAddZoneTag
        (
            DynamicList<word>& tagNames,
            const word& zName
        );

        //- Look up zone tag (-(ri+1) for fluid ri, -1000000 if unknown)
        label findZoneTag(const word& zName) const;

        //- Look up contact resistance for a pair of zone tags
        scalar lookupPairRc(const label tagA, const label tagB) const;

        //- Read global labelIOList from constant/ during parallel runs
        labelList readGlobalLabelList
        (
            const word& name,
            const word& regionName
        ) const;

        //- Build fluid <-> region0 addressing and precompute interface records
        void initAddressing();

        //- Discover or construct OpenFOAM radiationModel on fluidMesh
        void initRadiation();

        //- Run radiationModel::correct() and map volumetric/interface qr terms
        void updateRadiation();

        //- Evaluate temperature-dependent kappa(T) and Cv(T) into solid fields
        void updateSolidProperties();

        //- Refresh cached normal/tangential solid kappa on interface/contact
        //  faces (called after T-dependent or PCM property changes)
        void refreshInterfaceSolidKappa();

        //- Evaluate time- and temperature-dependent heat sources into qVol_
        void updateHeatSources();

        //- Refresh kappaEff_, kappaFace_, phi_, phiCp_, and Sfluid_
        void updateCoefficients();

        //- Assemble Voller-Swaminathan PCM latent sources and phase properties
        void assemblePcmSources
        (
            const scalarField& alphaOld,
            const scalarField& alphaOldOld,
            const scalar c0,
            const scalar c1,
            const scalar c2
        );

        //- Update PCM liquid fraction alphaL from solved T and return max diff
        scalar updatePcmLiquidFraction();

        //- Initialise Level 2 condensation and wall boiling models lazily
        void initPhaseChangeModels();

        //- Solve water-vapour transport and couple wall condensation latent
        //  heat flux into condSu_ / condSp_
        void updateCondensation();

        //- Refresh Tdew and RH diagnostics using current fluid temperature
        void updateCondensationDiagnostics();

        //- Evaluate Rohsenow wall nucleate boiling conductance and update
        //  interface kappaFace_
        void updateWallBoiling();

        //- Compute interface-aware cell gradient of T (avoids fluid-solid
        //  stencil pollution across high-contrast material interfaces)
        tmp<volVectorField> computeInterfaceAwareGradT() const;

        //- Synchronise T, Tw, he, and thermo properties back to fluid region
        void syncFluidThermo();

        //- Monitor steady-state zone temperatures and heat balance; stop
        //  cleanly via writeAndEnd() once within tolerances
        void checkConvergence();


protected:

    // Protected Member Functions

        //- Return true if the solver's dependencies have been modified
        virtual bool dependenciesModified() const;

        //- Read controls
        virtual bool read();


public:

    //- Runtime type information
    TypeName("monolithicEnergy");


    // Constructors

        //- Construct from region mesh
        monolithicEnergy(fvMesh& mesh);

        //- Disallow default bitwise copy construction
        monolithicEnergy(const monolithicEnergy&) = delete;


    //- Destructor
    virtual ~monolithicEnergy();


    // Member Functions

        virtual scalar maxDeltaT() const;
        virtual void preSolve();
        virtual void moveMesh();
        virtual void motionCorrector();
        virtual void prePredictor();
        virtual void momentumTransportPredictor();
        virtual void thermophysicalTransportPredictor();
        virtual void momentumPredictor();
        virtual void thermophysicalPredictor();
        virtual void pressureCorrector();
        virtual void momentumTransportCorrector();
        virtual void thermophysicalTransportCorrector();
        virtual void postSolve();


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const monolithicEnergy&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
