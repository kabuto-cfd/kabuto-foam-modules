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

    Solid-fluid interfaces are internal (or processor-coupled) faces of
    region0 with exact series thermal conductance

        Gf = 1 / (deltaF/kappaEff_f,w + deltaS/kappa_s + Rc)

    encoded into kappaFace = Gf / nonOrthDeltaCoeffs, while solid-solid
    interfaces use distance-weighted harmonic conductivity and explicit
    non-orthogonal flux is masked to zero on solid-fluid and high-contrast
    interfaces.

    After solving T, the fluid region's temperature, interface wall
    temperature, enthalpy (he), and thermophysical properties (rho, Cp, mu,
    kappa) are synchronised so momentum, buoyancy (p_rgh), and turbulence
    wall functions (alphatWallFunction) stay tightly coupled.

    Registers a lightweight thermophysicalTransportModel adapter on region0
    so standard boundary conditions (externalTemperature) and function
    objects (wallHeatFlux) operate unmodified on both fluid and solid walls.

Usage
    constant/regionProperties:
    \verbatim
    regions
    (
        fluid       monolithicFluid
        region0     monolithicEnergy
    );
    \endverbatim
    (foamMultiRun loads libmonolithicEnergySolver.so by that name; no libs entry.)

    constant/solidProperties:
    \table
        Property                  | Description                                    | Req'd | Default
        fluidRegion               | Name of the fluid sub-mesh region              | no    | fluid
        interfacePatch            | Fluid patch name for the solid-fluid interface | no    | fluid_to_solid
        solidZones                | List of cellZone names belonging to solids     | yes   |
        default                   | Sub-dictionary with kappa (and optional rho, Cv)| yes  |
        zones                     | Optional per-zone kappa, rho, Cv, Q [W] or q [W/m^3] | no |
        uniformContactResistance  | Optional uniform contact resistance [m^2 K/W]  | no    | 0
        includeKineticEnergy      | Include -div(phi, K) fluid source term         | no    | true
        includeBuoyancyWork       | Include rho*(U & g) fluid source term          | no    | true
        interfaceNonOrthoMask     | Mask explicit non-ortho flux at interfaces     | no    | true
        kappaJumpMaskRatio        | Solid-solid kappa ratio triggering mask        | no    | 10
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
        equations { T 1.0; }        // never use Patankar implicit relax < 1 on high-k metals
        // fields { T 0.7; }        // optional explicit relaxation for strong buoyancy
    }
    \endverbatim

SourceFiles
    monolithicEnergy.C
    monolithicInterfaceMath.H

\*---------------------------------------------------------------------------*/

#ifndef monolithicEnergy_H
#define monolithicEnergy_H

#include "solver.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "thermophysicalTransportModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
              Class monolithicThermophysicalTransport Declaration
\*---------------------------------------------------------------------------*/

class monolithicThermophysicalTransport
:
    public thermophysicalTransportModel
{
    const volScalarField& T_;
    const volScalarField& kappaEff_;

public:

    monolithicThermophysicalTransport
    (
        const fvMesh& mesh,
        const volScalarField& T,
        const volScalarField& kappaEff
    );

    virtual ~monolithicThermophysicalTransport()
    {}

    virtual bool read()
    {
        return thermophysicalTransportModel::read();
    }

    virtual tmp<volScalarField> kappaEff() const;
    virtual tmp<scalarField> kappaEff(const label patchi) const;
    virtual tmp<surfaceScalarField> q() const;
    virtual tmp<scalarField> q(const label patchi) const;
    virtual tmp<scalarField> qCorr(const label patchi) const;
    virtual tmp<fvScalarMatrix> divq(volScalarField& he) const;
    virtual void predict() {}
};


/*---------------------------------------------------------------------------*\
                       Class monolithicEnergy Declaration
\*---------------------------------------------------------------------------*/

class monolithicEnergy
:
    public solver
{
    // Private Data

        scalar maxDeltaT_;

        IOdictionary solidProperties_;
        word fluidRegionName_;
        word interfacePatchName_;
        bool includeKineticEnergy_;
        bool includeBuoyancyWork_;
        bool interfaceNonOrthoMask_;
        scalar kappaJumpMaskRatio_;

        volScalarField T_;
        volVectorField U_;
        volScalarField kappaEff_;
        volScalarField rhoC_;
        volScalarField qVol_;
        volScalarField Sfluid_;
        surfaceScalarField phi_;
        surfaceScalarField phiCp_;
        surfaceScalarField kappaFace_;

        autoPtr<monolithicThermophysicalTransport> ttmAdapter_;

        boolList isSolid_;
        scalarField kappaSolid_;
        scalarField rhoCSolid_;

        bool addressingReady_;
        label fluidInterfacePatchID_;
        labelList fluidToFullCell_;          // local fluidCell -> local fullCell
        labelList fullToFluidCell_;          // local fullCell -> local fluidCell (-1 if solid)
        labelList fluidToFullFace_;          // local fluidFace -> local fullFace
        boolList fluidFaceFlipped_;          // true if fluid face normal opposes full face
        labelList fullToFluidIface_;         // local fullFace -> local face on fluid interface patch

        struct InterfaceFace
        {
            label fullFacei;
            label fluidLocalFacei;
            label fluidCelli;
            label solidCelli;
            scalar deltaF;
            scalar deltaS;
            scalar Rc;
            bool fluidIsOwner;
        };
        List<InterfaceFace> ifaceFaces_;

        //- Solid-fluid interface faces sitting on coupled (processor) boundaries of region0
        struct ProcInterfaceFace
        {
            label patchi;
            label localFacei;
            label fullFacei;
            label bfi;              // fullFacei - mesh.nInternalFaces()
            label ownerCelli;       // local cell in fullMesh
            label fluidLocalFacei;  // valid (>= 0) when ownerIsFluid == true
            scalar deltaF;
            scalar deltaS;
            scalar kappaS;          // solid thermal conductivity (local or swapped)
            scalar Rc;
            bool ownerIsFluid;
        };
        List<ProcInterfaceFace> procIfaceFaces_;

        //- Solid-solid faces sitting on coupled (processor) boundaries
        struct ProcSolidFace
        {
            label patchi;
            label localFacei;
            label ownerCelli;
            scalar kappaNei;
        };
        List<ProcSolidFace> procSolidFaces_;

        boolList nonOrthoMask_;             // size nInternalFaces
        boolList nonOrthoMaskBoundary_;     // size nFaces - nInternalFaces


    // Private Member Functions

        void initAddressing();
        void updateCoefficients();
        void syncFluidThermo();


protected:

    // Protected Member Functions

        virtual bool dependenciesModified() const;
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
