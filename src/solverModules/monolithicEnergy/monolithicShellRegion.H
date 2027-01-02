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

Class
    Foam::solvers::monolithicShellRegion

Description
    Single- or multi-layer zero-thickness thin-shell thermal conduction model
    coupled to solvers::monolithicEnergy on region0.

    Supports both exterior boundary shells (`patch`: e.g. thin stainless-steel
    vessel wall + outer insulation + external convection/radiation/fixed T/flux)
    and internal 0-thickness baffles (`faceZone`: e.g. multi-layer PCB or
    thermal spreader separating two 3D sides).

    For each layer l in [0, L-1] and face i in [0, N-1]:

        d_l * rho_l * Cv_l * A_i * dTs_{l,i}/dt
      - sum_{j} (kPar_l * d_l * gamma_ij) * (Ts_{l,j} - Ts_{l,i})
      - G_{l,l-1,i} * (Ts_{l-1,i} - Ts_{l,i})
      - G_{l,l+1,i} * (Ts_{l+1,i} - Ts_{l,i})
      = Q_{l,i}
      + (l == 0 ? G_{1,i}*(T_{1,i} - Ts_{0,i}) : 0)
      + (l == L-1 ? G_{2,i}*(T_{2,i} - Ts_{L-1,i}) + Q_{ext,i} : 0)
      + sum_{e in edgeFixedT} (kPar_l * d_l * gGeo_{i,e}) * (T_edge - Ts_{l,i})

    Outer boundary conditions on `patch` shells (`outerBC` keyword):
      - convection (default): `h`, `Ta`, plus optional `emissivity` and `Trad`
        (all Function1<scalar> or constants; `h 0` + `emissivity 0` = adiabatic)
      - adiabatic: zero heat flux on outermost skin
      - fixedTemperature: prescribed `TExt` (Function1<scalar> [K]) on outer
        skin
      - fixedFlux: prescribed `qExt` [W/m^2] or `QExt` [W] (Function1<scalar>,
        positive into shell) on outer skin

SourceFiles
    monolithicShellRegion.C

\*---------------------------------------------------------------------------*/

#ifndef monolithicShellRegion_H
#define monolithicShellRegion_H

#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "IOField.H"
#include "Function1.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                    Class monolithicShellRegion Declaration
\*---------------------------------------------------------------------------*/

class monolithicShellRegion
{
    // Private Types

        //- Outer boundary condition mode for boundary-patch shells
        enum OuterBCType
        {
            OUTER_CONVECTION,
            OUTER_ADIABATIC,
            OUTER_FIXED_TEMPERATURE,
            OUTER_FIXED_FLUX
        };

        //- Properties of one through-thickness shell layer (0 = inner/owner)
        struct ShellLayer
        {
            word name;
            scalar thickness;
            scalar kappa;
            scalar kappaNormal;
            scalar rho;
            scalar Cv;
            scalar RcInner;
            autoPtr<Function1<scalar>> QFunc;
            bool isTotalPower;
        };

        //- Purely geometric in-plane link between two local shell faces
        //  (layer conductance = layer.kappa * layer.thickness * geoFactor)
        struct ShellLink
        {
            label faceA;
            label faceB;
            scalar geoFactor;
        };

        //- Purely geometric processor-crossing in-plane link
        struct HaloLink
        {
            label localFace;
            label haloIndex;
            scalar geoFactor;
        };

        //- Non-owner processor boundary face coupled to a remote shell face
        struct RemoteCoupledSide
        {
            label patchi;
            label localFacei;
            label bfi;
            label ownerCelli;
            scalar area;
            scalar deltaOwn;
            bool flipped;
        };


    // Private Data

        const fvMesh& mesh_;
        word name_;
        bool isPatch_;
        label patchID_;
        label faceZoneID_;

        PtrList<ShellLayer> layers_;
        scalar RcOuter_;

        OuterBCType outerBCType_;
        autoPtr<Function1<scalar>> hExtFunc_;
        autoPtr<Function1<scalar>> TaExtFunc_;
        scalar emissivityExt_;
        autoPtr<Function1<scalar>> TradExtFunc_;
        autoPtr<Function1<scalar>> TExtFunc_;
        autoPtr<Function1<scalar>> qExtFunc_;
        bool qExtIsTotalPower_;

        scalar relTol_;
        scalar absTol_;
        label maxIter_;

        scalar Atot_;
        HashTable<scalar> edgeFixedT_;

        //- Local shell faces owned by this rank
        labelList meshFaces_;
        boolList faceFlipped_;
        boolList isProcOwned_;
        labelList procPatchID_;
        labelList procLocalFace_;
        labelList procBfi_;
        scalarField area_;
        scalarField deltaOwn_;
        scalarField deltaNei_;

        //- Processor faces where the remote lower-rank proc owns the shell face
        List<RemoteCoupledSide> remoteSides_;

        //- Global MPI collective guards (identical across all ranks)
        bool hasAnyProcBaffle_;
        bool hasAnyHalo_;

        //- Persistent per-layer temperature state (shellT_<name>[_<layer>])
        PtrList<IOField<scalar>> layerT_;
        //- Repartition-safe reconstructed surfaceScalarField state
        PtrList<surfaceScalarField> layerFaceT_;
        //- Flattened state vectors of size nLayers * nFaces: idx = ell*n + i
        scalarField Ts_;
        scalarField TsOld_;
        scalarField TsOldOld_;
        scalarField ToutExt_;
        scalar deltaTOld_;
        bool hasOldOld_;
        label curTimeIndex_;

        //- Purely geometric in-plane edge topology
        List<ShellLink> localLinks_;
        List<HaloLink> haloLinks_;
        List<labelList> sendFaces_;
        labelList recvCounts_;
        labelList haloOffsets_;
        label nHalo_;

        //- Perimeter fixed-temperature edge geometric factors
        scalarField edgeGeo_;
        scalarField edgeGeoT_;

        //- Precomputed interlayer conductances [W/K]: (nLayers-1) * nFaces
        scalarField Ginter_;

        //- Cached side conductances, temperatures, and sources from last solve
        scalarField G1_;
        scalarField G2_;
        scalarField T1_;
        scalarField T2_;
        scalarField QextFace_;
        scalarField Qface_;


    // Private Member Functions

        //- Parse a single layer dictionary into a ShellLayer struct
        ShellLayer* parseLayer
        (
            const dictionary& lDict,
            const word& defaultName
        ) const;

        //- Read outer boundary condition settings for patch shells
        void readOuterBC(const dictionary& dict);

        //- Build local shell face list and MPI processor ownership
        void buildFaces();

        //- Build purely geometric local and MPI processor-crossing edge links
        void buildEdgeTopology();

        //- Precompute through-thickness interlayer conductances Ginter_
        void buildInterlayerConductances();

        //- Sync flattened Ts_ into persisted IOFields layerT_ & layerFaceT_
        void syncLayerIOFields();

        //- Exchange multi-layer halo vector values across MPI ranks
        void exchangeHalo
        (
            const scalarField& localVec,
            scalarField& haloVals
        ) const;

        //- Compute cell-side conductivity normal to face fi
        scalar cellNormalKappa
        (
            const label celli,
            const vector& unitNormal,
            const boolList& isSolid,
            const scalarField& kappaEff,
            const symmTensorField& kappaSolid
        ) const;

        //- Assemble side conductances G1, G2, adjacent T1, T2, and heat sources
        void updateSideCoupling
        (
            const volScalarField& T,
            const boolList& isSolid,
            const volScalarField& kappaEff,
            const symmTensorField& kappaSolid,
            const volScalarField& qr,
            scalarField& remoteG,
            scalarField& remoteT
        );

        //- Evaluate outer patch BC (convection+rad, fixedT, fixedFlux) into
        //  G2_, T2_, and QextFace_ using current ToutExt_
        void updateOuterPatchBC();

        //- Solve SPD multi-layer shell linear system with Jacobi-PCG
        void solveLinearSystem
        (
            const scalarField& diag,
            const scalarField& rhs
        );

        //- Advance time history if needed and solve Ts_ for current 3D T
        void solveShell
        (
            const volScalarField& T,
            const boolList& isSolid,
            const volScalarField& kappaEff,
            const symmTensorField& kappaSolid,
            const volScalarField& qr
        );


public:

    // Constructors

        //- Construct from mesh, shell name, dictionary, and initial T field
        monolithicShellRegion
        (
            const fvMesh& mesh,
            const word& name,
            const dictionary& dict,
            const volScalarField& T
        );

        //- Disallow default bitwise copy construction
        monolithicShellRegion(const monolithicShellRegion&) = delete;


    //- Destructor
    ~monolithicShellRegion();


    // Member Functions

        //- Return shell name
        const word& name() const
        {
            return name_;
        }

        //- Return number of through-thickness layers
        label nLayers() const
        {
            return layers_.size();
        }

        //- Return true if attached to a boundary patch (false for faceZone)
        bool isPatch() const
        {
            return isPatch_;
        }

        //- Return boundary patch index (-1 for faceZone shells)
        label patchID() const
        {
            return patchID_;
        }

        //- Mark internal and coupled boundary faces belonging to a faceZone
        //  shell so 3D conduction and non-ortho flux are decoupled across it
        void markDecoupledFaces
        (
            boolList& internalMask,
            boolList& boundaryMask
        ) const;

        //- Zero kappaFace on decoupled faceZone shell faces
        void zeroDecoupledKappa(surfaceScalarField& kappaFace) const;

        //- Solve shell temperature equation and accumulate Robin source
        //  contributions (shellSu, shellSp) into 3D region0 cells
        void solveAndCouple
        (
            const volScalarField& T,
            const boolList& isSolid,
            const volScalarField& kappaEff,
            const symmTensorField& kappaSolid,
            const volScalarField& qr,
            volScalarField& shellSu,
            volScalarField& shellSp
        );

        //- Re-solve shell with updated T, update inner wall temperatures on
        //  patch shells, and log temperature and heat balance summary
        void postUpdate
        (
            volScalarField& T,
            const boolList& isSolid,
            const volScalarField& kappaEff,
            const symmTensorField& kappaSolid,
            const volScalarField& qr,
            const bool logSummary
        );

        //- Return inner wall skin temperatures on patch faces (patch shells)
        tmp<scalarField> patchInnerTemperatures
        (
            const volScalarField& T,
            const boolList& isSolid,
            const volScalarField& kappaEff,
            const symmTensorField& kappaSolid
        ) const;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const monolithicShellRegion&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
