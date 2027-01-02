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
    Zero-thickness thin-shell thermal conduction model coupled to
    solvers::monolithicEnergy on region0.

    Solves the 2D surface finite-volume energy equation along a boundary
    patch (e.g. thin sheet-metal enclosure wall or heat spreader) or an
    internal faceZone (e.g. 0-thickness thin baffle or flexible PCB):

        d * rho * Cv * A_i * dTs_i/dt
      - sum_{j} G_ij * (Ts_j - Ts_i)
      = Q_i
      + G_1,i * (T_1,i - Ts_i)
      + G_2,i * (T_2,i - Ts_i)
      + sum_{e in edgeFixedT} g_{i,e} * (T_edge - Ts_i)

    Features:
      - In-plane conduction around arbitrary curved/folded 3D polyhedral
        faces and T-junctions (star-mesh transform).
      - Through-thickness half-thickness series resistance d/(2*kappaNormal)
        and optional contact resistance Rc on each coupled side.
      - Transient shell thermal capacitance (Euler and BDF2 backward) and
        time-varying Function1<scalar> Q(t) [W] or q(t) [W/m^2].
      - Optional external convective cooling (h, Ta) on patch shells.
      - Optional fixed-temperature perimeter edges (edgeFixedT subDict).
      - Full MPI parallel support via processor-edge matching and Jacobi-PCG.
      - Persistent IOField<scalar> (shellT_<name>) for restart and inspection.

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

        //- Local in-plane conductance link between two shell faces on this rank
        struct ShellLink
        {
            label faceA;
            label faceB;
            scalar conductance;
        };

        //- Processor-crossing in-plane conductance link to a remote shell face
        struct HaloLink
        {
            label localFace;
            label haloIndex;
            scalar conductance;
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
        };


    // Private Data

        const fvMesh& mesh_;
        word name_;
        bool isPatch_;
        label patchID_;
        label faceZoneID_;

        scalar thickness_;
        scalar kappa_;
        scalar kappaNormal_;
        scalar rho_;
        scalar Cv_;
        scalar hExt_;
        scalar TaExt_;
        scalar Rc_;
        scalar relTol_;
        scalar absTol_;
        label maxIter_;

        autoPtr<Function1<scalar>> QFunc_;
        bool isTotalPower_;
        scalar Atot_;
        HashTable<scalar> edgeFixedT_;

        //- Local shell faces owned by this rank
        labelList meshFaces_;
        boolList isProcOwned_;
        labelList procPatchID_;
        labelList procLocalFace_;
        labelList procBfi_;
        scalarField area_;
        scalarField deltaOwn_;
        scalarField deltaNei_;

        //- Processor faces where the remote lower-rank proc owns the shell face
        List<RemoteCoupledSide> remoteSides_;

        //- Shell temperature state (persisted for restart and post-processing)
        IOField<scalar> Ts_;
        scalarField TsOld_;
        scalarField TsOldOld_;
        scalar deltaTOld_;
        bool hasOldOld_;
        label curTimeIndex_;

        //- In-plane edge topology
        List<ShellLink> localLinks_;
        List<HaloLink> haloLinks_;
        List<labelList> sendFaces_;
        labelList recvCounts_;
        labelList haloOffsets_;
        label nHalo_;

        //- Perimeter fixed-temperature edge conductances
        scalarField edgeG_;
        scalarField edgeGT_;

        //- Cached side conductances and temperatures from latest solve
        scalarField G1_;
        scalarField G2_;
        scalarField T1_;
        scalarField T2_;
        scalarField Qface_;


    // Private Member Functions

        //- Build local shell face list and MPI processor ownership
        void buildFaces();

        //- Build local and MPI processor-crossing in-plane edge links
        void buildEdgeTopology();

        //- Exchange halo vector values across MPI ranks for PCG matvec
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
            const vectorField& kappaSolidVec
        ) const;

        //- Assemble side conductances G1, G2 and adjacent cell T1, T2
        void updateSideCoupling
        (
            const volScalarField& T,
            const boolList& isSolid,
            const volScalarField& kappaEff,
            const vectorField& kappaSolidVec,
            scalarField& remoteG,
            scalarField& remoteT
        );

        //- Solve SPD 2D shell linear system with Jacobi-preconditioned CG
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
            const vectorField& kappaSolidVec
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
            const vectorField& kappaSolidVec,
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
            const vectorField& kappaSolidVec,
            const bool logSummary
        );

        //- Return inner wall skin temperatures on patch faces (patch shells)
        tmp<scalarField> patchInnerTemperatures
        (
            const volScalarField& T,
            const boolList& isSolid,
            const volScalarField& kappaEff,
            const vectorField& kappaSolidVec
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
