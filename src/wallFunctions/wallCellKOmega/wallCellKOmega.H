/*---------------------------------------------------------------------------*\
  Kabuto CFD modules for OpenFOAM-14
  Copyright (C) 2026 Kabuto CFD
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

    The structure follows fv::fixedValueConstraint of OpenFOAM
    (Copyright (C) 2016-2026 OpenFOAM Foundation).

Class
    Foam::fv::wallCellKOmega

Description
    Holds k and omega of the cells next to walls at the values the k-omega
    SST model itself has there on a fine grid, for meshes whose first cell
    centre lies in the buffer layer (y+ ~ 3 to 30), where the model with
    wall functions over-predicts friction and heat transfer.

    For each wall cell the friction velocity is taken from the wall shear
    stress the momentum equation sees,

    \verbatim
        u_tau^2 = (nu + nut_w) |U_c - U_w|_t / y,    y+ = y u_tau/nu
    \endverbatim

    and, where yPlusMin <= y+ <= yPlusMax, the k and omega equations are
    constrained in that cell to

    \verbatim
        k     = k+(y+) u_tau^2
        omega = k+(y+)/nut+(y+) u_tau^2/nu
    \endverbatim

    with k+(y+) and nut+(y+) tabulated from the model's own solution of a
    fully developed channel flow resolved to y+ ~ 1 (two channels, Re_tau
    290 and 1200, their geometric mean; they differ by 7 to 11 % in k+ and
    8 to 15 % in nut+ between y+ 5 and 25). Outside the band the cells are
    left to the wall functions.

    The idea of taking the wall cell's turbulence quantities from the
    model's near-wall solution is that of
    \verbatim
        Kalitzin, G., Medic, G., Iaccarino, G., & Durbin, P. (2005).
        Near-wall behavior of RANS turbulence models and implications for
        wall functions. J. Comput. Phys., 204, 265-291.
    \endverbatim
    The table here is this library's own.

Usage
    system/fvConstraints:
    \verbatim
    wallCells
    {
        type        wallCellKOmega;
        libs        ("libkabutoWallFunctions.so");

        // Optional, defaults shown
        k           k;
        omega       omega;
        yPlusMin    3;
        yPlusMax    30;
    }
    \endverbatim
    For kOmegaSST with nutUSpaldingWallFunction, kqRWallFunction and
    omegaWallFunction on the walls. Not with nutkWallFunction or a wall
    function derived from it, which the constraint refuses: they take the wall
    cell's k for that of a log layer, and k held at the model's own near-wall
    value is lower; in a channel (tutorials/wallCellKOmega/channelBuffer) the
    friction came out 11 % low at y+ 10 and 26 % at y+ 20.

SourceFiles
    wallCellKOmega.C

\*---------------------------------------------------------------------------*/

#ifndef wallCellKOmega_H
#define wallCellKOmega_H

#include "fvConstraint.H"
#include "scalarField.H"
#include "labelList.H"
#include "volFieldsFwd.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class wallCellKOmega Declaration
\*---------------------------------------------------------------------------*/

class wallCellKOmega
:
    public fvConstraint
{
    // Private Data

        word kName_;
        word omegaName_;
        scalar yPlusMin_;
        scalar yPlusMax_;

        //- Have the walls' nut conditions been looked at?
        mutable bool checked_;


    // Private Member Functions

        //- Read the coefficients
        void readCoeffs(const dictionary& dict);

        //- Stop if a wall's nut takes the wall cell's k (nutkWallFunction)
        void checkNut(const volScalarField& nut) const;

        //- The wall cells whose y+ lies in the band, with their k and omega
        void cellValues
        (
            labelList& cells,
            scalarField& k,
            scalarField& omega
        ) const;


public:

    //- Runtime type information
    TypeName("wallCellKOmega");


    // Constructors

        //- Construct from components
        wallCellKOmega
        (
            const word& name,
            const word& modelType,
            const fvMesh& mesh,
            const dictionary& dict
        );

        //- Disallow default bitwise copy construction
        wallCellKOmega(const wallCellKOmega&) = delete;


    //- Destructor
    virtual ~wallCellKOmega()
    {}


    // Member Functions

        //- k+ and nut+ of the table at a y+ (log-log interpolation)
        static void profile(const scalar yPlus, scalar& kPlus, scalar& nutPlus);

        //- Return the list of constrained fields (k and omega)
        virtual wordList constrainedFields() const;

        using fvConstraint::constrain;

        //- Hold k or omega of the wall cells in the band
        virtual bool constrain
        (
            fvMatrix<scalar>& eqn,
            const word& fieldName
        ) const;

        //- Update for mesh motion
        virtual bool movePoints()
        {
            return true;
        }

        //- Update topology using the given map
        virtual void topoChange(const polyTopoChangeMap&)
        {}

        //- Update from another mesh using the given map
        virtual void mapMesh(const polyMeshMap&)
        {}

        //- Redistribute or update using the given distribution map
        virtual void distribute(const polyDistributionMap&)
        {}

        //- Read dictionary
        virtual bool read(const dictionary& dict);


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const wallCellKOmega&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
