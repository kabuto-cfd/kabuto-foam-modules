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

    Derived from solvers::fluid of OpenFOAM
    (Copyright (C) 2022-2026 OpenFOAM Foundation).

Class
    Foam::solvers::monolithicFluid

Description
    Solver module for foamMultiRun used as the fluid-side flow partner of
    solvers::monolithicEnergy in a monolithic conjugate heat transfer (CHT)
    run.

    Inherits Foam::solvers::fluid (compressible momentum, pressure/p_rgh,
    buoyancy, turbulence models, and thermophysical transport) and overrides
    thermophysicalPredictor() as a no-op because the energy equation is solved
    monolithically across fluid and solid on region0 by monolithicEnergy.

Usage
    constant/regionProperties:
    \verbatim
    regions
    (
        fluid       monolithicFluid
        region0     monolithicEnergy
    );
    \endverbatim
    (foamMultiRun loads libmonolithicFluidSolver.so by that name;
    no libs entry is required.)

SourceFiles
    monolithicFluid.C

\*---------------------------------------------------------------------------*/

#ifndef monolithicFluid_H
#define monolithicFluid_H

#include "fluid.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                       Class monolithicFluid Declaration
\*---------------------------------------------------------------------------*/

class monolithicFluid
:
    public fluid
{

public:

    //- Runtime type information
    TypeName("monolithicFluid");


    // Constructors

        //- Construct from region mesh
        monolithicFluid(fvMesh& mesh);

        //- Disallow default bitwise copy construction
        monolithicFluid(const monolithicFluid&) = delete;


    //- Destructor
    virtual ~monolithicFluid();


    // Member Functions

        //- Energy is solved monolithically on region0 by monolithicEnergy
        virtual void thermophysicalPredictor();


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const monolithicFluid&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
