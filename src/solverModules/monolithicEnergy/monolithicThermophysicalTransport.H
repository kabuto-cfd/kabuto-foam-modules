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
    Foam::solvers::monolithicThermophysicalTransport

Description
    Lightweight thermophysicalTransportModel adapter registered on region0
    by solvers::monolithicEnergy so standard boundary conditions
    (externalTemperature) and function objects (wallHeatFlux) operate
    unmodified on both fluid and solid walls of a monolithic CHT mesh.

SourceFiles
    monolithicThermophysicalTransport.C

\*---------------------------------------------------------------------------*/

#ifndef monolithicThermophysicalTransport_H
#define monolithicThermophysicalTransport_H

#include "thermophysicalTransportModel.H"
#include "volFields.H"
#include "surfaceFields.H"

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
    // Private Data

        //- Reference to monolithic temperature field
        const volScalarField& T_;

        //- Reference to effective thermal conductivity field
        const volScalarField& kappaEff_;


public:

    // Constructors

        //- Construct from mesh, temperature and effective conductivity fields
        monolithicThermophysicalTransport
        (
            const fvMesh& mesh,
            const volScalarField& T,
            const volScalarField& kappaEff
        );

        //- Disallow default bitwise copy construction
        monolithicThermophysicalTransport
        (
            const monolithicThermophysicalTransport&
        ) = delete;


    //- Destructor
    virtual ~monolithicThermophysicalTransport();


    // Member Functions

        //- Read thermophysicalTransport dictionary
        virtual bool read();

        //- Effective thermal conductivity [W/m/K]
        virtual tmp<volScalarField> kappaEff() const;

        //- Effective thermal conductivity for patch [W/m/K]
        virtual tmp<scalarField> kappaEff(const label patchi) const;

        //- Heat flux [W/m^2]
        virtual tmp<surfaceScalarField> q() const;

        //- Heat flux for patch [W/m^2]
        virtual tmp<scalarField> q(const label patchi) const;

        //- Patch heat flux correction [W/m^2]
        virtual tmp<scalarField> qCorr(const label patchi) const;

        //- Source term for enthalpy equation (not used on monolithic region)
        virtual tmp<fvScalarMatrix> divq(volScalarField& he) const;

        //- Predict the thermophysical transport
        virtual void predict();


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const monolithicThermophysicalTransport&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
