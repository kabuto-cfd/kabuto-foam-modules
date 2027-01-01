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

#include "monolithicThermophysicalTransport.H"
#include "fvcSnGrad.H"
#include "surfaceInterpolate.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::monolithicThermophysicalTransport::
monolithicThermophysicalTransport
(
    const fvMesh& mesh,
    const volScalarField& T,
    const volScalarField& kappaEff
)
:
    thermophysicalTransportModel(mesh, word::null),
    T_(T),
    kappaEff_(kappaEff)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::monolithicThermophysicalTransport::
~monolithicThermophysicalTransport()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

bool Foam::solvers::monolithicThermophysicalTransport::read()
{
    return thermophysicalTransportModel::read();
}


Foam::tmp<Foam::volScalarField>
Foam::solvers::monolithicThermophysicalTransport::kappaEff() const
{
    return kappaEff_;
}


Foam::tmp<Foam::scalarField>
Foam::solvers::monolithicThermophysicalTransport::kappaEff
(
    const label patchi
) const
{
    return kappaEff_.boundaryField()[patchi];
}


Foam::tmp<Foam::surfaceScalarField>
Foam::solvers::monolithicThermophysicalTransport::q() const
{
    return -fvc::interpolate(kappaEff_)*fvc::snGrad(T_);
}


Foam::tmp<Foam::scalarField>
Foam::solvers::monolithicThermophysicalTransport::q(const label patchi) const
{
    return
        -kappaEff_.boundaryField()[patchi]
        *T_.boundaryField()[patchi].snGrad();
}


Foam::tmp<Foam::scalarField>
Foam::solvers::monolithicThermophysicalTransport::qCorr
(
    const label patchi
) const
{
    return tmp<scalarField>(nullptr);
}


Foam::tmp<Foam::fvScalarMatrix>
Foam::solvers::monolithicThermophysicalTransport::divq
(
    volScalarField& he
) const
{
    NotImplemented;
    return tmp<fvScalarMatrix>(nullptr);
}


void Foam::solvers::monolithicThermophysicalTransport::predict()
{}


// ************************************************************************* //
