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

    The structure follows functionObjects::uniform of OpenFOAM
    (Copyright (C) 2026 OpenFOAM Foundation).

\*---------------------------------------------------------------------------*/

#include "blendingFactorFromZone.H"
#include "surfaceFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(blendingFactorFromZone, 0);
    addToRunTimeSelectionTable
    (
        functionObject,
        blendingFactorFromZone,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::blendingFactorFromZone::blendingFactorFromZone
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    zoneName_(word::null),
    fieldName_("UBlendingFactor"),
    zoneValue_(0),
    defaultValue_(1)
{
    read(dict);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::functionObjects::blendingFactorFromZone::~blendingFactorFromZone()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::functionObjects::blendingFactorFromZone::read
(
    const dictionary& dict
)
{
    fvMeshFunctionObject::read(dict);

    zoneName_ = dict.lookup<word>("zone");
    fieldName_ = dict.lookupOrDefault<word>("field", "UBlendingFactor");
    zoneValue_ = dict.lookupOrDefault<scalar>("zoneValue", 0);
    defaultValue_ = dict.lookupOrDefault<scalar>("defaultValue", 1);

    return true;
}


bool Foam::functionObjects::blendingFactorFromZone::execute()
{
    // Made once: the zone and the mesh do not change during the run
    if (mesh_.foundObject<surfaceScalarField>(fieldName_))
    {
        return true;
    }

    const faceZone& zone = mesh_.faceZones()[zoneName_];

    tmp<surfaceScalarField> tf
    (
        surfaceScalarField::New
        (
            fieldName_,
            mesh_,
            dimensionedScalar(dimless, defaultValue_)
        )
    );
    surfaceScalarField& f = tf.ref();
    surfaceScalarField::Boundary& bf = f.boundaryFieldRef();
    const polyBoundaryMesh& patches = mesh_.poly().boundary();

    label nInternal = 0, nBoundary = 0;
    forAll(zone, i)
    {
        const label facei = zone[i];

        if (facei < mesh_.nInternalFaces())
        {
            f[facei] = zoneValue_;
            nInternal++;
        }
        else
        {
            const label patchi = patches.whichPatch(facei);

            // empty patches hold no values
            if (bf[patchi].size())
            {
                bf[patchi][facei - patches[patchi].start()] = zoneValue_;
                nBoundary++;
            }
        }
    }

    Info<< type() << " " << name() << ": " << fieldName_ << " = "
        << zoneValue_ << " on " << returnReduce(nInternal, sumOp<label>())
        << " internal and " << returnReduce(nBoundary, sumOp<label>())
        << " boundary faces of faceZone " << zoneName_ << ", "
        << defaultValue_ << " elsewhere" << endl;

    store(fieldName_, tf);

    return true;
}


bool Foam::functionObjects::blendingFactorFromZone::write()
{
    return writeObject(fieldName_);
}


// ************************************************************************* //
