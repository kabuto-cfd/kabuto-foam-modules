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

Class
    Foam::functionObjects::blendingFactorFromZone

Description
    A face field that is one value on the faces of a faceZone and another
    everywhere else, registered once when the run starts: the blending factor
    of the localBlended scheme taken from a zone of faces.

    localBlended takes, per face, a factor f between 1 (its first scheme) and
    0 (its second) from a surfaceScalarField named <field>BlendingFactor:

        phi_f = f phi_f(scheme 1) + (1 - f) phi_f(scheme 2)

    This function object makes that field: zoneValue (default 0) on the faces
    of the faceZone, defaultValue (default 1) on all others, boundary faces
    included. The zone says where the second scheme is used, for example the
    faces around a mesh's worst faces, chosen by the mesh generator and
    written to constant/polyMesh/faceZones. The field does not change during
    the run. In a decomposed case each processor takes the zone's faces it
    holds (decomposePar splits faceZones), so a face on a processor boundary
    gets the same value on both sides.

Usage
    In system/controlDict:
    \verbatim
    libs ("libkabutoFunctionObjects.so");

    functions
    {
        blendUpwind
        {
            type            blendingFactorFromZone;
            zone            kabutoBlendUpwind;  // faceZone name
            field           UBlendingFactor;    // default
            zoneValue       0;                  // default: scheme 2 there
            defaultValue    1;                  // default: scheme 1 elsewhere
            writeControl    none;               // or writeTime to look at it
        }
    }
    \endverbatim
    and in system/fvSchemes, for example:
    \verbatim
    div(phi,U)      Gauss localBlended linearUpwind limited upwind;
    \endverbatim

SourceFiles
    blendingFactorFromZone.C

\*---------------------------------------------------------------------------*/

#ifndef blendingFactorFromZone_H
#define blendingFactorFromZone_H

#include "fvMeshFunctionObject.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{

/*---------------------------------------------------------------------------*\
                   Class blendingFactorFromZone Declaration
\*---------------------------------------------------------------------------*/

class blendingFactorFromZone
:
    public fvMeshFunctionObject
{
    // Private Data

        //- The faceZone whose faces get zoneValue
        word zoneName_;

        //- The field's name
        word fieldName_;

        //- The value on the zone's faces
        scalar zoneValue_;

        //- The value on all other faces
        scalar defaultValue_;


public:

    //- Runtime type information
    TypeName("blendingFactorFromZone");


    // Constructors

        //- Construct from Time and dictionary
        blendingFactorFromZone
        (
            const word& name,
            const Time&,
            const dictionary&
        );


    //- Destructor
    virtual ~blendingFactorFromZone();


    // Member Functions

        //- Read the zone's and the field's names and the two values
        virtual bool read(const dictionary&);

        //- Return the list of fields required
        virtual wordList fields() const
        {
            return wordList::null();
        }

        //- Make and register the field, the first time only
        virtual bool execute();

        //- Write the field
        virtual bool write();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace functionObjects
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
