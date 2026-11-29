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

Function
    Foam::wallLayerBlendingFactor

Description
    The face blending factor of the wallLayerBlended interpolation scheme:
    1 on the faces between cells of the first nLayers cell layers from the
    walls, 0 elsewhere.

    Layers are counted by face neighbours: layer 1 is the cells with a face on
    a wall patch, layer k + 1 the cells sharing a face with layer k that are
    not in layers 1..k. In prismatic wall layers this is the prism layer
    number. A face gets 1 when both of its cells are in layers 1..nLayers.

    Guards (off when <= 0):
    - maxNonOrtho (degrees): a cell whose largest face non-orthogonality
      exceeds it is excluded, and so are all its faces;
    - featureAngle (degrees): the cells within nLayers face neighbours of a
      cell touching a wall feature edge are excluded. A wall edge is a feature
      edge when its two boundary faces meet at more than featureAngle, when
      they belong to different wall patches (a junction, also a tangential
      one), when the other face is not a wall (an inlet or outlet rim) or
      when it is not shared by exactly two boundary faces.

    The field is computed once per mesh and setting and kept in the mesh's
    registry (name wallLayerBlendingFactor_<nLayers>[_o<maxNonOrtho>]
    [_f<featureAngle>]); the mesh topology must not change during the run.

SourceFiles
    wallLayerBlendingFactor.C

\*---------------------------------------------------------------------------*/

#ifndef wallLayerBlendingFactor_H
#define wallLayerBlendingFactor_H

#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Layer index of every cell (1 = wall cell), at most nMax + 1
labelList wallLayerIndex(const fvMesh& mesh, const label nMax);

//- Cells that touch a wall feature edge
boolList wallFeatureCells(const fvMesh& mesh, const scalar featureAngle);

//- Add the face neighbours of the set to it, n times
void growCellSet(const fvMesh& mesh, boolList& set, const label n);

//- The cached blending factor (computed on the first call)
const surfaceScalarField& wallLayerBlendingFactor
(
    const fvMesh& mesh,
    const label nLayers,
    const scalar maxNonOrtho,
    const scalar featureAngle
);

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
