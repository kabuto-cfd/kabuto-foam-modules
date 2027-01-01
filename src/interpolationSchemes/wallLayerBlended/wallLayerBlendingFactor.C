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

\*---------------------------------------------------------------------------*/

#include "wallLayerBlendingFactor.H"
#include "wallPolyPatch.H"
#include "syncTools.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

bool exceedsNonOrtho
(
    const Foam::vector& d,
    const Foam::vector& s,
    const Foam::scalar cosMax
)
{
    return (d & s) < cosMax*Foam::mag(d)*Foam::mag(s);
}

} // End anonymous namespace

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::labelList Foam::wallLayerIndex(const fvMesh& mesh, const label nMax)
{
    const label far = nMax + 1;
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();
    const polyBoundaryMesh& pbm = mesh.poly().boundary();
    const label nBnd = mesh.nFaces() - mesh.nInternalFaces();

    labelList layer(mesh.nCells(), far);

    forAll(pbm, patchi)
    {
        if (isA<wallPolyPatch>(pbm[patchi]))
        {
            for (const label celli : pbm[patchi].faceCells())
            {
                layer[celli] = 1;
            }
        }
    }

    // Grow one layer per sweep; a cell takes 1 + the smallest layer of its
    // face neighbours (across processor boundaries too)
    for (label k = 1; k < nMax; k++)
    {
        labelList nbrLayer(nBnd);
        syncTools::swapBoundaryCellList(mesh, layer, nbrLayer);

        labelList next(layer);
        forAll(nei, facei)
        {
            const label o = own[facei], n = nei[facei];
            if (layer[o] == k && layer[n] > k) next[n] = min(next[n], k + 1);
            if (layer[n] == k && layer[o] > k) next[o] = min(next[o], k + 1);
        }
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];
            if (pp.coupled())
            {
                forAll(pp, i)
                {
                    const label celli = pp.faceCells()[i];
                    const label bFacei =
                        pp.start() + i - mesh.nInternalFaces();
                    const label nl = nbrLayer[bFacei];
                    if (nl == k && layer[celli] > k)
                    {
                        next[celli] = min(next[celli], k + 1);
                    }
                }
            }
        }
        layer.transfer(next);
    }

    return layer;
}


Foam::boolList Foam::wallFeatureCells
(
    const fvMesh& mesh,
    const scalar featureAngle
)
{
    const polyBoundaryMesh& pbm = mesh.poly().boundary();
    const labelListList& faceEdges = mesh.faceEdges();
    const edgeList& edges = mesh.edges();
    const vectorField& Sf = mesh.faceAreas();

    // Per mesh edge, over the non-coupled boundary faces that use it: the sum
    // of their unit normals, their number and the number of wall faces
    vectorField sumN(edges.size(), Zero);
    labelList nFaces(edges.size(), 0);
    labelList nWall(edges.size(), 0);
    labelList minWallPatch(edges.size(), labelMax);
    labelList maxWallPatch(edges.size(), -1);

    forAll(pbm, patchi)
    {
        const polyPatch& pp = pbm[patchi];
        if (pp.coupled()) continue;
        const bool wall = isA<wallPolyPatch>(pp);
        forAll(pp, i)
        {
            const label facei = pp.start() + i;
            const vector n(Sf[facei]/max(mag(Sf[facei]), vSmall));
            for (const label edgei : faceEdges[facei])
            {
                sumN[edgei] += n;
                nFaces[edgei]++;
                if (wall)
                {
                    nWall[edgei]++;
                    minWallPatch[edgei] = min(minWallPatch[edgei], patchi);
                    maxWallPatch[edgei] = max(maxWallPatch[edgei], patchi);
                }
            }
        }
    }

    syncTools::syncEdgeList(mesh, sumN, plusEqOp<vector>(), vector::zero);
    syncTools::syncEdgeList(mesh, nFaces, plusEqOp<label>(), label(0));
    syncTools::syncEdgeList(mesh, nWall, plusEqOp<label>(), label(0));
    syncTools::syncEdgeList(mesh, minWallPatch, minEqOp<label>(), labelMax);
    syncTools::syncEdgeList(mesh, maxWallPatch, maxEqOp<label>(), label(-1));

    // A wall edge is a feature edge when it is not shared by exactly two
    // boundary faces, when one of them is not a wall, when the two walls are
    // different patches (a junction, also a tangential one), or when their
    // normals differ by more than featureAngle: |n1 + n2| = 2 cos(angle/2)
    const scalar minMag =
        2*Foam::cos(0.5*featureAngle*constant::mathematical::pi/180);

    boolList feature(mesh.nCells(), false);
    const labelListList& pointCells = mesh.pointCells();
    forAll(edges, edgei)
    {
        if
        (
            nWall[edgei] > 0
         && (
                nFaces[edgei] != 2
             || nWall[edgei] != 2
             || minWallPatch[edgei] != maxWallPatch[edgei]
             || mag(sumN[edgei]) < minMag
            )
        )
        {
            for (label e = 0; e < 2; e++)
            {
                for (const label celli : pointCells[edges[edgei][e]])
                {
                    feature[celli] = true;
                }
            }
        }
    }

    return feature;
}


void Foam::growCellSet(const fvMesh& mesh, boolList& set, const label n)
{
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();
    const polyBoundaryMesh& pbm = mesh.poly().boundary();
    const label nInt = mesh.nInternalFaces();

    for (label k = 0; k < n; k++)
    {
        boolList nbr(mesh.nFaces() - nInt);
        syncTools::swapBoundaryCellList(mesh, set, nbr);

        boolList next(set);
        forAll(nei, facei)
        {
            if (set[own[facei]] || set[nei[facei]])
            {
                next[own[facei]] = true;
                next[nei[facei]] = true;
            }
        }
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];
            if (pp.coupled())
            {
                forAll(pp, i)
                {
                    if (nbr[pp.start() + i - nInt])
                    {
                        next[pp.faceCells()[i]] = true;
                    }
                }
            }
        }
        set.transfer(next);
    }
}


const Foam::surfaceScalarField& Foam::wallLayerBlendingFactor
(
    const fvMesh& mesh,
    const label nLayers,
    const scalar maxNonOrtho,
    const scalar featureAngle
)
{
    const word name
    (
        "wallLayerBlendingFactor_" + Foam::name(nLayers)
      + (maxNonOrtho > 0 ? word("_o" + Foam::name(maxNonOrtho)) : word::null)
      + (featureAngle > 0 ? word("_f" + Foam::name(featureAngle)) : word::null)
    );

    if (mesh.foundObject<surfaceScalarField>(name))
    {
        return mesh.lookupObject<surfaceScalarField>(name);
    }

    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();
    const polyBoundaryMesh& pbm = mesh.poly().boundary();
    const label nInt = mesh.nInternalFaces();
    const label nBnd = mesh.nFaces() - nInt;

    // In-layer cells
    const labelList layer(wallLayerIndex(mesh, nLayers));
    boolList in(mesh.nCells());
    forAll(in, celli)
    {
        in[celli] = layer[celli] <= nLayers;
    }

    // Quality guard: drop cells whose largest face non-orthogonality exceeds
    // maxNonOrtho
    label nBad = 0;
    if (maxNonOrtho > 0)
    {
        const vectorField& C = mesh.cellCentres();
        const vectorField& Sf = mesh.faceAreas();
        const scalar cosMax =
            Foam::cos(maxNonOrtho*constant::mathematical::pi/180);

        pointField nbrC(nBnd);
        syncTools::swapBoundaryCellPositions(mesh, C, nbrC);

        boolList bad(mesh.nCells(), false);
        forAll(nei, facei)
        {
            if
            (
                exceedsNonOrtho
                (
                    C[nei[facei]] - C[own[facei]],
                    Sf[facei],
                    cosMax
                )
            )
            {
                bad[own[facei]] = true;
                bad[nei[facei]] = true;
            }
        }
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];
            if (pp.coupled())
            {
                forAll(pp, i)
                {
                    const label facei = pp.start() + i;
                    const label celli = pp.faceCells()[i];
                    if
                    (
                        exceedsNonOrtho
                        (
                            nbrC[facei - nInt] - C[celli],
                            Sf[facei],
                            cosMax
                        )
                    )
                    {
                        bad[celli] = true;
                    }
                }
            }
        }
        forAll(in, celli)
        {
            if (in[celli] && bad[celli])
            {
                in[celli] = false;
                nBad++;
            }
        }
    }

    // Feature-edge guard: drop the cells within nLayers face neighbours of a
    // cell that touches a wall feature edge
    label nFeature = 0;
    if (featureAngle > 0)
    {
        boolList feature(wallFeatureCells(mesh, featureAngle));
        growCellSet(mesh, feature, nLayers);
        forAll(in, celli)
        {
            if (in[celli] && feature[celli])
            {
                in[celli] = false;
                nFeature++;
            }
        }
    }

    boolList nbrIn(nBnd);
    syncTools::swapBoundaryCellList(mesh, in, nbrIn);

    surfaceScalarField* bfPtr = new surfaceScalarField
    (
        IOobject
        (
            name,
            mesh.time().constant(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, 0)
    );
    surfaceScalarField& bf = *bfPtr;

    scalarField& bfi = bf.primitiveFieldRef();
    forAll(nei, facei)
    {
        bfi[facei] = (in[own[facei]] && in[nei[facei]]) ? 1 : 0;
    }

    surfaceScalarField::Boundary& bfb = bf.boundaryFieldRef();
    forAll(bfb, patchi)
    {
        const polyPatch& pp = pbm[patchi];
        forAll(bfb[patchi], i)
        {
            const label celli = pp.faceCells()[i];
            const bool nbr = pp.coupled() ? nbrIn[pp.start() + i - nInt] : true;
            bfb[patchi][i] = (in[celli] && nbr) ? 1 : 0;
        }
    }

    // Report
    label nCellsIn = 0;
    forAll(in, celli)
    {
        if (in[celli]) nCellsIn++;
    }
    scalar nOn = sum(bfi), nFaces = bfi.size();
    label nCells = mesh.nCells();
    reduce(nOn, sumOp<scalar>());
    reduce(nFaces, sumOp<scalar>());
    reduce(nCellsIn, sumOp<label>());
    reduce(nCells, sumOp<label>());
    reduce(nBad, sumOp<label>());
    reduce(nFeature, sumOp<label>());

    Info<< "wallLayerBlended: " << nLayers << " wall layers";
    if (maxNonOrtho > 0)
    {
        Info<< ", maxNonOrtho " << maxNonOrtho << " (excluded "
            << nBad << " cells)";
    }
    if (featureAngle > 0)
    {
        Info<< ", featureAngle " << featureAngle << " (excluded "
            << nFeature << " cells)";
    }
    Info<< ": scheme 1 on " << nCellsIn << " of " << nCells << " cells, "
        << 100*nOn/max(nFaces, scalar(1)) << " % of the internal faces"
        << endl;

    bfPtr->store();

    return bf;
}


// ************************************************************************* //
