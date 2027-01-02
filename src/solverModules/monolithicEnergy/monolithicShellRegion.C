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

#include "monolithicShellRegion.H"
#include "monolithicInterfaceMath.H"
#include "monolithicShellMath.H"
#include "processorPolyPatch.H"
#include "physicoChemicalConstants.H"
#include "syncTools.H"
#include "PstreamBuffers.H"
#include "Time.H"

namespace
{

// Order two 3D points lexicographically so an edge has a canonical key
void canonicalEdgePoints
(
    const Foam::point& a,
    const Foam::point& b,
    Foam::point& pMin,
    Foam::point& pMax
)
{
    const bool aFirst =
        (a.x() < b.x() - 1e-12)
     || (Foam::mag(a.x() - b.x()) <= 1e-12 && a.y() < b.y() - 1e-12)
     || (
            Foam::mag(a.x() - b.x()) <= 1e-12
         && Foam::mag(a.y() - b.y()) <= 1e-12
         && a.z() <= b.z()
        );

    if (aFirst)
    {
        pMin = a;
        pMax = b;
    }
    else
    {
        pMin = b;
        pMax = a;
    }
}

} // End anonymous namespace


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

Foam::solvers::monolithicShellRegion::ShellLayer*
Foam::solvers::monolithicShellRegion::parseLayer
(
    const dictionary& lDict,
    const word& defaultName
) const
{
    ShellLayer* layer = new ShellLayer();
    layer->name = lDict.lookupOrDefault<word>("name", defaultName);
    layer->thickness = lDict.lookup<scalar>("thickness");
    layer->kappa = lDict.lookup<scalar>("kappa");
    layer->kappaNormal =
        lDict.lookupOrDefault<scalar>("kappaNormal", layer->kappa);
    layer->rho = lDict.lookupOrDefault<scalar>("rho", 2700);
    layer->Cv = lDict.lookupOrDefault<scalar>("Cv", 900);
    layer->RcInner = lDict.lookupOrDefault<scalar>("Rc", 0);
    layer->isTotalPower = false;

    if (layer->thickness <= 0)
    {
        FatalIOErrorInFunction(lDict)
            << "Shell '" << name_ << "' layer '" << layer->name
            << "' thickness must be > 0, got " << layer->thickness
            << exit(FatalIOError);
    }
    if (layer->kappa < 0 || layer->kappaNormal <= 0)
    {
        FatalIOErrorInFunction(lDict)
            << "Shell '" << name_ << "' layer '" << layer->name
            << "' requires kappa >= 0 and kappaNormal > 0."
            << exit(FatalIOError);
    }
    if (layer->RcInner < 0)
    {
        FatalIOErrorInFunction(lDict)
            << "Shell '" << name_ << "' layer '" << layer->name
            << "' requires Rc >= 0." << exit(FatalIOError);
    }
    if (layer->rho <= 0 || layer->Cv < 0)
    {
        FatalIOErrorInFunction(lDict)
            << "Shell '" << name_ << "' layer '" << layer->name
            << "' requires rho > 0 and Cv >= 0." << exit(FatalIOError);
    }

    if (lDict.found("Q"))
    {
        layer->isTotalPower = true;
        layer->QFunc =
            Function1<scalar>::New
            (
                "Q",
                mesh_.time().userUnits(),
                dimPower,
                lDict
            );
    }
    else if (lDict.found("q"))
    {
        layer->isTotalPower = false;
        layer->QFunc =
            Function1<scalar>::New
            (
                "q",
                mesh_.time().userUnits(),
                dimPower/dimArea,
                lDict
            );
    }

    return layer;
}


void Foam::solvers::monolithicShellRegion::readOuterBC(const dictionary& dict)
{
    outerBCType_ = OUTER_CONVECTION;
    emissivityExt_ = 0;
    qExtIsTotalPower_ = false;

    if (!isPatch_)
    {
        return;
    }

    const word bcName(dict.lookupOrDefault<word>("outerBC", "convection"));
    if (bcName == "adiabatic")
    {
        outerBCType_ = OUTER_ADIABATIC;
    }
    else if (bcName == "convection")
    {
        outerBCType_ = OUTER_CONVECTION;
        if (dict.found("h"))
        {
            hExtFunc_ =
                Function1<scalar>::New
                (
                    "h",
                    mesh_.time().userUnits(),
                    dimPower/(dimArea*dimTemperature),
                    dict
                );
        }
        if (dict.found("Ta"))
        {
            TaExtFunc_ =
                Function1<scalar>::New
                (
                    "Ta",
                    mesh_.time().userUnits(),
                    dimTemperature,
                    dict
                );
        }
        emissivityExt_ = dict.lookupOrDefault<scalar>("emissivity", 0);
        if (emissivityExt_ < 0 || emissivityExt_ > 1)
        {
            FatalIOErrorInFunction(dict)
                << "Shell '" << name_
                << "' emissivity must be in [0, 1], got " << emissivityExt_
                << exit(FatalIOError);
        }
        if (dict.found("Trad"))
        {
            TradExtFunc_ =
                Function1<scalar>::New
                (
                    "Trad",
                    mesh_.time().userUnits(),
                    dimTemperature,
                    dict
                );
        }
    }
    else if (bcName == "fixedTemperature")
    {
        outerBCType_ = OUTER_FIXED_TEMPERATURE;
        if (!dict.found("TExt"))
        {
            FatalIOErrorInFunction(dict)
                << "Shell '" << name_
                << "' with outerBC fixedTemperature requires 'TExt'."
                << exit(FatalIOError);
        }
        TExtFunc_ =
            Function1<scalar>::New
            (
                "TExt",
                mesh_.time().userUnits(),
                dimTemperature,
                dict
            );
    }
    else if (bcName == "fixedFlux")
    {
        outerBCType_ = OUTER_FIXED_FLUX;
        if (dict.found("QExt"))
        {
            qExtIsTotalPower_ = true;
            qExtFunc_ =
                Function1<scalar>::New
                (
                    "QExt",
                    mesh_.time().userUnits(),
                    dimPower,
                    dict
                );
        }
        else if (dict.found("qExt"))
        {
            qExtIsTotalPower_ = false;
            qExtFunc_ =
                Function1<scalar>::New
                (
                    "qExt",
                    mesh_.time().userUnits(),
                    dimPower/dimArea,
                    dict
                );
        }
        else
        {
            FatalIOErrorInFunction(dict)
                << "Shell '" << name_
                << "' with outerBC fixedFlux requires 'qExt' or 'QExt'."
                << exit(FatalIOError);
        }
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Shell '" << name_ << "': unknown outerBC '" << bcName
            << "'. Valid options: convection, adiabatic, fixedTemperature, "
            << "fixedFlux." << exit(FatalIOError);
    }
}


void Foam::solvers::monolithicShellRegion::buildFaces()
{
    const polyBoundaryMesh& bm = mesh_.poly().boundary();
    const scalarField& magSfInt = mesh_.magSf().primitiveField();
    const vectorField& SfInt = mesh_.Sf().primitiveField();
    const vectorField& CfInt = mesh_.Cf().primitiveField();
    const vectorField& C = mesh_.C().primitiveField();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();

    DynamicList<label> faces;
    DynamicList<bool> flipped;
    DynamicList<bool> procOwned;
    DynamicList<label> procPi;
    DynamicList<label> procLf;
    DynamicList<label> procBfi;
    DynamicList<scalar> areas;
    DynamicList<scalar> dOwn;
    DynamicList<scalar> dNei;
    DynamicList<RemoteCoupledSide> remote;
    bool localHasProcBaffle = false;

    if (isPatch_)
    {
        const polyPatch& pp = bm[patchID_];
        const label start = pp.start();
        const labelUList& fc = mesh_.boundary()[patchID_].faceCells();
        const scalarField& pMagSf = mesh_.magSf().boundaryField()[patchID_];
        const vectorField& pSf = mesh_.Sf().boundaryField()[patchID_];
        const vectorField& pCf = mesh_.Cf().boundaryField()[patchID_];

        forAll(fc, lf)
        {
            const label fi = start + lf;
            const vector nf = pSf[lf]/max(pMagSf[lf], vSmall);
            const scalar dn =
                max(mag((pCf[lf] - C[fc[lf]]) & nf), scalar(1e-12));

            faces.append(fi);
            flipped.append(false);
            procOwned.append(false);
            procPi.append(-1);
            procLf.append(-1);
            procBfi.append(-1);
            areas.append(pMagSf[lf]);
            dOwn.append(dn);
            dNei.append(scalar(0));
        }
    }
    else if (faceZoneID_ != -1)
    {
        const faceZone& fz = mesh_.faceZones()[faceZoneID_];
        const labelList& zFaces = fz;
        const boolList& zFlip = fz.flipMap();
        forAll(zFaces, i)
        {
            const label fi = zFaces[i];
            const bool isFlip = (i < zFlip.size()) ? zFlip[i] : false;
            if (fi < mesh_.nInternalFaces())
            {
                const vector nf = SfInt[fi]/max(magSfInt[fi], vSmall);
                const scalar dO =
                    max(mag((CfInt[fi] - C[own[fi]]) & nf), scalar(1e-12));
                const scalar dN =
                    max(mag((C[nei[fi]] - CfInt[fi]) & nf), scalar(1e-12));

                faces.append(fi);
                flipped.append(isFlip);
                procOwned.append(false);
                procPi.append(-1);
                procLf.append(-1);
                procBfi.append(-1);
                areas.append(magSfInt[fi]);
                dOwn.append(dO);
                dNei.append(dN);
            }
            else
            {
                const label pi = bm.whichPatch(fi);
                if (pi == -1 || !isA<processorPolyPatch>(bm[pi]))
                {
                    continue;
                }
                const processorPolyPatch& ppp =
                    refCast<const processorPolyPatch>(bm[pi]);
                const label lf = fi - bm[pi].start();
                const label bfi = fi - mesh_.nInternalFaces();
                const label c = mesh_.boundary()[pi].faceCells()[lf];
                const scalar a = mesh_.magSf().boundaryField()[pi][lf];
                const vector nf =
                    mesh_.Sf().boundaryField()[pi][lf]/max(a, vSmall);
                const vector& cf = mesh_.Cf().boundaryField()[pi][lf];
                const scalar dO =
                    max(mag((cf - C[c]) & nf), scalar(1e-12));

                localHasProcBaffle = true;
                if (ppp.myProcNo() < ppp.neighbProcNo())
                {
                    faces.append(fi);
                    flipped.append(isFlip);
                    procOwned.append(true);
                    procPi.append(pi);
                    procLf.append(lf);
                    procBfi.append(bfi);
                    areas.append(a);
                    dOwn.append(dO);
                    dNei.append(dO);
                }
                else
                {
                    RemoteCoupledSide rec;
                    rec.patchi = pi;
                    rec.localFacei = lf;
                    rec.bfi = bfi;
                    rec.ownerCelli = c;
                    rec.area = a;
                    rec.deltaOwn = dO;
                    rec.flipped = isFlip;
                    remote.append(rec);
                }
            }
        }
    }

    meshFaces_.transfer(faces);
    faceFlipped_.transfer(flipped);
    isProcOwned_.transfer(procOwned);
    procPatchID_.transfer(procPi);
    procLocalFace_.transfer(procLf);
    procBfi_.transfer(procBfi);
    area_.transfer(areas);
    deltaOwn_.transfer(dOwn);
    deltaNei_.transfer(dNei);
    remoteSides_.transfer(remote);

    hasAnyProcBaffle_ = returnReduce(localHasProcBaffle, orOp<bool>());
    Atot_ = sum(area_);
    reduce(Atot_, sumOp<scalar>());
}


void Foam::solvers::monolithicShellRegion::buildEdgeTopology()
{
    const label nLocal = meshFaces_.size();
    edgeGeo_.setSize(nLocal, scalar(0));
    edgeGeoT_.setSize(nLocal, scalar(0));

    const labelListList& faceEdges = mesh_.faceEdges();
    const edgeList& edges = mesh_.edges();
    const pointField& pts = mesh_.points();
    const pointField& fCentres = mesh_.faceCentres();
    const polyBoundaryMesh& bm = mesh_.poly().boundary();

    // Mark mesh edges belonging to perimeter fixed-temperature patches
    scalarField edgeFixTemp(mesh_.nEdges(), scalar(0));
    boolList edgeHasFixT(mesh_.nEdges(), false);
    forAllConstIter(HashTable<scalar>, edgeFixedT_, iter)
    {
        const label pi = bm.findIndex(iter.key());
        if (pi == -1)
        {
            continue;
        }
        const polyPatch& pp = bm[pi];
        const label start = pp.start();
        for (label lf = 0; lf < pp.size(); ++lf)
        {
            const labelList& fEs = faceEdges[start + lf];
            forAll(fEs, ei)
            {
                edgeHasFixT[fEs[ei]] = true;
                edgeFixTemp[fEs[ei]] = iter();
            }
        }
    }
    if (Pstream::parRun() && !edgeFixedT_.empty())
    {
        syncTools::syncEdgeList
        (
            mesh_,
            edgeHasFixT,
            orEqOp<bool>(),
            false
        );
        syncTools::syncEdgeList
        (
            mesh_,
            edgeFixTemp,
            maxEqOp<scalar>(),
            scalar(0)
        );
    }

    // Mark mesh edges touching coupled (processor) patches
    boolList isProcEdge(mesh_.nEdges(), false);
    if (Pstream::parRun())
    {
        forAll(bm, pi)
        {
            if (!bm[pi].coupled())
            {
                continue;
            }
            const label start = bm[pi].start();
            for (label lf = 0; lf < bm[pi].size(); ++lf)
            {
                const labelList& fEs = faceEdges[start + lf];
                forAll(fEs, ei)
                {
                    isProcEdge[fEs[ei]] = true;
                }
            }
        }
    }

    // Collect purely geometric half-edge factors L/dPerp per mesh edge
    List<DynamicList<label>> edgeShellFaces(mesh_.nEdges());
    List<DynamicList<scalar>> edgeShellGeo(mesh_.nEdges());
    DynamicList<label> activeEdges;

    for (label i = 0; i < nLocal; ++i)
    {
        const label fi = meshFaces_[i];
        const point& fc = fCentres[fi];
        const labelList& fEs = faceEdges[fi];
        forAll(fEs, k)
        {
            const label ei = fEs[k];
            const edge& e = edges[ei];
            const point& p0 = pts[e.start()];
            const point& p1 = pts[e.end()];
            const vector eVec = p1 - p0;
            const scalar L = mag(eVec);
            if (L <= vSmall)
            {
                continue;
            }
            const point xMid = scalar(0.5)*(p0 + p1);
            const vector eHat = eVec/L;
            const vector r = fc - xMid;
            const vector rPerp = r - (r & eHat)*eHat;
            const scalar dPerp = max(mag(rPerp), scalar(1e-12));
            const scalar geoHalf = L/dPerp;

            if (edgeHasFixT[ei])
            {
                edgeGeo_[i] += geoHalf;
                edgeGeoT_[i] += geoHalf*edgeFixTemp[ei];
                continue;
            }

            if (edgeShellFaces[ei].empty())
            {
                activeEdges.append(ei);
            }
            edgeShellFaces[ei].append(i);
            edgeShellGeo[ei].append(geoHalf);
        }
    }

    DynamicList<ShellLink> links;

    // Processor-edge stubs for MPI matching (canonical endpoint coordinates)
    DynamicList<point> localPMin;
    DynamicList<point> localPMax;
    DynamicList<label> localStubFace;
    DynamicList<scalar> localStubGeo;

    forAll(activeEdges, idx)
    {
        const label ei = activeEdges[idx];
        const DynamicList<label>& sFaces = edgeShellFaces[ei];
        const DynamicList<scalar>& sG = edgeShellGeo[ei];

        if (Pstream::parRun() && isProcEdge[ei])
        {
            const edge& e = edges[ei];
            point pMin, pMax;
            canonicalEdgePoints(pts[e.start()], pts[e.end()], pMin, pMax);
            forAll(sFaces, k)
            {
                localPMin.append(pMin);
                localPMax.append(pMax);
                localStubFace.append(sFaces[k]);
                localStubGeo.append(sG[k]);
            }
            continue;
        }

        if (sFaces.size() < 2)
        {
            continue;
        }

        scalar gSum = 0;
        forAll(sG, k)
        {
            gSum += sG[k];
        }
        const scalar invGSum = scalar(1)/max(gSum, scalar(1e-30));

        for (label a = 0; a < sFaces.size(); ++a)
        {
            for (label b = a + 1; b < sFaces.size(); ++b)
            {
                ShellLink lnk;
                lnk.faceA = sFaces[a];
                lnk.faceB = sFaces[b];
                lnk.geoFactor = sG[a]*sG[b]*invGSum;
                links.append(lnk);
            }
        }
    }

    // MPI parallel edge matching for processor-boundary shell edges
    const label nProcs = Pstream::nProcs();
    const label myProc = Pstream::myProcNo();
    sendFaces_.setSize(nProcs);
    recvCounts_.setSize(nProcs, 0);
    haloOffsets_.setSize(nProcs, 0);
    nHalo_ = 0;

    if (Pstream::parRun())
    {
        List<pointField> allPMin(nProcs);
        List<pointField> allPMax(nProcs);
        List<labelList> allFace(nProcs);
        List<scalarField> allG(nProcs);

        allPMin[myProc] = localPMin;
        allPMax[myProc] = localPMax;
        allFace[myProc] = localStubFace;
        allG[myProc] = localStubGeo;

        Pstream::gatherList(allPMin);
        Pstream::scatterList(allPMin);
        Pstream::gatherList(allPMax);
        Pstream::scatterList(allPMax);
        Pstream::gatherList(allFace);
        Pstream::scatterList(allFace);
        Pstream::gatherList(allG);
        Pstream::scatterList(allG);

        DynamicList<label> rawLocalFace;
        DynamicList<label> rawRemoteProc;
        DynamicList<label> rawRemoteFace;
        DynamicList<scalar> rawGeo;

        for (label ls = 0; ls < localStubFace.size(); ++ls)
        {
            const point& p0 = localPMin[ls];
            const point& p1 = localPMax[ls];
            const scalar tol = scalar(1e-6)*max(mag(p1 - p0), scalar(1e-6));
            const label fA = localStubFace[ls];
            const scalar gA = localStubGeo[ls];

            DynamicList<label> matchProc;
            DynamicList<label> matchFace;
            DynamicList<scalar> matchG;
            scalar gSum = 0;

            for (label p = 0; p < nProcs; ++p)
            {
                const pointField& rP0 = allPMin[p];
                const pointField& rP1 = allPMax[p];
                const labelList& rF = allFace[p];
                const scalarField& rG = allG[p];
                forAll(rF, rs)
                {
                    if
                    (
                        mag(rP0[rs] - p0) <= tol
                     && mag(rP1[rs] - p1) <= tol
                    )
                    {
                        gSum += rG[rs];
                        if (!(p == myProc && rF[rs] == fA))
                        {
                            matchProc.append(p);
                            matchFace.append(rF[rs]);
                            matchG.append(rG[rs]);
                        }
                    }
                }
            }

            if (matchProc.empty() || gSum <= scalar(1e-30))
            {
                continue;
            }
            const scalar invGSum = scalar(1)/gSum;

            forAll(matchProc, m)
            {
                const label mp = matchProc[m];
                const label mf = matchFace[m];
                const scalar gij = gA*matchG[m]*invGSum;
                if (mp == myProc)
                {
                    if (mf > fA)
                    {
                        ShellLink lnk;
                        lnk.faceA = fA;
                        lnk.faceB = mf;
                        lnk.geoFactor = gij;
                        links.append(lnk);
                    }
                }
                else
                {
                    rawLocalFace.append(fA);
                    rawRemoteProc.append(mp);
                    rawRemoteFace.append(mf);
                    rawGeo.append(gij);
                }
            }
        }

        List<DynamicList<label>> reqFacesByProc(nProcs);
        List<HashTable<label, label>> remoteSlotMap(nProcs);
        forAll(rawLocalFace, k)
        {
            const label rp = rawRemoteProc[k];
            const label rf = rawRemoteFace[k];
            if (!remoteSlotMap[rp].found(rf))
            {
                const label slot = reqFacesByProc[rp].size();
                remoteSlotMap[rp].insert(rf, slot);
                reqFacesByProc[rp].append(rf);
            }
        }

        label offset = 0;
        for (label p = 0; p < nProcs; ++p)
        {
            haloOffsets_[p] = offset;
            recvCounts_[p] = reqFacesByProc[p].size();
            offset += recvCounts_[p];
        }
        nHalo_ = offset;

        DynamicList<HaloLink> hLinks;
        forAll(rawLocalFace, k)
        {
            const label rp = rawRemoteProc[k];
            const label rf = rawRemoteFace[k];
            HaloLink hl;
            hl.localFace = rawLocalFace[k];
            hl.haloIndex = haloOffsets_[rp] + remoteSlotMap[rp][rf];
            hl.geoFactor = rawGeo[k];
            hLinks.append(hl);
        }
        haloLinks_.transfer(hLinks);

        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);
        for (label p = 0; p < nProcs; ++p)
        {
            if (p != myProc && !reqFacesByProc[p].empty())
            {
                UOPstream toProc(p, pBufs);
                const labelList req(reqFacesByProc[p]);
                toProc << req;
            }
        }
        labelList recvSizes;
        pBufs.finishedSends(recvSizes);

        for (label p = 0; p < nProcs; ++p)
        {
            if (p != myProc && recvSizes[p] > 0)
            {
                UIPstream fromProc(p, pBufs);
                fromProc >> sendFaces_[p];
            }
        }
    }

    hasAnyHalo_ = returnReduce(nHalo_ > 0, orOp<bool>());
    localLinks_.transfer(links);
}


void Foam::solvers::monolithicShellRegion::buildInterlayerConductances()
{
    const label nL = layers_.size();
    const label nFaces = meshFaces_.size();
    if (nL <= 1)
    {
        Ginter_.clear();
        return;
    }

    Ginter_.setSize((nL - 1)*nFaces, scalar(0));
    for (label ell = 0; ell < nL - 1; ++ell)
    {
        const ShellLayer& layA = layers_[ell];
        const ShellLayer& layB = layers_[ell + 1];
        const label off = ell*nFaces;
        for (label i = 0; i < nFaces; ++i)
        {
            Ginter_[off + i] =
                monolithicCHT::shellInterlayerConductance
                (
                    area_[i],
                    layA.thickness,
                    layA.kappaNormal,
                    layB.thickness,
                    layB.kappaNormal,
                    layB.RcInner
                );
        }
    }
}


void Foam::solvers::monolithicShellRegion::syncLayerIOFields()
{
    const label nL = layers_.size();
    const label nFaces = meshFaces_.size();
    const label nBnd = mesh_.nFaces() - mesh_.nInternalFaces();
    const bool syncProc = Pstream::parRun() && hasAnyProcBaffle_;

    for (label ell = 0; ell < nL; ++ell)
    {
        IOField<scalar>& dst = layerT_[ell];
        surfaceScalarField& fDst = layerFaceT_[ell];
        scalarField& fInt = fDst.primitiveFieldRef();
        const label off = ell*nFaces;

        scalarField bndVals(syncProc ? nBnd : 0, scalar(0));
        for (label i = 0; i < nFaces; ++i)
        {
            const scalar ts = Ts_[off + i];
            dst[i] = ts;
            if (isPatch_)
            {
                fDst.boundaryFieldRef()[patchID_][i] = ts;
            }
            else if (!isProcOwned_[i])
            {
                fInt[meshFaces_[i]] = ts;
            }
            else
            {
                fDst.boundaryFieldRef()[procPatchID_[i]][procLocalFace_[i]] =
                    ts;
                if (syncProc)
                {
                    bndVals[procBfi_[i]] = ts;
                }
            }
        }
        if (syncProc)
        {
            syncTools::swapBoundaryFaceList(mesh_, bndVals);
            forAll(remoteSides_, idx)
            {
                const RemoteCoupledSide& rs = remoteSides_[idx];
                fDst.boundaryFieldRef()[rs.patchi][rs.localFacei] =
                    bndVals[rs.bfi];
            }
        }
    }
}


void Foam::solvers::monolithicShellRegion::exchangeHalo
(
    const scalarField& localVec,
    scalarField& haloVals
) const
{
    const label nL = layers_.size();
    const label nFaces = meshFaces_.size();
    haloVals.setSize(nL*nHalo_);
    if (!Pstream::parRun() || !hasAnyHalo_)
    {
        return;
    }

    const label nProcs = Pstream::nProcs();
    const label myProc = Pstream::myProcNo();
    PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

    for (label p = 0; p < nProcs; ++p)
    {
        if (p != myProc && !sendFaces_[p].empty())
        {
            UOPstream toProc(p, pBufs);
            const labelList& sFaces = sendFaces_[p];
            for (label ell = 0; ell < nL; ++ell)
            {
                const label off = ell*nFaces;
                forAll(sFaces, k)
                {
                    toProc << localVec[off + sFaces[k]];
                }
            }
        }
    }
    pBufs.finishedSends();

    for (label p = 0; p < nProcs; ++p)
    {
        if (p != myProc && recvCounts_[p] > 0)
        {
            UIPstream fromProc(p, pBufs);
            const label pOff = haloOffsets_[p];
            for (label ell = 0; ell < nL; ++ell)
            {
                const label hOff = ell*nHalo_ + pOff;
                for (label k = 0; k < recvCounts_[p]; ++k)
                {
                    fromProc >> haloVals[hOff + k];
                }
            }
        }
    }
}


Foam::scalar Foam::solvers::monolithicShellRegion::cellNormalKappa
(
    const label celli,
    const vector& unitNormal,
    const boolList& isSolid,
    const scalarField& kappaEff,
    const symmTensorField& kappaSolid
) const
{
    if (isSolid[celli])
    {
        return monolithicCHT::normalConductivity
        (
            kappaSolid[celli],
            unitNormal
        );
    }
    return max(kappaEff[celli], scalar(1e-30));
}


void Foam::solvers::monolithicShellRegion::updateOuterPatchBC()
{
    const label nFaces = meshFaces_.size();
    G2_.setSize(nFaces, scalar(0));
    T2_.setSize(nFaces, scalar(0));
    QextFace_.setSize(nFaces, scalar(0));

    if (!isPatch_ || outerBCType_ == OUTER_ADIABATIC)
    {
        return;
    }

    const ShellLayer& outerLayer = layers_[layers_.size() - 1];
    const scalar tNow = mesh_.time().value();

    if (outerBCType_ == OUTER_FIXED_TEMPERATURE)
    {
        const scalar tExt = TExtFunc_->value(tNow);
        for (label i = 0; i < nFaces; ++i)
        {
            G2_[i] =
                monolithicCHT::shellFixedTempConductance
                (
                    area_[i],
                    outerLayer.thickness,
                    outerLayer.kappaNormal
                );
            T2_[i] = tExt;
            ToutExt_[i] = tExt;
        }
    }
    else if (outerBCType_ == OUTER_FIXED_FLUX)
    {
        const scalar raw = qExtFunc_->value(tNow);
        const scalar qSurf =
            qExtIsTotalPower_ ? raw/max(Atot_, vSmall) : raw;
        for (label i = 0; i < nFaces; ++i)
        {
            QextFace_[i] = qSurf*area_[i];
        }
    }
    else
    {
        const scalar hConv =
            hExtFunc_.valid() ? max(hExtFunc_->value(tNow), scalar(0)) : 0;
        const scalar Ta =
            TaExtFunc_.valid() ? TaExtFunc_->value(tNow) : scalar(300);
        const scalar Trad =
            TradExtFunc_.valid() ? TradExtFunc_->value(tNow) : Ta;
        const scalar sigmaSB = constant::physicoChemical::sigma.value();

        for (label i = 0; i < nFaces; ++i)
        {
            const scalar hRad =
                monolithicCHT::shellRadiativeHtc
                (
                    emissivityExt_,
                    sigmaSB,
                    ToutExt_[i],
                    Trad
                );
            const scalar hTot = hConv + hRad;
            if (hTot > scalar(1e-30))
            {
                G2_[i] =
                    monolithicCHT::shellExteriorConductance
                    (
                        area_[i],
                        hTot,
                        outerLayer.thickness,
                        outerLayer.kappaNormal
                    );
                T2_[i] = (hConv*Ta + hRad*Trad)/hTot;
            }
            else
            {
                G2_[i] = 0;
                T2_[i] = Ta;
            }
        }
    }
}


void Foam::solvers::monolithicShellRegion::updateSideCoupling
(
    const volScalarField& T,
    const boolList& isSolid,
    const volScalarField& kappaEff,
    const symmTensorField& kappaSolid,
    const volScalarField& qr,
    scalarField& remoteG,
    scalarField& remoteT
)
{
    const label nL = layers_.size();
    const label nLocal = meshFaces_.size();
    const ShellLayer& innerLayer = layers_[0];
    const ShellLayer& outerLayer = layers_[nL - 1];

    G1_.setSize(nLocal, scalar(0));
    G2_.setSize(nLocal, scalar(0));
    T1_.setSize(nLocal, scalar(0));
    T2_.setSize(nLocal, scalar(0));
    QextFace_.setSize(nLocal, scalar(0));
    Qface_.setSize(nL*nLocal, scalar(0));

    const scalarField& TInt = T.primitiveField();
    const scalarField& kInt = kappaEff.primitiveField();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const vectorField& SfInt = mesh_.Sf().primitiveField();
    const scalarField& magSfInt = mesh_.magSf().primitiveField();

    const scalar tNow = mesh_.time().value();
    for (label ell = 0; ell < nL; ++ell)
    {
        const ShellLayer& lay = layers_[ell];
        if (!lay.QFunc.valid())
        {
            continue;
        }
        const scalar val = lay.QFunc->value(tNow);
        const scalar qSurf =
            lay.isTotalPower ? val/max(Atot_, vSmall) : val;
        const label off = ell*nLocal;
        for (label i = 0; i < nLocal; ++i)
        {
            Qface_[off + i] = qSurf*area_[i];
        }
    }

    // Prepare boundary swap buffers for processor-boundary faceZone shells
    const label nBnd = mesh_.nFaces() - mesh_.nInternalFaces();
    const bool hasProcBaffle = Pstream::parRun() && hasAnyProcBaffle_;
    remoteG.setSize(hasProcBaffle ? nBnd : 0, scalar(0));
    remoteT.setSize(hasProcBaffle ? nBnd : 0, scalar(0));

    if (hasProcBaffle)
    {
        forAll(remoteSides_, idx)
        {
            const RemoteCoupledSide& rs = remoteSides_[idx];
            const vector nf =
                mesh_.Sf().boundaryField()[rs.patchi][rs.localFacei]
               /max(rs.area, vSmall);
            const scalar kC =
                cellNormalKappa
                (
                    rs.ownerCelli,
                    nf,
                    isSolid,
                    kInt,
                    kappaSolid
                );
            // Unflipped on higher rank means zone normal points out of this
            // rank -> this cell sits on logical Side 1 (layer 0).
            const bool isSide1 = !rs.flipped;
            const ShellLayer& lay = isSide1 ? innerLayer : outerLayer;
            const scalar rcSide = isSide1 ? innerLayer.RcInner : RcOuter_;
            remoteG[rs.bfi] =
                monolithicCHT::shellSideConductance
                (
                    rs.area,
                    rs.deltaOwn,
                    kC,
                    lay.thickness,
                    lay.kappaNormal,
                    rcSide
                );
            remoteT[rs.bfi] = TInt[rs.ownerCelli];
        }
        syncTools::swapBoundaryFaceList(mesh_, remoteG);
        syncTools::swapBoundaryFaceList(mesh_, remoteT);
    }

    if (isPatch_)
    {
        const labelUList& fCells = mesh_.boundary()[patchID_].faceCells();
        const vectorField& pSf = mesh_.Sf().boundaryField()[patchID_];
        const scalarField& pMagSf = mesh_.magSf().boundaryField()[patchID_];
        const fvPatchScalarField& kPatch = kappaEff.boundaryField()[patchID_];
        const fvPatchScalarField& qrPatch = qr.boundaryField()[patchID_];

        for (label i = 0; i < nLocal; ++i)
        {
            const label c = fCells[i];
            const vector nf = pSf[i]/max(pMagSf[i], vSmall);
            const scalar kC =
                isSolid[c]
              ? monolithicCHT::normalConductivity(kappaSolid[c], nf)
              : max(kPatch[i], scalar(1e-30));

            G1_[i] =
                monolithicCHT::shellSideConductance
                (
                    area_[i],
                    deltaOwn_[i],
                    kC,
                    innerLayer.thickness,
                    innerLayer.kappaNormal,
                    innerLayer.RcInner
                );
            T1_[i] = TInt[c];

            // Couple fluid-side net radiative heat flux qr into inner layer
            if (i < qrPatch.size())
            {
                Qface_[i] += qrPatch[i]*area_[i];
            }
        }

        updateOuterPatchBC();
    }
    else
    {
        for (label i = 0; i < nLocal; ++i)
        {
            const label fi = meshFaces_[i];
            const bool isFlip = faceFlipped_[i];

            if (!isProcOwned_[i])
            {
                const label c1 = isFlip ? nei[fi] : own[fi];
                const label c2 = isFlip ? own[fi] : nei[fi];
                const scalar d1 = isFlip ? deltaNei_[i] : deltaOwn_[i];
                const scalar d2 = isFlip ? deltaOwn_[i] : deltaNei_[i];
                const vector nf = SfInt[fi]/max(magSfInt[fi], vSmall);
                const scalar k1 =
                    cellNormalKappa(c1, nf, isSolid, kInt, kappaSolid);
                const scalar k2 =
                    cellNormalKappa(c2, nf, isSolid, kInt, kappaSolid);

                G1_[i] =
                    monolithicCHT::shellSideConductance
                    (
                        area_[i],
                        d1,
                        k1,
                        innerLayer.thickness,
                        innerLayer.kappaNormal,
                        innerLayer.RcInner
                    );
                T1_[i] = TInt[c1];

                G2_[i] =
                    monolithicCHT::shellSideConductance
                    (
                        area_[i],
                        d2,
                        k2,
                        outerLayer.thickness,
                        outerLayer.kappaNormal,
                        RcOuter_
                    );
                T2_[i] = TInt[c2];
            }
            else
            {
                const label pi = procPatchID_[i];
                const label lf = procLocalFace_[i];
                const label c = mesh_.boundary()[pi].faceCells()[lf];
                const vector nf =
                    mesh_.Sf().boundaryField()[pi][lf]/max(area_[i], vSmall);
                const scalar kO =
                    cellNormalKappa(c, nf, isSolid, kInt, kappaSolid);

                if (!isFlip)
                {
                    G1_[i] =
                        monolithicCHT::shellSideConductance
                        (
                            area_[i],
                            deltaOwn_[i],
                            kO,
                            innerLayer.thickness,
                            innerLayer.kappaNormal,
                            innerLayer.RcInner
                        );
                    T1_[i] = TInt[c];

                    G2_[i] = remoteG[procBfi_[i]];
                    T2_[i] = remoteT[procBfi_[i]];
                }
                else
                {
                    G2_[i] =
                        monolithicCHT::shellSideConductance
                        (
                            area_[i],
                            deltaOwn_[i],
                            kO,
                            outerLayer.thickness,
                            outerLayer.kappaNormal,
                            RcOuter_
                        );
                    T2_[i] = TInt[c];

                    G1_[i] = remoteG[procBfi_[i]];
                    T1_[i] = remoteT[procBfi_[i]];
                }
            }
        }
    }
}


void Foam::solvers::monolithicShellRegion::solveLinearSystem
(
    const scalarField& diag,
    const scalarField& rhs
)
{
    const label nL = layers_.size();
    const label nFaces = meshFaces_.size();
    const label n = Ts_.size();
    scalarField r(n, scalar(0));
    scalarField z(n, scalar(0));
    scalarField p(n, scalar(0));
    scalarField Ap(n, scalar(0));
    scalarField invDiag(n, scalar(0));
    scalarField halo(nL*nHalo_, scalar(0));

    scalarField kd(nL, scalar(0));
    for (label ell = 0; ell < nL; ++ell)
    {
        kd[ell] = layers_[ell].kappa*layers_[ell].thickness;
    }

    for (label i = 0; i < n; ++i)
    {
        invDiag[i] = scalar(1)/max(diag[i], scalar(1e-30));
    }

    // Compute initial residual r = rhs - A*Ts_
    exchangeHalo(Ts_, halo);
    for (label i = 0; i < n; ++i)
    {
        r[i] = rhs[i] - diag[i]*Ts_[i];
    }
    for (label ell = 0; ell < nL; ++ell)
    {
        if (kd[ell] <= 0)
        {
            continue;
        }
        const label off = ell*nFaces;
        const label hOff = ell*nHalo_;
        const scalar kdL = kd[ell];
        forAll(localLinks_, k)
        {
            const ShellLink& lnk = localLinks_[k];
            const scalar g = kdL*lnk.geoFactor;
            r[off + lnk.faceA] += g*Ts_[off + lnk.faceB];
            r[off + lnk.faceB] += g*Ts_[off + lnk.faceA];
        }
        forAll(haloLinks_, k)
        {
            const HaloLink& hl = haloLinks_[k];
            r[off + hl.localFace] +=
                (kdL*hl.geoFactor)*halo[hOff + hl.haloIndex];
        }
    }
    for (label ell = 0; ell < nL - 1; ++ell)
    {
        const label offA = ell*nFaces;
        const label offB = (ell + 1)*nFaces;
        for (label i = 0; i < nFaces; ++i)
        {
            const scalar g = Ginter_[offA + i];
            r[offA + i] += g*Ts_[offB + i];
            r[offB + i] += g*Ts_[offA + i];
        }
    }

    scalar rDotR = 0;
    scalar rz = 0;
    for (label i = 0; i < n; ++i)
    {
        rDotR += r[i]*r[i];
        z[i] = invDiag[i]*r[i];
        p[i] = z[i];
        rz += r[i]*z[i];
    }
    reduce(rDotR, sumOp<scalar>());
    reduce(rz, sumOp<scalar>());

    const scalar r0Norm = sqrt(rDotR);
    const scalar target = max(absTol_, relTol_*r0Norm);
    if (r0Norm <= target)
    {
        return;
    }

    for (label iter = 0; iter < maxIter_; ++iter)
    {
        exchangeHalo(p, halo);
        for (label i = 0; i < n; ++i)
        {
            Ap[i] = diag[i]*p[i];
        }
        for (label ell = 0; ell < nL; ++ell)
        {
            if (kd[ell] <= 0)
            {
                continue;
            }
            const label off = ell*nFaces;
            const label hOff = ell*nHalo_;
            const scalar kdL = kd[ell];
            forAll(localLinks_, k)
            {
                const ShellLink& lnk = localLinks_[k];
                const scalar g = kdL*lnk.geoFactor;
                Ap[off + lnk.faceA] -= g*p[off + lnk.faceB];
                Ap[off + lnk.faceB] -= g*p[off + lnk.faceA];
            }
            forAll(haloLinks_, k)
            {
                const HaloLink& hl = haloLinks_[k];
                Ap[off + hl.localFace] -=
                    (kdL*hl.geoFactor)*halo[hOff + hl.haloIndex];
            }
        }
        for (label ell = 0; ell < nL - 1; ++ell)
        {
            const label offA = ell*nFaces;
            const label offB = (ell + 1)*nFaces;
            for (label i = 0; i < nFaces; ++i)
            {
                const scalar g = Ginter_[offA + i];
                Ap[offA + i] -= g*p[offB + i];
                Ap[offB + i] -= g*p[offA + i];
            }
        }

        scalar pAp = 0;
        for (label i = 0; i < n; ++i)
        {
            pAp += p[i]*Ap[i];
        }
        reduce(pAp, sumOp<scalar>());

        if (mag(pAp) <= scalar(1e-30))
        {
            break;
        }
        const scalar alpha = rz/pAp;

        scalar rDotRNew = 0;
        scalar rzNew = 0;
        for (label i = 0; i < n; ++i)
        {
            Ts_[i] += alpha*p[i];
            r[i] -= alpha*Ap[i];
            rDotRNew += r[i]*r[i];
            z[i] = invDiag[i]*r[i];
            rzNew += r[i]*z[i];
        }
        reduce(rDotRNew, sumOp<scalar>());
        reduce(rzNew, sumOp<scalar>());

        if (sqrt(rDotRNew) <= target)
        {
            break;
        }

        const scalar beta = rzNew/max(rz, scalar(1e-30));
        for (label i = 0; i < n; ++i)
        {
            p[i] = z[i] + beta*p[i];
        }
        rz = rzNew;
    }
}


void Foam::solvers::monolithicShellRegion::solveShell
(
    const volScalarField& T,
    const boolList& isSolid,
    const volScalarField& kappaEff,
    const symmTensorField& kappaSolid,
    const volScalarField& qr
)
{
    const Time& runTime = mesh_.time();
    ITstream ddtStream(mesh_.schemes().ddt("ddt(T)"));
    const word ddtName(ddtStream);
    const bool isSteady = (ddtName == "steadyState");

    if (!isSteady && runTime.timeIndex() != curTimeIndex_)
    {
        if (curTimeIndex_ > 0)
        {
            TsOldOld_ = TsOld_;
            deltaTOld_ = runTime.deltaT0Value();
            hasOldOld_ = (deltaTOld_ > vSmall);
        }
        TsOld_ = Ts_;
        curTimeIndex_ = runTime.timeIndex();
    }

    scalarField remoteG;
    scalarField remoteT;
    updateSideCoupling
    (
        T,
        isSolid,
        kappaEff,
        kappaSolid,
        qr,
        remoteG,
        remoteT
    );

    const label nL = layers_.size();
    const label nFaces = meshFaces_.size();
    const label nTot = nL*nFaces;

    const scalar dt = max(runTime.deltaTValue(), vSmall);
    const bool useBDF2 = (!isSteady && ddtName == "backward" && hasOldOld_);
    scalar c0 = 0;
    scalar c1 = 0;
    scalar c2 = 0;
    if (!isSteady)
    {
        if (useBDF2)
        {
            const scalar r = dt/max(deltaTOld_, vSmall);
            c0 = (scalar(1) + scalar(2)*r)/(scalar(1) + r);
            c1 = scalar(1) + r;
            c2 = -r*r/(scalar(1) + r);
        }
        else
        {
            c0 = 1;
            c1 = 1;
            c2 = 0;
        }
    }

    const bool hasOuterRad =
        isPatch_
     && (outerBCType_ == OUTER_CONVECTION)
     && (emissivityExt_ > 0);
    const label maxRadPasses = hasOuterRad ? 12 : 1;

    scalarField diag(nTot, scalar(0));
    scalarField rhs(nTot, scalar(0));

    for (label pass = 0; pass < maxRadPasses; ++pass)
    {
        if (pass > 0)
        {
            updateOuterPatchBC();
        }

        diag = 0;
        rhs = 0;

        for (label ell = 0; ell < nL; ++ell)
        {
            const ShellLayer& lay = layers_[ell];
            const scalar kd = lay.kappa*lay.thickness;
            const scalar capCoeff =
                isSteady ? scalar(0) : lay.thickness*lay.rho*lay.Cv/dt;
            const label off = ell*nFaces;

            for (label i = 0; i < nFaces; ++i)
            {
                const label idx = off + i;
                diag[idx] = kd*edgeGeo_[i];
                rhs[idx] = Qface_[idx] + kd*edgeGeoT_[i];

                if (!isSteady)
                {
                    const scalar cap = capCoeff*area_[i];
                    diag[idx] += c0*cap;
                    rhs[idx] += cap*(c1*TsOld_[idx] + c2*TsOldOld_[idx]);
                }
            }

            if (kd > 0)
            {
                forAll(localLinks_, k)
                {
                    const ShellLink& lnk = localLinks_[k];
                    const scalar g = kd*lnk.geoFactor;
                    diag[off + lnk.faceA] += g;
                    diag[off + lnk.faceB] += g;
                }
                forAll(haloLinks_, k)
                {
                    const HaloLink& hl = haloLinks_[k];
                    diag[off + hl.localFace] += kd*hl.geoFactor;
                }
            }
        }

        // Interlayer through-plane diagonal contributions
        for (label ell = 0; ell < nL - 1; ++ell)
        {
            const label offA = ell*nFaces;
            const label offB = (ell + 1)*nFaces;
            for (label i = 0; i < nFaces; ++i)
            {
                const scalar g = Ginter_[offA + i];
                diag[offA + i] += g;
                diag[offB + i] += g;
            }
        }

        // Inner side (layer 0) and outer side (layer nL - 1) coupling
        const label outerOff = (nL - 1)*nFaces;
        for (label i = 0; i < nFaces; ++i)
        {
            diag[i] += G1_[i];
            rhs[i] += G1_[i]*T1_[i];

            diag[outerOff + i] += G2_[i];
            rhs[outerOff + i] += G2_[i]*T2_[i] + QextFace_[i];
        }

        solveLinearSystem(diag, rhs);

        if (!hasOuterRad)
        {
            break;
        }

        // Update outer skin temperature for exact nonlinear external radiation
        const ShellLayer& outerLayer = layers_[nL - 1];
        const scalar tNow = runTime.value();
        const scalar hConv =
            hExtFunc_.valid() ? max(hExtFunc_->value(tNow), scalar(0)) : 0;
        const scalar Ta =
            TaExtFunc_.valid() ? TaExtFunc_->value(tNow) : scalar(300);
        const scalar Trad =
            TradExtFunc_.valid() ? TradExtFunc_->value(tNow) : Ta;
        const scalar sigmaSB = constant::physicoChemical::sigma.value();
        const scalar radOmega = (pass >= 2) ? scalar(0.5) : scalar(1);

        scalar maxDiff = 0;
        for (label i = 0; i < nFaces; ++i)
        {
            const scalar hRad =
                monolithicCHT::shellRadiativeHtc
                (
                    emissivityExt_,
                    sigmaSB,
                    ToutExt_[i],
                    Trad
                );
            const scalar tNew =
                monolithicCHT::shellOuterWallTemperature
                (
                    Ts_[outerOff + i],
                    outerLayer.thickness,
                    outerLayer.kappaNormal,
                    hConv,
                    Ta,
                    hRad,
                    Trad
                );
            maxDiff = max(maxDiff, mag(tNew - ToutExt_[i]));
            ToutExt_[i] = (scalar(1) - radOmega)*ToutExt_[i] + radOmega*tNew;
        }
        reduce(maxDiff, maxOp<scalar>());
        if (maxDiff < scalar(1e-8))
        {
            break;
        }
    }
    if (hasOuterRad)
    {
        updateOuterPatchBC();
    }

    syncLayerIOFields();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::monolithicShellRegion::monolithicShellRegion
(
    const fvMesh& mesh,
    const word& name,
    const dictionary& dict,
    const volScalarField& T
)
:
    mesh_(mesh),
    name_(name),
    isPatch_(false),
    patchID_(-1),
    faceZoneID_(-1),
    RcOuter_(dict.lookupOrDefault<scalar>("RcOuter", 0)),
    outerBCType_(OUTER_CONVECTION),
    emissivityExt_(0),
    qExtIsTotalPower_(false),
    relTol_(dict.lookupOrDefault<scalar>("relTol", 1e-12)),
    absTol_(dict.lookupOrDefault<scalar>("absTol", 1e-12)),
    maxIter_(dict.lookupOrDefault<label>("maxIter", 2000)),
    Atot_(0),
    hasAnyProcBaffle_(false),
    hasAnyHalo_(false),
    deltaTOld_(0),
    hasOldOld_(false),
    curTimeIndex_(mesh.time().timeIndex()),
    nHalo_(0)
{
    if (RcOuter_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Shell '" << name_ << "' requires RcOuter >= 0."
            << exit(FatalIOError);
    }

    const bool hasPatch = dict.found("patch");
    const bool hasZone = dict.found("faceZone");
    if (hasPatch == hasZone)
    {
        FatalIOErrorInFunction(dict)
            << "Shell '" << name_
            << "' must specify exactly one of 'patch' or 'faceZone'."
            << exit(FatalIOError);
    }

    if (hasPatch)
    {
        isPatch_ = true;
        const word pName(dict.lookup<word>("patch"));
        patchID_ = mesh_.poly().boundary().findIndex(pName);
        if (patchID_ == -1)
        {
            FatalIOErrorInFunction(dict)
                << "Shell '" << name_ << "': boundary patch '" << pName
                << "' not found on mesh." << exit(FatalIOError);
        }
        const fvPatchScalarField& tPatch = T.boundaryField()[patchID_];
        if (tPatch.fixesValue() || tPatch.type() == "externalTemperature")
        {
            FatalIOErrorInFunction(dict)
                << "Shell '" << name_ << "' on boundary patch '" << pName
                << "' requires zeroGradient on region0 T (found '"
                << tPatch.type() << "'), to avoid duplicate boundary "
                << "heat flux." << exit(FatalIOError);
        }
    }
    else
    {
        isPatch_ = false;
        const word zName(dict.lookup<word>("faceZone"));
        faceZoneID_ = mesh_.faceZones().findIndex(zName);
        label foundAny = (faceZoneID_ != -1) ? 1 : 0;
        reduce(foundAny, sumOp<label>());
        if (foundAny == 0)
        {
            FatalIOErrorInFunction(dict)
                << "Shell '" << name_ << "': faceZone '" << zName
                << "' not found on mesh." << exit(FatalIOError);
        }
    }

    // Parse either multi-layer `layers ( {...} {...} );` or single-layer dict
    if (dict.found("layers"))
    {
        const List<dictionary> layerDicts(dict.lookup("layers"));
        if (layerDicts.empty())
        {
            FatalIOErrorInFunction(dict)
                << "Shell '" << name_ << "': 'layers' list must not be empty."
                << exit(FatalIOError);
        }
        layers_.setSize(layerDicts.size());
        bool anyLayerQ = false;
        forAll(layerDicts, ell)
        {
            const word defName(word("layer") + Foam::name(ell));
            layers_.set(ell, parseLayer(layerDicts[ell], defName));
            if (layers_[ell].QFunc.valid())
            {
                anyLayerQ = true;
            }
        }
        // Support top-level Q/q on multi-layer shells when no layer sets Q/q
        if (dict.found("Q") || dict.found("q"))
        {
            if (anyLayerQ)
            {
                FatalIOErrorInFunction(dict)
                    << "Shell '" << name_ << "' specifies both top-level Q/q "
                    << "and per-layer Q/q. Use one or the other."
                    << exit(FatalIOError);
            }
            if (dict.found("Q"))
            {
                layers_[0].isTotalPower = true;
                layers_[0].QFunc =
                    Function1<scalar>::New
                    (
                        "Q",
                        mesh_.time().userUnits(),
                        dimPower,
                        dict
                    );
            }
            else
            {
                layers_[0].isTotalPower = false;
                layers_[0].QFunc =
                    Function1<scalar>::New
                    (
                        "q",
                        mesh_.time().userUnits(),
                        dimPower/dimArea,
                        dict
                    );
            }
        }
    }
    else
    {
        layers_.setSize(1);
        layers_.set(0, parseLayer(dict, "layer0"));
        if (!dict.found("RcOuter"))
        {
            // Single-layer backward compatibility: Rc applies symmetrically
            RcOuter_ = layers_[0].RcInner;
        }
    }

    readOuterBC(dict);

    if (dict.found("edgeFixedT"))
    {
        const dictionary& eDict = dict.subDict("edgeFixedT");
        forAllConstIter(dictionary, eDict, iter)
        {
            const word pName = iter().keyword();
            const scalar tVal = eDict.lookup<scalar>(pName);
            edgeFixedT_.insert(pName, tVal);
        }
    }

    buildFaces();
    buildEdgeTopology();
    buildInterlayerConductances();

    const label nL = layers_.size();
    const label nFaces = meshFaces_.size();

    // Create persistent per-layer IOFields and repartition-safe surface fields
    layerT_.setSize(nL);
    layerFaceT_.setSize(nL);
    boolList faceFieldOnDisk(nL, false);
    for (label ell = 0; ell < nL; ++ell)
    {
        const word fieldName =
            (nL == 1)
          ? word("shellT_" + name_)
          : word("shellT_" + name_ + "_" + layers_[ell].name);
        const word faceFieldName =
            (nL == 1)
          ? word("shellFaceT_" + name_)
          : word("shellFaceT_" + name_ + "_" + layers_[ell].name);

        layerT_.set
        (
            ell,
            new IOField<scalar>
            (
                IOobject
                (
                    fieldName,
                    mesh_.time().name(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                0
            )
        );

        typeIOobject<surfaceScalarField> faceIO
        (
            faceFieldName,
            mesh_.time().name(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        );
        faceFieldOnDisk[ell] = faceIO.headerOk();
        layerFaceT_.set
        (
            ell,
            new surfaceScalarField
            (
                faceIO,
                mesh_,
                dimensionedScalar(dimTemperature, 300)
            )
        );
    }

    // Initialise Ts_ from loaded IOFields, reconstructed surface fields, or T
    Ts_.setSize(nL*nFaces, scalar(300));
    const scalarField& TInt = T.primitiveField();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();

    scalarField initFaceT(nFaces, scalar(300));
    for (label i = 0; i < nFaces; ++i)
    {
        const label fi = meshFaces_[i];
        if (isPatch_)
        {
            const label c = mesh_.boundary()[patchID_].faceCells()[i];
            initFaceT[i] = TInt[c];
        }
        else if (!isProcOwned_[i])
        {
            initFaceT[i] = scalar(0.5)*(TInt[own[fi]] + TInt[nei[fi]]);
        }
        else
        {
            const label pi = procPatchID_[i];
            const label lf = procLocalFace_[i];
            const label c = mesh_.boundary()[pi].faceCells()[lf];
            initFaceT[i] = TInt[c];
        }
    }

    for (label ell = 0; ell < nL; ++ell)
    {
        IOField<scalar>& lf = layerT_[ell];
        const surfaceScalarField& sf = layerFaceT_[ell];
        const label off = ell*nFaces;
        if (lf.size() == nFaces && (nFaces > 0 || !faceFieldOnDisk[ell]))
        {
            for (label i = 0; i < nFaces; ++i)
            {
                Ts_[off + i] = lf[i];
            }
        }
        else if (faceFieldOnDisk[ell])
        {
            lf.setSize(nFaces);
            for (label i = 0; i < nFaces; ++i)
            {
                scalar tv = initFaceT[i];
                if (isPatch_)
                {
                    tv = sf.boundaryField()[patchID_][i];
                }
                else if (!isProcOwned_[i])
                {
                    tv = sf.primitiveField()[meshFaces_[i]];
                }
                else
                {
                    tv = sf.boundaryField()[procPatchID_[i]][procLocalFace_[i]];
                }
                lf[i] = tv;
                Ts_[off + i] = tv;
            }
        }
        else
        {
            if (mesh_.time().value() > small && nFaces > 0)
            {
                WarningInFunction
                    << "Shell '" << name_ << "' layer '" << layers_[ell].name
                    << "' restart field missing at time " << mesh_.time().name()
                    << "; re-initialising from adjacent 3D cell T." << endl;
            }
            lf.setSize(nFaces);
            for (label i = 0; i < nFaces; ++i)
            {
                lf[i] = initFaceT[i];
                Ts_[off + i] = initFaceT[i];
            }
        }
    }

    TsOld_ = Ts_;
    TsOldOld_ = Ts_;
    ToutExt_.setSize(nFaces, scalar(300));
    const label outerOff = (nL - 1)*nFaces;
    for (label i = 0; i < nFaces; ++i)
    {
        ToutExt_[i] = Ts_[outerOff + i];
    }

    label nTotFaces = nFaces;
    reduce(nTotFaces, sumOp<label>());

    scalar totalThickness = 0;
    for (label ell = 0; ell < nL; ++ell)
    {
        totalThickness += layers_[ell].thickness;
    }

    Info<< "monolithicShellRegion '" << name_ << "': "
        << (isPatch_ ? "patch" : "faceZone")
        << ", layers=" << nL
        << ", faces=" << nTotFaces
        << ", A=" << Atot_ << " m^2"
        << ", dTot=" << totalThickness << " m";
    if (nL == 1)
    {
        Info<< ", kappa=" << layers_[0].kappa << " W/mK"
            << ", kappaNormal=" << layers_[0].kappaNormal << " W/mK";
    }
    if (isPatch_)
    {
        if (outerBCType_ == OUTER_ADIABATIC)
        {
            Info<< ", outerBC=adiabatic";
        }
        else if (outerBCType_ == OUTER_FIXED_TEMPERATURE)
        {
            Info<< ", outerBC=fixedTemperature";
        }
        else if (outerBCType_ == OUTER_FIXED_FLUX)
        {
            Info<< ", outerBC=fixedFlux";
        }
        else
        {
            Info<< ", outerBC=convection";
            if (emissivityExt_ > 0)
            {
                Info<< "+radiation(eps=" << emissivityExt_ << ")";
            }
        }
    }
    Info<< endl;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::monolithicShellRegion::~monolithicShellRegion()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::monolithicShellRegion::markDecoupledFaces
(
    boolList& internalMask,
    boolList& boundaryMask
) const
{
    if (isPatch_)
    {
        return;
    }

    forAll(meshFaces_, i)
    {
        if (!isProcOwned_[i])
        {
            internalMask[meshFaces_[i]] = true;
        }
        else
        {
            boundaryMask[procBfi_[i]] = true;
        }
    }
    forAll(remoteSides_, idx)
    {
        boundaryMask[remoteSides_[idx].bfi] = true;
    }
}


void Foam::solvers::monolithicShellRegion::zeroDecoupledKappa
(
    surfaceScalarField& kappaFace
) const
{
    if (isPatch_)
    {
        return;
    }

    scalarField& kInt = kappaFace.primitiveFieldRef();
    forAll(meshFaces_, i)
    {
        if (!isProcOwned_[i])
        {
            kInt[meshFaces_[i]] = 0;
        }
        else
        {
            kappaFace.boundaryFieldRef()[procPatchID_[i]][procLocalFace_[i]] =
                0;
        }
    }
    forAll(remoteSides_, idx)
    {
        const RemoteCoupledSide& rs = remoteSides_[idx];
        kappaFace.boundaryFieldRef()[rs.patchi][rs.localFacei] = 0;
    }
}


void Foam::solvers::monolithicShellRegion::solveAndCouple
(
    const volScalarField& T,
    const boolList& isSolid,
    const volScalarField& kappaEff,
    const symmTensorField& kappaSolid,
    const volScalarField& qr,
    volScalarField& shellSu,
    volScalarField& shellSp
)
{
    solveShell(T, isSolid, kappaEff, kappaSolid, qr);

    // Couple layer 0 to logical Side 1 and layer L-1 to logical Side 2
    const label nL = layers_.size();
    const label n = meshFaces_.size();
    const label outerOff = (nL - 1)*n;
    const ShellLayer& innerLayer = layers_[0];
    const ShellLayer& outerLayer = layers_[nL - 1];

    scalarField& suInt = shellSu.primitiveFieldRef();
    scalarField& spInt = shellSp.primitiveFieldRef();
    const scalarField& V = mesh_.V().primitiveField();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();

    if (isPatch_)
    {
        const labelUList& fCells = mesh_.boundary()[patchID_].faceCells();
        for (label i = 0; i < n; ++i)
        {
            const label c = fCells[i];
            const scalar gOverV = G1_[i]/V[c];
            suInt[c] += gOverV*Ts_[i];
            spInt[c] -= gOverV;
        }
    }
    else
    {
        const label nBnd = mesh_.nFaces() - mesh_.nInternalFaces();
        const bool hasProcBaffle = Pstream::parRun() && hasAnyProcBaffle_;
        scalarField bndTsRemote(hasProcBaffle ? nBnd : 0, scalar(0));

        for (label i = 0; i < n; ++i)
        {
            const label fi = meshFaces_[i];
            const bool isFlip = faceFlipped_[i];
            if (!isProcOwned_[i])
            {
                const label c1 = isFlip ? nei[fi] : own[fi];
                const label c2 = isFlip ? own[fi] : nei[fi];
                const scalar g1OverV = G1_[i]/V[c1];
                const scalar g2OverV = G2_[i]/V[c2];
                suInt[c1] += g1OverV*Ts_[i];
                spInt[c1] -= g1OverV;
                suInt[c2] += g2OverV*Ts_[outerOff + i];
                spInt[c2] -= g2OverV;
            }
            else
            {
                const label pi = procPatchID_[i];
                const label lf = procLocalFace_[i];
                const label c = mesh_.boundary()[pi].faceCells()[lf];
                if (!isFlip)
                {
                    const scalar g1OverV = G1_[i]/V[c];
                    suInt[c] += g1OverV*Ts_[i];
                    spInt[c] -= g1OverV;
                    bndTsRemote[procBfi_[i]] = Ts_[outerOff + i];
                }
                else
                {
                    const scalar g2OverV = G2_[i]/V[c];
                    suInt[c] += g2OverV*Ts_[outerOff + i];
                    spInt[c] -= g2OverV;
                    bndTsRemote[procBfi_[i]] = Ts_[i];
                }
            }
        }

        if (hasProcBaffle)
        {
            syncTools::swapBoundaryFaceList(mesh_, bndTsRemote);
            const scalarField& kInt = kappaEff.primitiveField();
            forAll(remoteSides_, idx)
            {
                const RemoteCoupledSide& rs = remoteSides_[idx];
                const vector nf =
                    mesh_.Sf().boundaryField()[rs.patchi][rs.localFacei]
                   /max(rs.area, vSmall);
                const scalar kC =
                    cellNormalKappa
                    (
                        rs.ownerCelli,
                        nf,
                        isSolid,
                        kInt,
                        kappaSolid
                    );
                const bool isSide1 = !rs.flipped;
                const ShellLayer& lay = isSide1 ? innerLayer : outerLayer;
                const scalar rcSide = isSide1 ? innerLayer.RcInner : RcOuter_;
                const scalar gSide =
                    monolithicCHT::shellSideConductance
                    (
                        rs.area,
                        rs.deltaOwn,
                        kC,
                        lay.thickness,
                        lay.kappaNormal,
                        rcSide
                    );
                const scalar gOverV = gSide/V[rs.ownerCelli];
                suInt[rs.ownerCelli] += gOverV*bndTsRemote[rs.bfi];
                spInt[rs.ownerCelli] -= gOverV;
            }
        }
    }
}


Foam::tmp<Foam::scalarField>
Foam::solvers::monolithicShellRegion::patchInnerTemperatures
(
    const volScalarField& T,
    const boolList& isSolid,
    const volScalarField& kappaEff,
    const symmTensorField& kappaSolid
) const
{
    tmp<scalarField> tTw(new scalarField(meshFaces_.size(), scalar(0)));
    if (!isPatch_)
    {
        return tTw;
    }

    const ShellLayer& innerLayer = layers_[0];
    scalarField& Tw = tTw.ref();
    const scalarField& TInt = T.primitiveField();
    const labelUList& fCells = mesh_.boundary()[patchID_].faceCells();
    const vectorField& pSf = mesh_.Sf().boundaryField()[patchID_];
    const scalarField& pMagSf = mesh_.magSf().boundaryField()[patchID_];
    const fvPatchScalarField& kPatch = kappaEff.boundaryField()[patchID_];

    forAll(Tw, i)
    {
        const label c = fCells[i];
        const vector nf = pSf[i]/max(pMagSf[i], vSmall);
        const scalar kC =
            isSolid[c]
          ? monolithicCHT::normalConductivity(kappaSolid[c], nf)
          : max(kPatch[i], scalar(1e-30));
        Tw[i] =
            monolithicCHT::shellInnerWallTemperature
            (
                TInt[c],
                Ts_[i],
                deltaOwn_[i],
                kC,
                innerLayer.thickness,
                innerLayer.kappaNormal,
                innerLayer.RcInner
            );
    }
    return tTw;
}


void Foam::solvers::monolithicShellRegion::postUpdate
(
    volScalarField& T,
    const boolList& isSolid,
    const volScalarField& kappaEff,
    const symmTensorField& kappaSolid,
    const volScalarField& qr,
    const bool logSummary
)
{
    solveShell(T, isSolid, kappaEff, kappaSolid, qr);

    if (isPatch_)
    {
        const tmp<scalarField> tTw =
            patchInnerTemperatures(T, isSolid, kappaEff, kappaSolid);
        T.boundaryFieldRef()[patchID_] == tTw();
    }

    if (!logSummary)
    {
        return;
    }

    const label nL = layers_.size();
    const label nFaces = meshFaces_.size();
    const label outerOff = (nL - 1)*nFaces;

    scalar tMin = great;
    scalar tMax = -great;
    scalar tAreaSum = 0;
    scalar qSrc = 0;
    scalar qSide1 = 0;
    scalar qSide2 = 0;
    scalar qEdge = 0;

    for (label i = 0; i < nFaces; ++i)
    {
        qSide1 += G1_[i]*(Ts_[i] - T1_[i]);
        qSide2 += G2_[i]*(Ts_[outerOff + i] - T2_[i]) - QextFace_[i];
    }

    for (label ell = 0; ell < nL; ++ell)
    {
        const scalar kd = layers_[ell].kappa*layers_[ell].thickness;
        const label off = ell*nFaces;
        for (label i = 0; i < nFaces; ++i)
        {
            const scalar ts = Ts_[off + i];
            tMin = min(tMin, ts);
            tMax = max(tMax, ts);
            tAreaSum += ts*area_[i];
            qSrc += Qface_[off + i];
            qEdge += kd*(edgeGeo_[i]*ts - edgeGeoT_[i]);
        }
    }

    reduce(tMin, minOp<scalar>());
    reduce(tMax, maxOp<scalar>());
    reduce(tAreaSum, sumOp<scalar>());
    reduce(qSrc, sumOp<scalar>());
    reduce(qSide1, sumOp<scalar>());
    reduce(qSide2, sumOp<scalar>());
    reduce(qEdge, sumOp<scalar>());

    const scalar tMean = tAreaSum/max(scalar(nL)*Atot_, vSmall);
    Info<< "monolithicShell '" << name_
        << "': T min/mean/max = " << tMin << " / " << tMean << " / " << tMax
        << " K, Qsrc=" << qSrc
        << " W, Q1=" << qSide1
        << " W, Q2=" << qSide2
        << " W, Qedge=" << qEdge << " W" << endl;

    if (nL > 1)
    {
        for (label ell = 0; ell < nL; ++ell)
        {
            scalar lMin = great;
            scalar lMax = -great;
            scalar lAreaSum = 0;
            const label off = ell*nFaces;
            for (label i = 0; i < nFaces; ++i)
            {
                const scalar ts = Ts_[off + i];
                lMin = min(lMin, ts);
                lMax = max(lMax, ts);
                lAreaSum += ts*area_[i];
            }
            reduce(lMin, minOp<scalar>());
            reduce(lMax, maxOp<scalar>());
            reduce(lAreaSum, sumOp<scalar>());
            const scalar lMean = lAreaSum/max(Atot_, vSmall);
            Info<< "  layer '" << layers_[ell].name
                << "': T min/mean/max = " << lMin << " / " << lMean
                << " / " << lMax << " K" << endl;
        }
    }
}


// ************************************************************************* //
