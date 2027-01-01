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
    DynamicList<bool> procOwned;
    DynamicList<label> procPi;
    DynamicList<label> procLf;
    DynamicList<label> procBfi;
    DynamicList<scalar> areas;
    DynamicList<scalar> dOwn;
    DynamicList<scalar> dNei;
    DynamicList<RemoteCoupledSide> remote;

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
        const labelList& zFaces = mesh_.faceZones()[faceZoneID_];
        forAll(zFaces, i)
        {
            const label fi = zFaces[i];
            if (fi < mesh_.nInternalFaces())
            {
                const vector nf = SfInt[fi]/max(magSfInt[fi], vSmall);
                const scalar dO =
                    max(mag((CfInt[fi] - C[own[fi]]) & nf), scalar(1e-12));
                const scalar dN =
                    max(mag((C[nei[fi]] - CfInt[fi]) & nf), scalar(1e-12));

                faces.append(fi);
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

                if (ppp.myProcNo() < ppp.neighbProcNo())
                {
                    faces.append(fi);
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
                    remote.append(rec);
                }
            }
        }
    }

    meshFaces_.transfer(faces);
    isProcOwned_.transfer(procOwned);
    procPatchID_.transfer(procPi);
    procLocalFace_.transfer(procLf);
    procBfi_.transfer(procBfi);
    area_.transfer(areas);
    deltaOwn_.transfer(dOwn);
    deltaNei_.transfer(dNei);
    remoteSides_.transfer(remote);

    Atot_ = sum(area_);
    reduce(Atot_, sumOp<scalar>());
}


void Foam::solvers::monolithicShellRegion::buildEdgeTopology()
{
    const label nLocal = meshFaces_.size();
    edgeG_.setSize(nLocal, scalar(0));
    edgeGT_.setSize(nLocal, scalar(0));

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

    // Collect local shell faces attached to each mesh edge
    List<DynamicList<label>> edgeShellFaces(mesh_.nEdges());
    List<DynamicList<scalar>> edgeShellG(mesh_.nEdges());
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
            const scalar gHalf =
                monolithicCHT::shellHalfEdgeConductance
                (
                    thickness_,
                    kappa_,
                    L,
                    dPerp
                );

            if (edgeHasFixT[ei])
            {
                edgeG_[i] += gHalf;
                edgeGT_[i] += gHalf*edgeFixTemp[ei];
                continue;
            }

            if (edgeShellFaces[ei].empty())
            {
                activeEdges.append(ei);
            }
            edgeShellFaces[ei].append(i);
            edgeShellG[ei].append(gHalf);
        }
    }

    DynamicList<ShellLink> links;

    // Processor-edge stubs for MPI matching (canonical endpoint coordinates)
    DynamicList<point> localPMin;
    DynamicList<point> localPMax;
    DynamicList<label> localStubFace;
    DynamicList<scalar> localStubG;

    forAll(activeEdges, idx)
    {
        const label ei = activeEdges[idx];
        const DynamicList<label>& sFaces = edgeShellFaces[ei];
        const DynamicList<scalar>& sG = edgeShellG[ei];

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
                localStubG.append(sG[k]);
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
                lnk.conductance = sG[a]*sG[b]*invGSum;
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
        allG[myProc] = localStubG;

        Pstream::gatherList(allPMin);
        Pstream::scatterList(allPMin);
        Pstream::gatherList(allPMax);
        Pstream::scatterList(allPMax);
        Pstream::gatherList(allFace);
        Pstream::scatterList(allFace);
        Pstream::gatherList(allG);
        Pstream::scatterList(allG);

        // Temporary raw remote links before assigning halo slot indices
        DynamicList<label> rawLocalFace;
        DynamicList<label> rawRemoteProc;
        DynamicList<label> rawRemoteFace;
        DynamicList<scalar> rawCond;

        for (label ls = 0; ls < localStubFace.size(); ++ls)
        {
            const point& p0 = localPMin[ls];
            const point& p1 = localPMax[ls];
            const scalar tol = scalar(1e-6)*max(mag(p1 - p0), scalar(1e-6));
            const label fA = localStubFace[ls];
            const scalar gA = localStubG[ls];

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
                const scalar Gij = gA*matchG[m]*invGSum;
                if (mp == myProc)
                {
                    if (mf > fA)
                    {
                        ShellLink lnk;
                        lnk.faceA = fA;
                        lnk.faceB = mf;
                        lnk.conductance = Gij;
                        links.append(lnk);
                    }
                }
                else
                {
                    rawLocalFace.append(fA);
                    rawRemoteProc.append(mp);
                    rawRemoteFace.append(mf);
                    rawCond.append(Gij);
                }
            }
        }

        // Deduplicate requested remote faces per remote processor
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

        // Build final haloLinks_ with flat haloIndex
        DynamicList<HaloLink> hLinks;
        forAll(rawLocalFace, k)
        {
            const label rp = rawRemoteProc[k];
            const label rf = rawRemoteFace[k];
            HaloLink hl;
            hl.localFace = rawLocalFace[k];
            hl.haloIndex = haloOffsets_[rp] + remoteSlotMap[rp][rf];
            hl.conductance = rawCond[k];
            hLinks.append(hl);
        }
        haloLinks_.transfer(hLinks);

        // Exchange requested face lists so each rank builds exact sendFaces_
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

    localLinks_.transfer(links);
}


void Foam::solvers::monolithicShellRegion::exchangeHalo
(
    const scalarField& localVec,
    scalarField& haloVals
) const
{
    haloVals.setSize(nHalo_);
    if (!Pstream::parRun())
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
            forAll(sFaces, k)
            {
                toProc << localVec[sFaces[k]];
            }
        }
    }
    pBufs.finishedSends();

    for (label p = 0; p < nProcs; ++p)
    {
        if (p != myProc && recvCounts_[p] > 0)
        {
            UIPstream fromProc(p, pBufs);
            const label off = haloOffsets_[p];
            for (label k = 0; k < recvCounts_[p]; ++k)
            {
                fromProc >> haloVals[off + k];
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
    const vectorField& kappaSolidVec
) const
{
    if (isSolid[celli])
    {
        return monolithicCHT::normalConductivity
        (
            kappaSolidVec[celli],
            unitNormal
        );
    }
    return max(kappaEff[celli], scalar(1e-30));
}


void Foam::solvers::monolithicShellRegion::updateSideCoupling
(
    const volScalarField& T,
    const boolList& isSolid,
    const volScalarField& kappaEff,
    const vectorField& kappaSolidVec,
    scalarField& remoteG,
    scalarField& remoteT
)
{
    const label nLocal = meshFaces_.size();
    G1_.setSize(nLocal, scalar(0));
    G2_.setSize(nLocal, scalar(0));
    T1_.setSize(nLocal, scalar(0));
    T2_.setSize(nLocal, scalar(0));
    Qface_.setSize(nLocal, scalar(0));

    const scalarField& TInt = T.primitiveField();
    const scalarField& kInt = kappaEff.primitiveField();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const vectorField& SfInt = mesh_.Sf().primitiveField();
    const scalarField& magSfInt = mesh_.magSf().primitiveField();

    const scalar tNow = mesh_.time().value();
    scalar qSurf = 0;
    if (QFunc_.valid())
    {
        const scalar val = QFunc_->value(tNow);
        qSurf = isTotalPower_ ? val/max(Atot_, vSmall) : val;
    }

    // Prepare boundary swap buffers for processor-boundary faceZone shells
    const label nBnd = mesh_.nFaces() - mesh_.nInternalFaces();
    const bool hasProcBaffle =
        !isPatch_ && Pstream::parRun() && (nBnd > 0);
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
                    kappaSolidVec
                );
            remoteG[rs.bfi] =
                monolithicCHT::shellSideConductance
                (
                    rs.area,
                    rs.deltaOwn,
                    kC,
                    thickness_,
                    kappaNormal_,
                    Rc_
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

        for (label i = 0; i < nLocal; ++i)
        {
            const label c = fCells[i];
            const vector nf = pSf[i]/max(pMagSf[i], vSmall);
            const scalar kC =
                isSolid[c]
              ? monolithicCHT::normalConductivity(kappaSolidVec[c], nf)
              : max(kPatch[i], scalar(1e-30));

            G1_[i] =
                monolithicCHT::shellSideConductance
                (
                    area_[i],
                    deltaOwn_[i],
                    kC,
                    thickness_,
                    kappaNormal_,
                    Rc_
                );
            T1_[i] = TInt[c];

            G2_[i] =
                monolithicCHT::shellExteriorConductance
                (
                    area_[i],
                    hExt_,
                    thickness_,
                    kappaNormal_
                );
            T2_[i] = TaExt_;
            Qface_[i] = qSurf*area_[i];
        }
    }
    else
    {
        for (label i = 0; i < nLocal; ++i)
        {
            const label fi = meshFaces_[i];
            Qface_[i] = qSurf*area_[i];

            if (!isProcOwned_[i])
            {
                const label o = own[fi];
                const label n = nei[fi];
                const vector nf = SfInt[fi]/max(magSfInt[fi], vSmall);
                const scalar kO =
                    cellNormalKappa(o, nf, isSolid, kInt, kappaSolidVec);
                const scalar kN =
                    cellNormalKappa(n, nf, isSolid, kInt, kappaSolidVec);

                G1_[i] =
                    monolithicCHT::shellSideConductance
                    (
                        area_[i],
                        deltaOwn_[i],
                        kO,
                        thickness_,
                        kappaNormal_,
                        Rc_
                    );
                T1_[i] = TInt[o];

                G2_[i] =
                    monolithicCHT::shellSideConductance
                    (
                        area_[i],
                        deltaNei_[i],
                        kN,
                        thickness_,
                        kappaNormal_,
                        Rc_
                    );
                T2_[i] = TInt[n];
            }
            else
            {
                const label pi = procPatchID_[i];
                const label lf = procLocalFace_[i];
                const label c = mesh_.boundary()[pi].faceCells()[lf];
                const vector nf =
                    mesh_.Sf().boundaryField()[pi][lf]/max(area_[i], vSmall);
                const scalar kO =
                    cellNormalKappa(c, nf, isSolid, kInt, kappaSolidVec);

                G1_[i] =
                    monolithicCHT::shellSideConductance
                    (
                        area_[i],
                        deltaOwn_[i],
                        kO,
                        thickness_,
                        kappaNormal_,
                        Rc_
                    );
                T1_[i] = TInt[c];

                G2_[i] = remoteG[procBfi_[i]];
                T2_[i] = remoteT[procBfi_[i]];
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
    const label n = Ts_.size();
    scalarField r(n, scalar(0));
    scalarField z(n, scalar(0));
    scalarField p(n, scalar(0));
    scalarField Ap(n, scalar(0));
    scalarField invDiag(n, scalar(0));
    scalarField halo(nHalo_, scalar(0));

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
    forAll(localLinks_, k)
    {
        const ShellLink& lnk = localLinks_[k];
        r[lnk.faceA] += lnk.conductance*Ts_[lnk.faceB];
        r[lnk.faceB] += lnk.conductance*Ts_[lnk.faceA];
    }
    forAll(haloLinks_, k)
    {
        const HaloLink& hl = haloLinks_[k];
        r[hl.localFace] += hl.conductance*halo[hl.haloIndex];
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
        forAll(localLinks_, k)
        {
            const ShellLink& lnk = localLinks_[k];
            Ap[lnk.faceA] -= lnk.conductance*p[lnk.faceB];
            Ap[lnk.faceB] -= lnk.conductance*p[lnk.faceA];
        }
        forAll(haloLinks_, k)
        {
            const HaloLink& hl = haloLinks_[k];
            Ap[hl.localFace] -= hl.conductance*halo[hl.haloIndex];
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
    thickness_(dict.lookup<scalar>("thickness")),
    kappa_(dict.lookup<scalar>("kappa")),
    kappaNormal_(dict.lookupOrDefault<scalar>("kappaNormal", kappa_)),
    rho_(dict.lookupOrDefault<scalar>("rho", 2700)),
    Cv_(dict.lookupOrDefault<scalar>("Cv", 900)),
    hExt_(dict.lookupOrDefault<scalar>("h", 0)),
    TaExt_(dict.lookupOrDefault<scalar>("Ta", 300)),
    Rc_(dict.lookupOrDefault<scalar>("Rc", 0)),
    relTol_(dict.lookupOrDefault<scalar>("relTol", 1e-12)),
    absTol_(dict.lookupOrDefault<scalar>("absTol", 1e-12)),
    maxIter_(dict.lookupOrDefault<label>("maxIter", 2000)),
    QFunc_(nullptr),
    isTotalPower_(false),
    Atot_(0),
    Ts_
    (
        IOobject
        (
            "shellT_" + name,
            mesh.time().name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        0
    ),
    deltaTOld_(0),
    hasOldOld_(false),
    curTimeIndex_(mesh.time().timeIndex()),
    nHalo_(0)
{
    if (thickness_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "Shell '" << name_ << "' thickness must be > 0, got "
            << thickness_ << exit(FatalIOError);
    }
    if (kappa_ < 0 || kappaNormal_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "Shell '" << name_
            << "' requires kappa >= 0 and kappaNormal > 0."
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

    if (dict.found("Q"))
    {
        isTotalPower_ = true;
        QFunc_ =
            Function1<scalar>::New
            (
                "Q",
                mesh_.time().userUnits(),
                dimPower,
                dict
            );
    }
    else if (dict.found("q"))
    {
        isTotalPower_ = false;
        QFunc_ =
            Function1<scalar>::New
            (
                "q",
                mesh_.time().userUnits(),
                dimPower/dimArea,
                dict
            );
    }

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

    // Initialise Ts_ from adjacent 3D cells unless loaded on restart
    if (Ts_.size() != meshFaces_.size())
    {
        Ts_.setSize(meshFaces_.size());
        const scalarField& TInt = T.primitiveField();
        const labelUList& own = mesh_.owner();
        const labelUList& nei = mesh_.neighbour();

        forAll(meshFaces_, i)
        {
            const label fi = meshFaces_[i];
            if (isPatch_)
            {
                const label c = mesh_.boundary()[patchID_].faceCells()[i];
                Ts_[i] = TInt[c];
            }
            else if (!isProcOwned_[i])
            {
                Ts_[i] = scalar(0.5)*(TInt[own[fi]] + TInt[nei[fi]]);
            }
            else
            {
                const label pi = procPatchID_[i];
                const label lf = procLocalFace_[i];
                const label c = mesh_.boundary()[pi].faceCells()[lf];
                Ts_[i] = TInt[c];
            }
        }
    }

    TsOld_ = Ts_;
    TsOldOld_ = Ts_;

    label nTotFaces = meshFaces_.size();
    reduce(nTotFaces, sumOp<label>());

    Info<< "monolithicShellRegion '" << name_ << "': "
        << (isPatch_ ? "patch" : "faceZone")
        << ", faces=" << nTotFaces
        << ", A=" << Atot_ << " m^2"
        << ", d=" << thickness_ << " m"
        << ", kappa=" << kappa_ << " W/mK"
        << ", kappaNormal=" << kappaNormal_ << " W/mK";
    if (isPatch_ && hExt_ > 0)
    {
        Info<< ", hExt=" << hExt_ << " W/m^2K, Ta=" << TaExt_ << " K";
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


void Foam::solvers::monolithicShellRegion::solveShell
(
    const volScalarField& T,
    const boolList& isSolid,
    const volScalarField& kappaEff,
    const vectorField& kappaSolidVec
)
{
    const Time& runTime = mesh_.time();
    ITstream ddtStream(mesh_.schemes().ddt("ddt(rhoC,T)"));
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
    updateSideCoupling(T, isSolid, kappaEff, kappaSolidVec, remoteG, remoteT);

    const label n = meshFaces_.size();
    scalarField diag(n, scalar(0));
    scalarField rhs(n, scalar(0));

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

    for (label i = 0; i < n; ++i)
    {
        diag[i] = G1_[i] + G2_[i] + edgeG_[i];
        rhs[i] = Qface_[i] + G1_[i]*T1_[i] + G2_[i]*T2_[i] + edgeGT_[i];

        if (!isSteady)
        {
            const scalar cap = thickness_*rho_*Cv_*area_[i]/dt;
            diag[i] += c0*cap;
            rhs[i] += cap*(c1*TsOld_[i] + c2*TsOldOld_[i]);
        }
    }

    forAll(localLinks_, k)
    {
        const ShellLink& lnk = localLinks_[k];
        diag[lnk.faceA] += lnk.conductance;
        diag[lnk.faceB] += lnk.conductance;
    }
    forAll(haloLinks_, k)
    {
        const HaloLink& hl = haloLinks_[k];
        diag[hl.localFace] += hl.conductance;
    }

    solveLinearSystem(diag, rhs);
}


void Foam::solvers::monolithicShellRegion::solveAndCouple
(
    const volScalarField& T,
    const boolList& isSolid,
    const volScalarField& kappaEff,
    const vectorField& kappaSolidVec,
    volScalarField& shellSu,
    volScalarField& shellSp
)
{
    solveShell(T, isSolid, kappaEff, kappaSolidVec);

    // Couple solved shell temperatures into 3D region0 Robin source terms
    const label n = meshFaces_.size();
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
        // Exchange solved Ts_ across processor-boundary baffle faces
        const label nBnd = mesh_.nFaces() - mesh_.nInternalFaces();
        const bool hasProcBaffle = Pstream::parRun() && (nBnd > 0);
        scalarField bndTs(hasProcBaffle ? nBnd : 0, scalar(0));

        for (label i = 0; i < n; ++i)
        {
            const label fi = meshFaces_[i];
            if (!isProcOwned_[i])
            {
                const label o = own[fi];
                const label nCell = nei[fi];
                const scalar g1OverV = G1_[i]/V[o];
                const scalar g2OverV = G2_[i]/V[nCell];
                suInt[o] += g1OverV*Ts_[i];
                spInt[o] -= g1OverV;
                suInt[nCell] += g2OverV*Ts_[i];
                spInt[nCell] -= g2OverV;
            }
            else
            {
                const label pi = procPatchID_[i];
                const label lf = procLocalFace_[i];
                const label c = mesh_.boundary()[pi].faceCells()[lf];
                const scalar g1OverV = G1_[i]/V[c];
                suInt[c] += g1OverV*Ts_[i];
                spInt[c] -= g1OverV;
                bndTs[procBfi_[i]] = Ts_[i];
            }
        }

        if (hasProcBaffle)
        {
            syncTools::swapBoundaryFaceList(mesh_, bndTs);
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
                        kappaSolidVec
                    );
                const scalar gSide =
                    monolithicCHT::shellSideConductance
                    (
                        rs.area,
                        rs.deltaOwn,
                        kC,
                        thickness_,
                        kappaNormal_,
                        Rc_
                    );
                const scalar gOverV = gSide/V[rs.ownerCelli];
                suInt[rs.ownerCelli] += gOverV*bndTs[rs.bfi];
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
    const vectorField& kappaSolidVec
) const
{
    tmp<scalarField> tTw(new scalarField(meshFaces_.size(), scalar(0)));
    if (!isPatch_)
    {
        return tTw;
    }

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
          ? monolithicCHT::normalConductivity(kappaSolidVec[c], nf)
          : max(kPatch[i], scalar(1e-30));
        Tw[i] =
            monolithicCHT::shellInnerWallTemperature
            (
                TInt[c],
                Ts_[i],
                deltaOwn_[i],
                kC,
                thickness_,
                kappaNormal_,
                Rc_
            );
    }
    return tTw;
}


void Foam::solvers::monolithicShellRegion::postUpdate
(
    volScalarField& T,
    const boolList& isSolid,
    const volScalarField& kappaEff,
    const vectorField& kappaSolidVec,
    const bool logSummary
)
{
    solveShell(T, isSolid, kappaEff, kappaSolidVec);

    if (isPatch_)
    {
        const tmp<scalarField> tTw =
            patchInnerTemperatures(T, isSolid, kappaEff, kappaSolidVec);
        T.boundaryFieldRef()[patchID_] == tTw();
    }

    if (!logSummary)
    {
        return;
    }

    scalar tMin = great;
    scalar tMax = -great;
    scalar tAreaSum = 0;
    scalar qSrc = 0;
    scalar qSide1 = 0;
    scalar qSide2 = 0;
    scalar qEdge = 0;

    forAll(Ts_, i)
    {
        tMin = min(tMin, Ts_[i]);
        tMax = max(tMax, Ts_[i]);
        tAreaSum += Ts_[i]*area_[i];
        qSrc += Qface_[i];
        qSide1 += G1_[i]*(Ts_[i] - T1_[i]);
        qSide2 += G2_[i]*(Ts_[i] - T2_[i]);
        qEdge += edgeG_[i]*Ts_[i] - edgeGT_[i];
    }

    reduce(tMin, minOp<scalar>());
    reduce(tMax, maxOp<scalar>());
    reduce(tAreaSum, sumOp<scalar>());
    reduce(qSrc, sumOp<scalar>());
    reduce(qSide1, sumOp<scalar>());
    reduce(qSide2, sumOp<scalar>());
    reduce(qEdge, sumOp<scalar>());

    const scalar tMean = tAreaSum/max(Atot_, vSmall);
    Info<< "monolithicShell '" << name_
        << "': T min/mean/max = " << tMin << " / " << tMean << " / " << tMax
        << " K, Qsrc=" << qSrc
        << " W, Q1=" << qSide1
        << " W, Q2=" << qSide2
        << " W, Qedge=" << qEdge << " W" << endl;
}


// ************************************************************************* //
