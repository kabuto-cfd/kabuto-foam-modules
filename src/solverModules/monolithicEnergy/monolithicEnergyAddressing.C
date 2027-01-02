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

#include "monolithicEnergy.H"
#include "monolithicInterfaceMath.H"
#include "labelIOList.H"
#include "syncTools.H"
#include "IFstream.H"
#include "HashTable.H"

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

Foam::label Foam::solvers::monolithicEnergy::getOrAddZoneTag
(
    DynamicList<word>& tagNames,
    const word& zName
)
{
    forAll(tagNames, i)
    {
        if (tagNames[i] == zName)
        {
            return i;
        }
    }
    const label id = tagNames.size();
    tagNames.append(zName);
    return id;
}


Foam::label Foam::solvers::monolithicEnergy::findZoneTag
(
    const word& zName
) const
{
    if (zName == fluidRegionName_ || zName == "fluid")
    {
        return -1;
    }
    forAll(solidZoneNames_, i)
    {
        if (solidZoneNames_[i] == zName)
        {
            return i;
        }
    }
    return -2;
}


Foam::scalar Foam::solvers::monolithicEnergy::lookupPairRc
(
    const label tagA,
    const label tagB
) const
{
    scalar rc = 0;
    forAll(zonePairRcs_, i)
    {
        const ZonePairRc& zp = zonePairRcs_[i];
        if
        (
            (zp.tagA == tagA && zp.tagB == tagB)
         || (zp.tagA == tagB && zp.tagB == tagA)
        )
        {
            rc = max(rc, zp.Rc);
        }
    }
    return rc;
}


Foam::labelList Foam::solvers::monolithicEnergy::readGlobalLabelList
(
    const fileName& filePath
)
{
    IFstream is(filePath);
    if (!is.good())
    {
        FatalErrorInFunction
            << "Cannot open global addressing file: " << filePath
            << exit(FatalError);
    }

    token tok(is);
    if (tok.isWord() && tok.wordToken() == "FoamFile")
    {
        token brace(is);
        if
        (
            !brace.isPunctuation()
         || brace.pToken() != token::BEGIN_BLOCK
        )
        {
            FatalIOErrorInFunction(is)
                << "Expected '{' after FoamFile in " << filePath
                << exit(FatalIOError);
        }
        int depth = 1;
        while (depth > 0 && is.good())
        {
            token t(is);
            if (t.isPunctuation())
            {
                if (t.pToken() == token::BEGIN_BLOCK)
                {
                    depth++;
                }
                else if (t.pToken() == token::END_BLOCK)
                {
                    depth--;
                }
            }
        }
    }
    else
    {
        is.putBack(tok);
    }

    labelList list(is);
    return list;
}


void Foam::solvers::monolithicEnergy::initAddressing()
{
    if (addressingReady_)
    {
        return;
    }

    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fluidRegionName_);

    if (!Pstream::parRun())
    {
        const labelIOList cellAddr
        (
            IOobject
            (
                "cellRegionAddressing",
                runTime.constant(),
                fluidRegionName_/polyMesh::meshSubDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        const labelIOList faceAddr
        (
            IOobject
            (
                "faceRegionAddressing",
                runTime.constant(),
                fluidRegionName_/polyMesh::meshSubDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        if
        (
            cellAddr.size() != fluidMesh.nCells()
         || faceAddr.size() != fluidMesh.nFaces()
        )
        {
            FatalErrorInFunction
                << "Addressing size mismatch: cellAddr=" << cellAddr.size()
                << " (fluid nCells=" << fluidMesh.nCells() << "), faceAddr="
                << faceAddr.size() << " (fluid nFaces=" << fluidMesh.nFaces()
                << ")" << exit(FatalError);
        }

        fluidToFullCell_ = cellAddr;
        fluidToFullFace_.setSize(faceAddr.size());
        fluidFaceFlipped_.setSize(faceAddr.size(), false);
        forAll(faceAddr, ff)
        {
            const label code = faceAddr[ff];
            if (code > 0)
            {
                fluidToFullFace_[ff] = code - 1;
                fluidFaceFlipped_[ff] = false;
            }
            else if (code < 0)
            {
                fluidToFullFace_[ff] = -code - 1;
                fluidFaceFlipped_[ff] = true;
            }
            else
            {
                FatalErrorInFunction
                    << "Zero entry in faceRegionAddressing at " << ff
                    << exit(FatalError);
            }
        }
    }
    else
    {
        const fileName globalMeshDir
        (
            runTime.rootPath()/runTime.globalCaseName()/runTime.constant()
           /fluidRegionName_/polyMesh::meshSubDir
        );
        const labelList globalCellRegAddr
        (
            readGlobalLabelList(globalMeshDir/"cellRegionAddressing")
        );
        const labelList globalFaceRegAddr
        (
            readGlobalLabelList(globalMeshDir/"faceRegionAddressing")
        );

        const labelIOList fullCellProcAddr
        (
            IOobject
            (
                "cellProcAddressing",
                runTime.constant(),
                polyMesh::meshSubDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        const labelIOList fullFaceProcAddr
        (
            IOobject
            (
                "faceProcAddressing",
                runTime.constant(),
                polyMesh::meshSubDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        const labelIOList fluidCellProcAddr
        (
            IOobject
            (
                "cellProcAddressing",
                runTime.constant(),
                fluidRegionName_/polyMesh::meshSubDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        const labelIOList fluidFaceProcAddr
        (
            IOobject
            (
                "faceProcAddressing",
                runTime.constant(),
                fluidRegionName_/polyMesh::meshSubDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        Map<label> globalToLocalFullCell(2*fullCellProcAddr.size());
        forAll(fullCellProcAddr, lc)
        {
            globalToLocalFullCell.insert(fullCellProcAddr[lc], lc);
        }

        Map<label> globalToLocalFullFace(2*fullFaceProcAddr.size());
        forAll(fullFaceProcAddr, lf)
        {
            const label code = fullFaceProcAddr[lf];
            const label gf = mag(code) - 1;
            globalToLocalFullFace.insert(gf, code > 0 ? (lf + 1) : -(lf + 1));
        }

        fluidToFullCell_.setSize(fluidMesh.nCells(), -1);
        forAll(fluidCellProcAddr, fc)
        {
            const label gFluidC = fluidCellProcAddr[fc];
            const label gFullC = globalCellRegAddr[gFluidC];
            const Map<label>::const_iterator it =
                globalToLocalFullCell.find(gFullC);
            if (it == globalToLocalFullCell.end())
            {
                FatalErrorInFunction
                    << "Rank mismatch on processor " << Pstream::myProcNo()
                    << ": fluid local cell " << fc << " (global fluid "
                    << gFluidC << " -> global full " << gFullC
                    << ") does not belong to this processor in region0. "
                    << "Ensure prepMonolithicCHT -decomposeMap and "
                    << "decomposePar -region fluid with method manual "
                    << "were used." << exit(FatalError);
            }
            fluidToFullCell_[fc] = it();
        }

        fluidToFullFace_.setSize(fluidMesh.nFaces(), -1);
        fluidFaceFlipped_.setSize(fluidMesh.nFaces(), false);
        forAll(fluidFaceProcAddr, ff)
        {
            const label fProcCode = fluidFaceProcAddr[ff];
            const label gFluidF = mag(fProcCode) - 1;
            const bool fProcFlip = (fProcCode < 0);

            const label gRegCode = globalFaceRegAddr[gFluidF];
            const label gFullF = mag(gRegCode) - 1;
            const bool gRegFlip = (gRegCode < 0);

            const Map<label>::const_iterator it =
                globalToLocalFullFace.find(gFullF);
            if (it == globalToLocalFullFace.end())
            {
                FatalErrorInFunction
                    << "Face rank mismatch on processor " << Pstream::myProcNo()
                    << ": fluid local face " << ff << " -> global full face "
                    << gFullF << " not present on this rank."
                    << exit(FatalError);
            }
            const label localFullCode = it();
            const label localFullF = mag(localFullCode) - 1;
            const bool fullProcFlip = (localFullCode < 0);

            fluidToFullFace_[ff] = localFullF;
            fluidFaceFlipped_[ff] = (fProcFlip != gRegFlip) != fullProcFlip;
        }
    }

    // Build inverse cell map and validate
    fullToFluidCell_.setSize(mesh.nCells(), -1);
    forAll(fluidToFullCell_, fc)
    {
        const label fullC = fluidToFullCell_[fc];
        if (fullC < 0 || fullC >= mesh.nCells() || isSolid_[fullC])
        {
            FatalErrorInFunction
                << "Invalid fluid->full cell map at fluid cell " << fc
                << " -> full cell " << fullC << exit(FatalError);
        }
        fullToFluidCell_[fullC] = fc;
    }

    label nSolidTot = 0;
    forAll(isSolid_, c)
    {
        if (isSolid_[c])
        {
            nSolidTot++;
        }
    }
    reduce(nSolidTot, sumOp<label>());

    fluidInterfacePatchID_ =
        fluidMesh.boundary().findIndex(interfacePatchName_);
    fullToFluidIface_.setSize(mesh.nFaces(), -1);
    if (fluidInterfacePatchID_ == -1)
    {
        if (nSolidTot > 0)
        {
            FatalErrorInFunction
                << "Interface patch '" << interfacePatchName_
                << "' not found on region '" << fluidRegionName_
                << "'. Available patches: "
                << fluidMesh.poly().boundary().names()
                << exit(FatalError);
        }
    }
    else
    {
        const polyPatch& ifPatch =
            fluidMesh.poly().boundary()[fluidInterfacePatchID_];
        forAll(ifPatch, lf)
        {
            const label ff = ifPatch.start() + lf;
            const label fullF = fluidToFullFace_[ff];
            if (fullF >= 0 && fullF < mesh.nFaces())
            {
                fullToFluidIface_[fullF] = lf;
            }
        }
    }

    // Per-face contact resistance from faceZones and cellZone pairs
    const scalar uniformRc =
        solidProperties_.lookupOrDefault<scalar>
        (
            "uniformContactResistance",
            0
        );

    scalarField faceZoneRc(mesh.nFaces(), 0);
    if (solidProperties_.found("contactResistance"))
    {
        const dictionary& rcDict =
            solidProperties_.subDict("contactResistance");
        forAllConstIter(dictionary, rcDict, iter)
        {
            const word& fzName = iter().keyword();
            const scalar rcVal = readScalar(iter().stream());
            const label fzID = mesh.faceZones().findIndex(fzName);
            label localMatched = 0;
            if (fzID != -1)
            {
                const labelList& faces = mesh.faceZones()[fzID];
                localMatched = faces.size();
                forAll(faces, i)
                {
                    faceZoneRc[faces[i]] = max(faceZoneRc[faces[i]], rcVal);
                }
            }
            const label nMatched = returnReduce(localMatched, sumOp<label>());
            Info<< typeName << ": contactResistance faceZone '" << fzName
                << "' Rc=" << rcVal << " m^2 K/W (" << nMatched << " faces)"
                << endl;
        }
    }

    DynamicList<ZonePairRc> zpList;
    if (solidProperties_.found("zonePairContactResistance"))
    {
        const dictionary& zpDict =
            solidProperties_.subDict("zonePairContactResistance");
        forAllConstIter(dictionary, zpDict, iter)
        {
            const dictionary& sub = iter().dict();
            const word zA(sub.lookup<word>("zoneA"));
            const word zB(sub.lookup<word>("zoneB"));
            const scalar rcVal(sub.lookup<scalar>("Rc"));
            const label tA = findZoneTag(zA);
            const label tB = findZoneTag(zB);
            if (tA == -2 || tB == -2)
            {
                WarningInFunction
                    << "zonePairContactResistance entry '" << iter().keyword()
                    << "' references unknown zone ('" << zA << "', '" << zB
                    << "'); ignoring." << endl;
                continue;
            }
            zpList.append(ZonePairRc{tA, tB, rcVal});
            Info<< typeName << ": zonePairContactResistance '"
                << iter().keyword() << "' (" << zA << " <-> " << zB
                << ") Rc=" << rcVal << " m^2 K/W" << endl;
        }
    }
    zonePairRcs_.transfer(zpList);

    // Precompute internal interfaces, contact resistances, non-ortho mask,
    // and anisotropic tangential cross-diffusion vectors
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const vectorField& Cf = mesh.Cf().primitiveField();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& w = mesh.weights().primitiveField();

    DynamicList<InterfaceFace> ifaces;
    DynamicList<SolidContactFace> solidContacts;
    DynamicList<AnisoCrossFace> anisoCross;
    nonOrthoMask_.setSize(mesh.nInternalFaces(), false);

    for (label fi = 0; fi < mesh.nInternalFaces(); ++fi)
    {
        const label o = own[fi];
        const label n = nei[fi];
        const vector nf = Sf[fi]/max(magSf[fi], vSmall);

        if (isSolid_[o] != isSolid_[n])
        {
            InterfaceFace rec;
            rec.fullFacei = fi;
            rec.fluidLocalFacei = fullToFluidIface_[fi];
            rec.fluidIsOwner = !isSolid_[o];
            rec.fluidCelli = rec.fluidIsOwner ? o : n;
            rec.solidCelli = rec.fluidIsOwner ? n : o;

            rec.deltaF =
                max(mag((Cf[fi] - C[rec.fluidCelli]) & nf), scalar(1e-12));
            rec.deltaS =
                max(mag((C[rec.solidCelli] - Cf[fi]) & nf), scalar(1e-12));
            rec.kappaSNormal =
                monolithicCHT::normalConductivity
                (
                    kappaSolidVec_[rec.solidCelli],
                    nf
                );
            rec.Rc = max
            (
                max(uniformRc, faceZoneRc[fi]),
                lookupPairRc(solidZoneTag_[o], solidZoneTag_[n])
            );

            if (rec.fluidLocalFacei == -1)
            {
                FatalErrorInFunction
                    << "Solid-fluid internal face " << fi
                    << " has no matching face on fluid patch '"
                    << interfacePatchName_ << "'" << exit(FatalError);
            }

            ifaces.append(rec);
            if (interfaceNonOrthoMask_)
            {
                nonOrthoMask_[fi] = true;
            }
        }
        else if (isSolid_[o] && isSolid_[n])
        {
            const scalar ko =
                monolithicCHT::normalConductivity(kappaSolidVec_[o], nf);
            const scalar kn =
                monolithicCHT::normalConductivity(kappaSolidVec_[n], nf);
            const scalar rc = max
            (
                faceZoneRc[fi],
                lookupPairRc(solidZoneTag_[o], solidZoneTag_[n])
            );

            if (rc > 0)
            {
                SolidContactFace sc;
                sc.fullFacei = fi;
                sc.deltaOwn = max(mag((Cf[fi] - C[o]) & nf), scalar(1e-12));
                sc.deltaNei = max(mag((C[n] - Cf[fi]) & nf), scalar(1e-12));
                sc.kappaOwnNormal = ko;
                sc.kappaNeiNormal = kn;
                sc.Rc = rc;
                solidContacts.append(sc);
                nonOrthoMask_[fi] = true;
            }
            else if
            (
                interfaceNonOrthoMask_
             && monolithicCHT::shouldMaskKappaJump(ko, kn, kappaJumpMaskRatio_)
            )
            {
                nonOrthoMask_[fi] = true;
            }

            if (hasAnisoSolid_ && !nonOrthoMask_[fi])
            {
                const vector tOwn =
                    monolithicCHT::anisoTangentialVector(kappaSolidVec_[o], nf);
                const vector tNei =
                    monolithicCHT::anisoTangentialVector(kappaSolidVec_[n], nf);
                const vector tK = w[fi]*tOwn + (scalar(1) - w[fi])*tNei;
                if (mag(tK) > 1e-12)
                {
                    anisoCross.append(AnisoCrossFace{fi, tK});
                }
            }
        }
    }
    ifaceFaces_.transfer(ifaces);
    solidContactFaces_.transfer(solidContacts);
    anisoCrossFaces_.transfer(anisoCross);

    // Precompute coupled (processor) boundary solid-fluid & solid-solid faces
    const label nBndFaces = mesh.nFaces() - mesh.nInternalFaces();
    nonOrthoMaskBoundary_.setSize(nBndFaces, false);

    DynamicList<ProcInterfaceFace> procIfaces;
    DynamicList<ProcSolidFace> procSolids;

    if (Pstream::parRun())
    {
        boolList neiIsSolid;
        syncTools::swapBoundaryCellList(mesh, isSolid_, neiIsSolid);

        vectorField neiKappaVec;
        syncTools::swapBoundaryCellList(mesh, kappaSolidVec_, neiKappaVec);

        labelList neiZoneTag;
        syncTools::swapBoundaryCellList(mesh, solidZoneTag_, neiZoneTag);

        pointField neiC;
        syncTools::swapBoundaryCellPositions(mesh, C, neiC);

        const surfaceScalarField::Boundary& wBf =
            mesh.weights().boundaryField();

        forAll(mesh.boundary(), pi)
        {
            const fvPatch& fvp = mesh.boundary()[pi];
            if (!fvp.coupled())
            {
                continue;
            }
            const labelUList& fCells = fvp.faceCells();
            const vectorField& pCf = mesh.Cf().boundaryField()[pi];
            const vectorField& pSf = mesh.Sf().boundaryField()[pi];
            const scalarField& pMagSf = mesh.magSf().boundaryField()[pi];
            const label start = fvp.start();

            forAll(fCells, lf)
            {
                const label fullF = start + lf;
                const label bfi = fullF - mesh.nInternalFaces();
                const label o = fCells[lf];
                const bool ownSol = isSolid_[o];
                const bool neiSol = neiIsSolid[bfi];
                const vector nf = pSf[lf]/max(pMagSf[lf], vSmall);

                if (ownSol != neiSol)
                {
                    ProcInterfaceFace rec;
                    rec.patchi = pi;
                    rec.localFacei = lf;
                    rec.fullFacei = fullF;
                    rec.bfi = bfi;
                    rec.ownerCelli = o;
                    rec.ownerIsFluid = !ownSol;
                    rec.fluidLocalFacei =
                        rec.ownerIsFluid ? fullToFluidIface_[fullF] : -1;

                    const scalar dOwn =
                        max(mag((pCf[lf] - C[o]) & nf), scalar(1e-12));
                    const scalar dNei =
                        max(mag((neiC[bfi] - pCf[lf]) & nf), scalar(1e-12));
                    rec.deltaF = rec.ownerIsFluid ? dOwn : dNei;
                    rec.deltaS = rec.ownerIsFluid ? dNei : dOwn;
                    const vector kSolidV =
                        rec.ownerIsFluid ? neiKappaVec[bfi] : kappaSolidVec_[o];
                    rec.kappaSNormal =
                        monolithicCHT::normalConductivity(kSolidV, nf);
                    rec.Rc = max
                    (
                        max(uniformRc, faceZoneRc[fullF]),
                        lookupPairRc(solidZoneTag_[o], neiZoneTag[bfi])
                    );

                    if (rec.ownerIsFluid && rec.fluidLocalFacei == -1)
                    {
                        FatalErrorInFunction
                            << "Coupled solid-fluid face " << fullF
                            << " on rank " << Pstream::myProcNo()
                            << " has no matching face on fluid patch '"
                            << interfacePatchName_ << "'" << exit(FatalError);
                    }

                    procIfaces.append(rec);
                    if (interfaceNonOrthoMask_)
                    {
                        nonOrthoMaskBoundary_[bfi] = true;
                    }
                }
                else if (ownSol && neiSol)
                {
                    const scalar ko =
                        monolithicCHT::normalConductivity
                        (
                            kappaSolidVec_[o],
                            nf
                        );
                    const scalar kn =
                        monolithicCHT::normalConductivity
                        (
                            neiKappaVec[bfi],
                            nf
                        );
                    const scalar rc = max
                    (
                        faceZoneRc[fullF],
                        lookupPairRc(solidZoneTag_[o], neiZoneTag[bfi])
                    );

                    ProcSolidFace srec;
                    srec.patchi = pi;
                    srec.localFacei = lf;
                    srec.ownerCelli = o;
                    srec.kappaOwnNormal = ko;
                    srec.kappaNeiNormal = kn;
                    srec.deltaOwn =
                        max(mag((pCf[lf] - C[o]) & nf), scalar(1e-12));
                    srec.deltaNei =
                        max(mag((neiC[bfi] - pCf[lf]) & nf), scalar(1e-12));
                    srec.Rc = rc;
                    srec.tK = Zero;

                    if
                    (
                        rc > 0
                     || (
                            interfaceNonOrthoMask_
                         && monolithicCHT::shouldMaskKappaJump
                            (
                                ko, kn, kappaJumpMaskRatio_
                            )
                        )
                    )
                    {
                        nonOrthoMaskBoundary_[bfi] = true;
                    }
                    else if (hasAnisoSolid_)
                    {
                        const scalar pw = wBf[pi][lf];
                        const vector tOwn =
                            monolithicCHT::anisoTangentialVector
                            (
                                kappaSolidVec_[o],
                                nf
                            );
                        const vector tNei =
                            monolithicCHT::anisoTangentialVector
                            (
                                neiKappaVec[bfi],
                                nf
                            );
                        srec.tK = pw*tOwn + (scalar(1) - pw)*tNei;
                    }

                    procSolids.append(srec);
                }
            }
        }
    }
    procIfaceFaces_.transfer(procIfaces);
    procSolidFaces_.transfer(procSolids);

    forAll(shells_, si)
    {
        shells_[si].markDecoupledFaces(nonOrthoMask_, nonOrthoMaskBoundary_);
    }

    const label nFluidTot =
        returnReduce(fluidToFullCell_.size(), sumOp<label>());
    const label nIntIfaceTot = returnReduce(ifaceFaces_.size(), sumOp<label>());
    const label nProcIfaceTot =
        returnReduce(procIfaceFaces_.size(), sumOp<label>())/2;
    const label nContactTot =
        returnReduce(solidContactFaces_.size(), sumOp<label>());

    Info<< typeName << ": mapped " << nFluidTot
        << " fluid cells, " << nIntIfaceTot
        << " local solid-fluid faces, and " << nProcIfaceTot
        << " processor-crossing solid-fluid faces";
    if (nContactTot > 0)
    {
        Info<< ", " << nContactTot << " solid-solid contact faces";
    }
    if (hasAnisoSolid_)
    {
        Info<< " [anisotropic solids enabled]";
    }
    Info<< "." << endl;

    addressingReady_ = true;
}


// ************************************************************************* //
