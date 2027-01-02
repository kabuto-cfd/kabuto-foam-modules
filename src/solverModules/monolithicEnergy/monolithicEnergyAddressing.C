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
#include "IFstream.H"
#include "IOobject.H"
#include "Map.H"
#include "syncTools.H"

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
    const label idx = tagNames.size();
    tagNames.append(zName);
    return idx;
}


Foam::label Foam::solvers::monolithicEnergy::findZoneTag
(
    const word& zName
) const
{
    forAll(fluidRegionNames_, ri)
    {
        if (fluidRegionNames_[ri] == zName)
        {
            return -(ri + 1);
        }
    }
    if (zName == "fluid" && fluidRegionNames_.size() == 1)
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
    return -1000000;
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
        const ZonePairRc& p = zonePairRcs_[i];
        if
        (
            (p.tagA == tagA && p.tagB == tagB)
         || (p.tagA == tagB && p.tagB == tagA)
        )
        {
            rc = max(rc, p.Rc);
        }
    }
    return rc;
}


Foam::labelList Foam::solvers::monolithicEnergy::readGlobalLabelList
(
    const word& name,
    const word& regionName
) const
{
    const fileName path
    (
        runTime.rootPath()/runTime.globalCaseName()/runTime.constant()
       /regionName/polyMesh::meshSubDir/name
    );
    autoPtr<ISstream> isPtr(fileHandler().NewIFstream(path));
    if (!isPtr.valid() || !isPtr->good())
    {
        FatalErrorInFunction
            << "Cannot open global addressing file: " << path
            << exit(FatalError);
    }
    IOobject io
    (
        name,
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    if (!io.readHeader(isPtr()))
    {
        FatalIOErrorInFunction(isPtr())
            << "Failed to read FoamFile header in " << path
            << exit(FatalIOError);
    }
    labelList vals(isPtr());
    return vals;
}


void Foam::solvers::monolithicEnergy::initAddressing()
{
    if (addressingReady_)
    {
        return;
    }

    cellFluidRegion_.setSize(mesh.nCells(), -1);

    label nSolidTot = 0;
    forAll(isSolid_, c)
    {
        if (isSolid_[c])
        {
            nSolidTot++;
        }
    }
    reduce(nSolidTot, sumOp<label>());

    // Parallel full-mesh global->local lookup maps (built once across regions)
    Map<label> globalToLocalFullCell;
    Map<label> globalToLocalFullFace;
    if (Pstream::parRun())
    {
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
        globalToLocalFullCell.resize(2*fullCellProcAddr.size());
        forAll(fullCellProcAddr, lc)
        {
            globalToLocalFullCell.insert(fullCellProcAddr[lc], lc);
        }
        globalToLocalFullFace.resize(2*fullFaceProcAddr.size());
        forAll(fullFaceProcAddr, lf)
        {
            const label code = fullFaceProcAddr[lf];
            const label gf = mag(code) - 1;
            globalToLocalFullFace.insert
            (
                gf,
                code > 0 ? (lf + 1) : -(lf + 1)
            );
        }
    }

    // 1. Build addressing for each fluid region view
    forAll(fluidViews_, ri)
    {
        FluidRegionView& fv = fluidViews_[ri];
        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);

        if (!Pstream::parRun())
        {
            const labelIOList cellAddr
            (
                IOobject
                (
                    "cellRegionAddressing",
                    runTime.constant(),
                    fv.name/polyMesh::meshSubDir,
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
                    fv.name/polyMesh::meshSubDir,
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
                    << "Addressing size mismatch for region '" << fv.name
                    << "': cellAddr=" << cellAddr.size()
                    << " (fluid nCells=" << fluidMesh.nCells()
                    << "), faceAddr=" << faceAddr.size()
                    << " (fluid nFaces=" << fluidMesh.nFaces()
                    << ")" << exit(FatalError);
            }

            fv.fluidToFullCell = cellAddr;
            fv.fluidToFullFace.setSize(faceAddr.size());
            fv.fluidFaceFlipped.setSize(faceAddr.size(), false);
            forAll(faceAddr, ff)
            {
                const label code = faceAddr[ff];
                if (code > 0)
                {
                    fv.fluidToFullFace[ff] = code - 1;
                    fv.fluidFaceFlipped[ff] = false;
                }
                else if (code < 0)
                {
                    fv.fluidToFullFace[ff] = -code - 1;
                    fv.fluidFaceFlipped[ff] = true;
                }
                else
                {
                    FatalErrorInFunction
                        << "Zero entry in faceRegionAddressing for region '"
                        << fv.name << "' at " << ff << exit(FatalError);
                }
            }
        }
        else
        {
            const labelList globalCellRegAddr
            (
                readGlobalLabelList("cellRegionAddressing", fv.name)
            );
            const labelList globalFaceRegAddr
            (
                readGlobalLabelList("faceRegionAddressing", fv.name)
            );

            const labelIOList fluidCellProcAddr
            (
                IOobject
                (
                    "cellProcAddressing",
                    runTime.constant(),
                    fv.name/polyMesh::meshSubDir,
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
                    fv.name/polyMesh::meshSubDir,
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                )
            );

            fv.fluidToFullCell.setSize(fluidMesh.nCells(), -1);
            forAll(fluidCellProcAddr, fc)
            {
                const label gFluidC = fluidCellProcAddr[fc];
                if (gFluidC < 0 || gFluidC >= globalCellRegAddr.size())
                {
                    FatalErrorInFunction
                        << "Out-of-range cellProcAddressing[" << fc << "]="
                        << gFluidC << " for region '" << fv.name << "'."
                        << exit(FatalError);
                }
                const label gFullC = globalCellRegAddr[gFluidC];
                const Map<label>::const_iterator it =
                    globalToLocalFullCell.find(gFullC);
                if (it == globalToLocalFullCell.end())
                {
                    FatalErrorInFunction
                        << "Rank mismatch on processor " << Pstream::myProcNo()
                        << " for region '" << fv.name << "': local cell "
                        << fc << " (global full " << gFullC
                        << ") not on this processor in region0."
                        << exit(FatalError);
                }
                fv.fluidToFullCell[fc] = it();
            }

            fv.fluidToFullFace.setSize(fluidMesh.nFaces(), -1);
            fv.fluidFaceFlipped.setSize(fluidMesh.nFaces(), false);
            forAll(fluidFaceProcAddr, ff)
            {
                const label fProcCode = fluidFaceProcAddr[ff];
                const label gFluidF = mag(fProcCode) - 1;
                if (gFluidF < 0 || gFluidF >= globalFaceRegAddr.size())
                {
                    FatalErrorInFunction
                        << "Out-of-range faceProcAddressing[" << ff << "]="
                        << fProcCode << " for region '" << fv.name << "'."
                        << exit(FatalError);
                }
                const bool fProcFlip = (fProcCode < 0);

                const label gRegCode = globalFaceRegAddr[gFluidF];
                const label gFullF = mag(gRegCode) - 1;
                const bool gRegFlip = (gRegCode < 0);

                const Map<label>::const_iterator it =
                    globalToLocalFullFace.find(gFullF);
                if (it == globalToLocalFullFace.end())
                {
                    FatalErrorInFunction
                        << "Face rank mismatch on processor "
                        << Pstream::myProcNo() << " for region '" << fv.name
                        << "': fluid local face " << ff
                        << " -> global full face " << gFullF
                        << " not present on this rank." << exit(FatalError);
                }
                const label localFullCode = it();
                const label localFullF = mag(localFullCode) - 1;
                const bool fullProcFlip = (localFullCode < 0);

                fv.fluidToFullFace[ff] = localFullF;
                fv.fluidFaceFlipped[ff] =
                    (fProcFlip != gRegFlip) != fullProcFlip;
            }
        }

        forAll(fv.fluidToFullCell, fc)
        {
            const label fullC = fv.fluidToFullCell[fc];
            if
            (
                fullC < 0
             || fullC >= mesh.nCells()
             || isSolid_[fullC]
             || cellFluidRegion_[fullC] != -1
            )
            {
                FatalErrorInFunction
                    << "Invalid or overlapping fluid->full cell map for '"
                    << fv.name << "' at fluid cell " << fc
                    << " -> full cell " << fullC << exit(FatalError);
            }
            cellFluidRegion_[fullC] = ri;
            solidZoneTag_[fullC] = -(ri + 1);
        }

        fv.interfacePatchID =
            fluidMesh.boundary().findIndex(fv.interfacePatchName);
        if (fv.interfacePatchID == -1)
        {
            fv.interfacePatchID =
                fluidMesh.boundary().findIndex(interfacePatchName_);
        }

        fv.fullToFluidIface.setSize(mesh.nFaces(), -1);
        if (fv.interfacePatchID == -1)
        {
            if (nSolidTot > 0 && fluidViews_.size() == 1)
            {
                FatalErrorInFunction
                    << "Interface patch '" << fv.interfacePatchName
                    << "' not found on region '" << fv.name
                    << "'. Available patches: "
                    << fluidMesh.poly().boundary().names()
                    << exit(FatalError);
            }
        }
        else
        {
            const polyPatch& ifPatch =
                fluidMesh.poly().boundary()[fv.interfacePatchID];
            forAll(ifPatch, lf)
            {
                const label ff = ifPatch.start() + lf;
                const label fullF = fv.fluidToFullFace[ff];
                if (fullF >= 0 && fullF < mesh.nFaces())
                {
                    fv.fullToFluidIface[fullF] = lf;
                }
            }
        }
    }

    // 2. Per-face contact resistance from faceZones and cellZone pairs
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
                const labelList& fzFaces = mesh.faceZones()[fzID];
                forAll(fzFaces, k)
                {
                    faceZoneRc[fzFaces[k]] = max(faceZoneRc[fzFaces[k]], rcVal);
                }
                localMatched = fzFaces.size();
            }
            const label globalMatched =
                returnReduce(localMatched, sumOp<label>());
            if (globalMatched == 0)
            {
                FatalIOErrorInFunction(rcDict)
                    << "contactResistance faceZone '" << fzName
                    << "' not found or empty." << exit(FatalIOError);
            }
            Info<< typeName << ": contactResistance faceZone '" << fzName
                << "' = " << rcVal << " m^2*K/W (" << globalMatched
                << " faces)" << endl;
        }
    }

    DynamicList<ZonePairRc> pairRcList;
    if (solidProperties_.found("zonePairContactResistance"))
    {
        const dictionary& zpDict =
            solidProperties_.subDict("zonePairContactResistance");
        forAllConstIter(dictionary, zpDict, iter)
        {
            const dictionary& entry = iter().dict();
            const word zA(entry.lookup<word>("zoneA"));
            const word zB(entry.lookup<word>("zoneB"));
            const scalar rcVal(entry.lookup<scalar>("Rc"));
            const label tagA = findZoneTag(zA);
            const label tagB = findZoneTag(zB);
            if (tagA == -1000000 || tagB == -1000000)
            {
                FatalIOErrorInFunction(entry)
                    << "Unknown zone in zonePairContactResistance '"
                    << iter().keyword() << "': (" << zA << ", " << zB << ")."
                    << exit(FatalIOError);
            }
            ZonePairRc rec;
            rec.tagA = tagA;
            rec.tagB = tagB;
            rec.Rc = rcVal;
            pairRcList.append(rec);
            Info<< typeName << ": zonePairContactResistance '"
                << iter().keyword() << "' (" << zA << " <-> " << zB
                << ") = " << rcVal << " m^2*K/W" << endl;
        }
    }
    zonePairRcs_.transfer(pairRcList);

    // 3. Identify internal solid-fluid, solid-solid contact, and aniso faces
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const vectorField& Cf = mesh.Cf().primitiveField();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& w = mesh.weights().primitiveField();

    nonOrthoMask_.setSize(mesh.nInternalFaces(), false);
    nonOrthoMaskBoundary_.setSize
    (
        mesh.nFaces() - mesh.nInternalFaces(),
        false
    );

    List<DynamicList<InterfaceFace>> ifacesByReg(fluidViews_.size());
    DynamicList<SolidContactFace> solidContacts;
    DynamicList<AnisoCrossFace> anisoCross;

    for (label fi = 0; fi < mesh.nInternalFaces(); ++fi)
    {
        const label o = own[fi];
        const label n = nei[fi];
        const vector nf = Sf[fi]/max(magSf[fi], vSmall);

        if (isSolid_[o] != isSolid_[n])
        {
            const label fCell = isSolid_[o] ? n : o;
            const label sCell = isSolid_[o] ? o : n;
            const label ri = cellFluidRegion_[fCell];
            if (ri < 0)
            {
                FatalErrorInFunction
                    << "Fluid cell " << fCell << " on internal face " << fi
                    << " does not belong to any configured fluidRegion."
                    << exit(FatalError);
            }
            const FluidRegionView& fv = fluidViews_[ri];
            const label flLf = fv.fullToFluidIface[fi];
            if (flLf == -1)
            {
                FatalErrorInFunction
                    << "Solid-fluid internal face " << fi
                    << " not found in patch '" << fv.interfacePatchName
                    << "' of region '" << fv.name << "'." << exit(FatalError);
            }

            InterfaceFace rec;
            rec.fullFacei = fi;
            rec.fluidLocalFacei = flLf;
            rec.fluidCelli = fCell;
            rec.solidCelli = sCell;
            rec.fluidIsOwner = !isSolid_[o];
            rec.deltaF = max(mag((Cf[fi] - C[fCell]) & nf), scalar(1e-12));
            rec.deltaS = max(mag((Cf[fi] - C[sCell]) & nf), scalar(1e-12));
            rec.kappaSNormal =
                monolithicCHT::normalConductivity(kappaSolid_[sCell], nf);
            rec.Rc = max
            (
                max(uniformRc, faceZoneRc[fi]),
                lookupPairRc(solidZoneTag_[o], solidZoneTag_[n])
            );
            ifacesByReg[ri].append(rec);

            if (interfaceNonOrthoMask_)
            {
                nonOrthoMask_[fi] = true;
            }
        }
        else if (!isSolid_[o] && !isSolid_[n])
        {
            if (cellFluidRegion_[o] != cellFluidRegion_[n])
            {
                FatalErrorInFunction
                    << "Direct interface face " << fi
                    << " between distinct fluid regions ("
                    << cellFluidRegion_[o] << " and " << cellFluidRegion_[n]
                    << ") is not supported; separate fluid regions by a "
                    << "solid wall or baffle." << exit(FatalError);
            }
        }
        else if (isSolid_[o] && isSolid_[n])
        {
            const scalar ko =
                monolithicCHT::normalConductivity(kappaSolid_[o], nf);
            const scalar kn =
                monolithicCHT::normalConductivity(kappaSolid_[n], nf);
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
                    monolithicCHT::anisoTangentialVector(kappaSolid_[o], nf);
                const vector tNei =
                    monolithicCHT::anisoTangentialVector(kappaSolid_[n], nf);
                const vector tK = w[fi]*tOwn + (scalar(1) - w[fi])*tNei;
                if (mag(tK) > 1e-12)
                {
                    AnisoCrossFace ac;
                    ac.fullFacei = fi;
                    ac.tK = tK;
                    anisoCross.append(ac);
                }
            }
        }
    }
    solidContactFaces_.transfer(solidContacts);
    anisoCrossFaces_.transfer(anisoCross);

    // 4. Identify processor-crossing solid-fluid and solid-solid faces
    List<DynamicList<ProcInterfaceFace>> procIfacesByReg(fluidViews_.size());
    DynamicList<ProcSolidFace> procSolids;

    if (Pstream::parRun())
    {
        boolList neiIsSolid;
        syncTools::swapBoundaryCellList(mesh, isSolid_, neiIsSolid);

        labelList neiFluidReg;
        syncTools::swapBoundaryCellList(mesh, cellFluidRegion_, neiFluidReg);

        symmTensorField neiKappa;
        syncTools::swapBoundaryCellList(mesh, kappaSolid_, neiKappa);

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
                    const bool ownerIsFluid = !ownSol;
                    const label ri =
                        ownerIsFluid ? cellFluidRegion_[o] : neiFluidReg[bfi];
                    if (ri < 0)
                    {
                        FatalErrorInFunction
                            << "Processor-crossing face " << fullF
                            << " has unmapped fluid cell." << exit(FatalError);
                    }
                    const FluidRegionView& fv = fluidViews_[ri];

                    ProcInterfaceFace rec;
                    rec.patchi = pi;
                    rec.localFacei = lf;
                    rec.fullFacei = fullF;
                    rec.bfi = bfi;
                    rec.ownerCelli = o;
                    rec.ownerIsFluid = ownerIsFluid;
                    rec.fluidLocalFacei =
                        ownerIsFluid ? fv.fullToFluidIface[fullF] : -1;
                    if (ownerIsFluid && rec.fluidLocalFacei < 0)
                    {
                        FatalErrorInFunction
                            << "Processor-crossing solid-fluid face " << fullF
                            << " not found in patch '" << fv.interfacePatchName
                            << "' of region '" << fv.name << "'."
                            << exit(FatalError);
                    }

                    const scalar dOwn =
                        max(mag((pCf[lf] - C[o]) & nf), scalar(1e-12));
                    const scalar dNei =
                        max(mag((neiC[bfi] - pCf[lf]) & nf), scalar(1e-12));
                    rec.deltaF = ownerIsFluid ? dOwn : dNei;
                    rec.deltaS = ownerIsFluid ? dNei : dOwn;
                    const symmTensor kSolidT =
                        ownerIsFluid ? neiKappa[bfi] : kappaSolid_[o];
                    rec.kappaSNormal =
                        monolithicCHT::normalConductivity(kSolidT, nf);
                    rec.Rc = max
                    (
                        max(uniformRc, faceZoneRc[fullF]),
                        lookupPairRc(solidZoneTag_[o], neiZoneTag[bfi])
                    );

                    procIfacesByReg[ri].append(rec);
                    if (interfaceNonOrthoMask_)
                    {
                        nonOrthoMaskBoundary_[bfi] = true;
                    }
                }
                else if (ownSol && neiSol)
                {
                    const scalar ko =
                        monolithicCHT::normalConductivity(kappaSolid_[o], nf);
                    const scalar kn =
                        monolithicCHT::normalConductivity(neiKappa[bfi], nf);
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
                                kappaSolid_[o],
                                nf
                            );
                        const vector tNei =
                            monolithicCHT::anisoTangentialVector
                            (
                                neiKappa[bfi],
                                nf
                            );
                        srec.tK = pw*tOwn + (scalar(1) - pw)*tNei;
                    }

                    procSolids.append(srec);
                }
            }
        }
    }
    procSolidFaces_.transfer(procSolids);

    label nFluidTot = 0;
    label nIntIfaceTot = 0;
    label nProcIfaceTot = 0;
    forAll(fluidViews_, ri)
    {
        fluidViews_[ri].ifaceFaces.transfer(ifacesByReg[ri]);
        fluidViews_[ri].procIfaceFaces.transfer(procIfacesByReg[ri]);
        nFluidTot += returnReduce
        (
            fluidViews_[ri].fluidToFullCell.size(),
            sumOp<label>()
        );
        nIntIfaceTot += returnReduce
        (
            fluidViews_[ri].ifaceFaces.size(),
            sumOp<label>()
        );
        nProcIfaceTot += returnReduce
        (
            fluidViews_[ri].procIfaceFaces.size(),
            sumOp<label>()
        )/2;
    }

    forAll(shells_, si)
    {
        shells_[si].markDecoupledFaces(nonOrthoMask_, nonOrthoMaskBoundary_);
    }

    const label nContactTot =
        returnReduce(solidContactFaces_.size(), sumOp<label>());

    Info<< typeName << ": mapped " << nFluidTot
        << " fluid cells across " << fluidViews_.size() << " fluid region(s), "
        << nIntIfaceTot << " local solid-fluid faces, and "
        << nProcIfaceTot << " processor-crossing solid-fluid faces";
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
