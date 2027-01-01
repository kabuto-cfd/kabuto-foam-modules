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
#include "fluidThermo.H"
#include "uniformDimensionedFields.H"
#include "fvmDdt.H"
#include "fvmDiv.H"
#include "fvmLaplacian.H"
#include "fvcDiv.H"
#include "fvcGrad.H"
#include "fvcSnGrad.H"
#include "surfaceInterpolate.H"
#include "fvModels.H"
#include "fvConstraints.H"
#include "labelIOList.H"
#include "syncTools.H"
#include "IFstream.H"
#include "HashTable.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(monolithicEnergy, 0);
    addToRunTimeSelectionTable(solver, monolithicEnergy, fvMesh);
}
}

namespace
{

// Read a global labelIOList from the global case constant/ directory in parallel
Foam::labelList readGlobalLabelList(const Foam::fileName& filePath)
{
    Foam::IFstream is(filePath);
    if (!is.good())
    {
        FatalErrorInFunction
            << "Cannot open global addressing file: " << filePath
            << Foam::exit(Foam::FatalError);
    }
    Foam::token tok(is);
    if (tok.isWord() && tok.wordToken() == "FoamFile")
    {
        Foam::token brace(is);
        if
        (
            !brace.isPunctuation()
         || brace.pToken() != Foam::token::BEGIN_BLOCK
        )
        {
            FatalErrorInFunction
                << "Expected '{' after FoamFile in " << filePath
                << Foam::exit(Foam::FatalError);
        }
        int depth = 1;
        while (depth > 0 && is.good())
        {
            Foam::token t(is);
            if (t.isPunctuation())
            {
                if (t.pToken() == Foam::token::BEGIN_BLOCK)
                {
                    depth++;
                }
                else if (t.pToken() == Foam::token::END_BLOCK)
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
    Foam::labelList list(is);
    return list;
}


// Read either orthotropic `Kappa (kx ky kz)` or isotropic `kappa k` from a dict
Foam::vector readKappaVector
(
    const Foam::dictionary& dict,
    const Foam::vector& fallback,
    bool& isAniso
)
{
    if (dict.found("Kappa"))
    {
        const Foam::vector kv(dict.lookup<Foam::vector>("Kappa"));
        if
        (
            Foam::mag(kv.x() - kv.y()) > 1e-12*Foam::max(Foam::mag(kv.x()), 1.0)
         || Foam::mag(kv.x() - kv.z()) > 1e-12*Foam::max(Foam::mag(kv.x()), 1.0)
        )
        {
            isAniso = true;
        }
        return kv;
    }
    if (dict.found("kappa"))
    {
        const Foam::scalar k(dict.lookup<Foam::scalar>("kappa"));
        return Foam::vector(k, k, k);
    }
    return fallback;
}


inline Foam::scalar normalKappa(const Foam::vector& kv, const Foam::vector& nf)
{
    return Foam::monolithicCHT::normalConductivity
    (
        kv.x(), kv.y(), kv.z(),
        nf.x(), nf.y(), nf.z()
    );
}


inline Foam::vector tangentialKappaVec
(
    const Foam::vector& kv,
    const Foam::vector& nf
)
{
    double tx = 0.0, ty = 0.0, tz = 0.0;
    Foam::monolithicCHT::anisoTangentialVector
    (
        kv.x(), kv.y(), kv.z(),
        nf.x(), nf.y(), nf.z(),
        tx, ty, tz
    );
    return Foam::vector(tx, ty, tz);
}

} // End anonymous namespace


// * * * * * * * * * monolithicThermophysicalTransport * * * * * * * * * * * //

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


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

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
            const auto it = globalToLocalFullCell.find(gFullC);
            if (it == globalToLocalFullCell.end())
            {
                FatalErrorInFunction
                    << "Rank mismatch on processor " << Pstream::myProcNo()
                    << ": fluid local cell " << fc << " (global fluid "
                    << gFluidC << " -> global full " << gFullC
                    << ") does not belong to this processor in region0. "
                    << "Ensure `prepMonolithicCHT -decomposeMap` and "
                    << "`decomposePar -region fluid` with `method manual` "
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

            const auto it = globalToLocalFullFace.find(gFullF);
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

    fluidInterfacePatchID_ =
        fluidMesh.boundary().findIndex(interfacePatchName_);
    if (fluidInterfacePatchID_ == -1)
    {
        FatalErrorInFunction
            << "Interface patch '" << interfacePatchName_
            << "' not found on region '" << fluidRegionName_
            << "'. Available patches: " << fluidMesh.poly().boundary().names()
            << exit(FatalError);
    }

    fullToFluidIface_.setSize(mesh.nFaces(), -1);
    const polyPatch& ifPatch = fluidMesh.poly().boundary()[fluidInterfacePatchID_];
    forAll(ifPatch, lf)
    {
        const label ff = ifPatch.start() + lf;
        const label fullF = fluidToFullFace_[ff];
        if (fullF >= 0 && fullF < mesh.nFaces())
        {
            fullToFluidIface_[fullF] = lf;
        }
    }

    // Build per-face contact resistance map from faceZones and zone pairs
    const scalar uniformRc =
        solidProperties_.lookupOrDefault<scalar>("uniformContactResistance", 0.0);

    scalarField faceZoneRc(mesh.nFaces(), 0.0);
    if (solidProperties_.found("contactResistance"))
    {
        const dictionary& rcDict = solidProperties_.subDict("contactResistance");
        forAllConstIter(dictionary, rcDict, iter)
        {
            const word& fzName = iter().keyword();
            const scalar rcVal = readScalar(iter().stream());
            const label fzID = mesh.faceZones().findIndex(fzName);
            if (fzID != -1)
            {
                const labelList& faces = mesh.faceZones()[fzID];
                forAll(faces, i)
                {
                    faceZoneRc[faces[i]] = max(faceZoneRc[faces[i]], rcVal);
                }
            }
            const label nMatched =
                returnReduce(fzID != -1 ? mesh.faceZones()[fzID].size() : 0, sumOp<label>());
            Info<< "monolithicEnergy: contactResistance faceZone '" << fzName
                << "' Rc=" << rcVal << " m^2 K/W (" << nMatched << " faces)"
                << endl;
        }
    }

    // Zone-pair contact resistance lookup helper
    struct ZonePairRc
    {
        label tagA;
        label tagB;
        scalar Rc;
    };
    DynamicList<ZonePairRc> zonePairRcs;
    if (solidProperties_.found("zonePairContactResistance"))
    {
        const dictionary& zpDict =
            solidProperties_.subDict("zonePairContactResistance");
        auto findZoneTag = [&](const word& zName) -> label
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
        };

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
            zonePairRcs.append(ZonePairRc{tA, tB, rcVal});
            Info<< "monolithicEnergy: zonePairContactResistance '"
                << iter().keyword() << "' (" << zA << " <-> " << zB
                << ") Rc=" << rcVal << " m^2 K/W" << endl;
        }
    }

    auto pairRc = [&](const label tagA, const label tagB) -> scalar
    {
        scalar r = 0.0;
        forAll(zonePairRcs, i)
        {
            const ZonePairRc& zp = zonePairRcs[i];
            if
            (
                (zp.tagA == tagA && zp.tagB == tagB)
             || (zp.tagA == tagB && zp.tagB == tagA)
            )
            {
                r = max(r, zp.Rc);
            }
        }
        return r;
    };

    // Precompute internal interfaces, contact resistances, non-ortho mask, and
    // anisotropic cross-diffusion vectors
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

            rec.deltaF = max(mag((Cf[fi] - C[rec.fluidCelli]) & nf), 1e-12);
            rec.deltaS = max(mag((C[rec.solidCelli] - Cf[fi]) & nf), 1e-12);
            rec.kappaSNormal = normalKappa(kappaSolidVec_[rec.solidCelli], nf);
            rec.Rc = max
            (
                max(uniformRc, faceZoneRc[fi]),
                pairRc(solidZoneTag_[o], solidZoneTag_[n])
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
            const scalar ko = normalKappa(kappaSolidVec_[o], nf);
            const scalar kn = normalKappa(kappaSolidVec_[n], nf);
            const scalar rc = max
            (
                faceZoneRc[fi],
                pairRc(solidZoneTag_[o], solidZoneTag_[n])
            );

            if (rc > 0.0)
            {
                SolidContactFace sc;
                sc.fullFacei = fi;
                sc.deltaOwn = max(mag((Cf[fi] - C[o]) & nf), 1e-12);
                sc.deltaNei = max(mag((C[n] - Cf[fi]) & nf), 1e-12);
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
                const vector tOwn = tangentialKappaVec(kappaSolidVec_[o], nf);
                const vector tNei = tangentialKappaVec(kappaSolidVec_[n], nf);
                const vector tK = w[fi]*tOwn + (1.0 - w[fi])*tNei;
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

        const surfaceScalarField::Boundary& wBf = mesh.weights().boundaryField();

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

                    const scalar dOwn = max(mag((pCf[lf] - C[o]) & nf), 1e-12);
                    const scalar dNei = max(mag((neiC[bfi] - pCf[lf]) & nf), 1e-12);
                    rec.deltaF = rec.ownerIsFluid ? dOwn : dNei;
                    rec.deltaS = rec.ownerIsFluid ? dNei : dOwn;
                    const vector kSolidV =
                        rec.ownerIsFluid ? neiKappaVec[bfi] : kappaSolidVec_[o];
                    rec.kappaSNormal = normalKappa(kSolidV, nf);
                    rec.Rc = max
                    (
                        max(uniformRc, faceZoneRc[fullF]),
                        pairRc(solidZoneTag_[o], neiZoneTag[bfi])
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
                    const scalar ko = normalKappa(kappaSolidVec_[o], nf);
                    const scalar kn = normalKappa(neiKappaVec[bfi], nf);
                    const scalar rc = max
                    (
                        faceZoneRc[fullF],
                        pairRc(solidZoneTag_[o], neiZoneTag[bfi])
                    );

                    ProcSolidFace srec;
                    srec.patchi = pi;
                    srec.localFacei = lf;
                    srec.ownerCelli = o;
                    srec.kappaOwnNormal = ko;
                    srec.kappaNeiNormal = kn;
                    srec.deltaOwn = max(mag((pCf[lf] - C[o]) & nf), 1e-12);
                    srec.deltaNei = max(mag((neiC[bfi] - pCf[lf]) & nf), 1e-12);
                    srec.Rc = rc;
                    srec.tK = Zero;

                    if
                    (
                        rc > 0.0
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
                            tangentialKappaVec(kappaSolidVec_[o], nf);
                        const vector tNei =
                            tangentialKappaVec(neiKappaVec[bfi], nf);
                        srec.tK = pw*tOwn + (1.0 - pw)*tNei;
                    }

                    procSolids.append(srec);
                }
            }
        }
    }
    procIfaceFaces_.transfer(procIfaces);
    procSolidFaces_.transfer(procSolids);

    const label nFluidTot = returnReduce(fluidToFullCell_.size(), sumOp<label>());
    const label nIntIfaceTot = returnReduce(ifaceFaces_.size(), sumOp<label>());
    const label nProcIfaceTot =
        returnReduce(procIfaceFaces_.size(), sumOp<label>())/2;
    const label nContactTot =
        returnReduce(solidContactFaces_.size(), sumOp<label>());

    Info<< "monolithicEnergy: mapped " << nFluidTot
        << " fluid cells, " << nIntIfaceTot
        << " local solid-fluid faces, and " << nProcIfaceTot
        << " processor-crossing solid-fluid faces"
        << (nContactTot > 0 ? (word(", ") + Foam::name(nContactTot) + " solid-solid contact faces") : word(""))
        << (hasAnisoSolid_ ? " [anisotropic solids enabled]" : "")
        << "." << endl;

    addressingReady_ = true;
}


void Foam::solvers::monolithicEnergy::updateCoefficients()
{
    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fluidRegionName_);
    const fluidThermo& fThermo =
        fluidMesh.lookupObject<fluidThermo>(physicalProperties::typeName);
    const thermophysicalTransportModel& fTTM =
        fluidMesh.lookupType<thermophysicalTransportModel>();
    const surfaceScalarField& fPhi =
        fluidMesh.lookupObject<surfaceScalarField>("phi");
    const volVectorField& fU =
        fluidMesh.lookupObject<volVectorField>("U");
    const volScalarField& fRho =
        fluidMesh.lookupObject<volScalarField>("rho");

    const volScalarField& fCp = fThermo.Cp();
    const tmp<volScalarField> tfKappaEff = fTTM.kappaEff();
    const volScalarField& fKappaEff = tfKappaEff();

    // 1. Cell-centred kappaEff_ and rhoC_
    scalarField& kCell = kappaEff_.primitiveFieldRef();
    scalarField& rcCell = rhoC_.primitiveFieldRef();
    forAll(isSolid_, c)
    {
        if (isSolid_[c])
        {
            const vector& kv = kappaSolidVec_[c];
            kCell[c] = (kv.x() + kv.y() + kv.z())/3.0;
            rcCell[c] = rhoCSolid_[c];
        }
    }
    forAll(fluidToFullCell_, fc)
    {
        const label c = fluidToFullCell_[fc];
        kCell[c] = fKappaEff[fc];
        rcCell[c] = fRho[fc]*fCp[fc];
    }
    kappaEff_.correctBoundaryConditions();

    // Boundary patch kappaEff_ and kappaFace_ default values
    // (for solid external boundary faces, project orthotropic K onto boundary normal)
    const surfaceScalarField::Boundary& wBf = mesh.weights().boundaryField();
    forAll(mesh.boundary(), pi)
    {
        const fvPatch& fvp = mesh.boundary()[pi];
        fvsPatchScalarField& kfP = kappaFace_.boundaryFieldRef()[pi];
        fvPatchScalarField& kcP = kappaEff_.boundaryFieldRef()[pi];

        if (fvp.coupled())
        {
            const tmp<scalarField> tOwnK = kcP.patchInternalField();
            const tmp<scalarField> tNeiK = kcP.patchNeighbourField();
            const scalarField& ownK = tOwnK();
            const scalarField& neiK = tNeiK();
            const scalarField& pw = wBf[pi];
            forAll(kfP, lf)
            {
                kfP[lf] = pw[lf]*ownK[lf] + (1.0 - pw[lf])*neiK[lf];
            }
        }
        else
        {
            const labelUList& fCells = fvp.faceCells();
            const vectorField& pSf = mesh.Sf().boundaryField()[pi];
            const scalarField& pMagSf = mesh.magSf().boundaryField()[pi];
            forAll(fCells, lf)
            {
                const label c = fCells[lf];
                if (isSolid_[c])
                {
                    const vector nf = pSf[lf]/max(pMagSf[lf], vSmall);
                    const scalar kn = normalKappa(kappaSolidVec_[c], nf);
                    kcP[lf] = kn;
                    kfP[lf] = kn;
                }
                else
                {
                    kcP[lf] = kCell[c];
                    kfP[lf] = kCell[c];
                }
            }
        }
    }

    // Override fluid external (non-coupled, non-interface) patches with fluid patch kappaEff
    const polyBoundaryMesh& fBm = fluidMesh.poly().boundary();
    const polyBoundaryMesh& fullBm = mesh.poly().boundary();
    forAll(fBm, fpi)
    {
        if (fpi == fluidInterfacePatchID_ || fBm[fpi].coupled())
        {
            continue;
        }
        const label fullPi = fullBm.findIndex(fBm[fpi].name());
        if (fullPi == -1)
        {
            continue;
        }
        const tmp<scalarField> tpk = fTTM.kappaEff(fpi);
        const scalarField& pk = tpk();
        const label startF = fBm[fpi].start();
        const label startFull = fullBm[fullPi].start();
        fvPatchScalarField& kcP = kappaEff_.boundaryFieldRef()[fullPi];
        fvsPatchScalarField& kfP = kappaFace_.boundaryFieldRef()[fullPi];
        forAll(pk, lf)
        {
            const label fullFace = fluidToFullFace_[startF + lf];
            const label fullLf = fullFace - startFull;
            if (fullLf >= 0 && fullLf < kcP.size())
            {
                kcP[fullLf] = pk[lf];
                kfP[fullLf] = pk[lf];
            }
        }
    }

    // 2. Internal face kappaFace_
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField& w = mesh.weights().primitiveField();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& nonOrthDelta = mesh.nonOrthDeltaCoeffs().primitiveField();
    scalarField& kFace = kappaFace_.primitiveFieldRef();

    for (label fi = 0; fi < mesh.nInternalFaces(); ++fi)
    {
        const label o = own[fi];
        const label n = nei[fi];
        if (!isSolid_[o] && !isSolid_[n])
        {
            kFace[fi] = w[fi]*kCell[o] + (1.0 - w[fi])*kCell[n];
        }
        else if (isSolid_[o] && isSolid_[n])
        {
            const vector nf = Sf[fi]/max(magSf[fi], vSmall);
            const scalar ko = normalKappa(kappaSolidVec_[o], nf);
            const scalar kn = normalKappa(kappaSolidVec_[n], nf);
            kFace[fi] = monolithicCHT::harmonicConductivity(w[fi], ko, kn);
        }
    }

    // Solid-solid internal faces with explicit contact resistance Rc > 0
    forAll(solidContactFaces_, idx)
    {
        const SolidContactFace& sc = solidContactFaces_[idx];
        const scalar Gf =
            monolithicCHT::seriesConductance
            (
                sc.deltaOwn,
                sc.kappaOwnNormal,
                sc.deltaNei,
                sc.kappaNeiNormal,
                sc.Rc
            );
        kFace[sc.fullFacei] = Gf/max(nonOrthDelta[sc.fullFacei], vSmall);
    }

    // Local solid-fluid interface faces: exact series conductance Gf
    const tmp<scalarField> tIfaceKappa = fTTM.kappaEff(fluidInterfacePatchID_);
    const scalarField& ifaceKappaF = tIfaceKappa();
    forAll(ifaceFaces_, idx)
    {
        const InterfaceFace& rec = ifaceFaces_[idx];
        const scalar Gf =
            monolithicCHT::seriesConductance
            (
                rec.deltaF,
                ifaceKappaF[rec.fluidLocalFacei],
                rec.deltaS,
                rec.kappaSNormal,
                rec.Rc
            );
        kFace[rec.fullFacei] = Gf/max(nonOrthDelta[rec.fullFacei], vSmall);
    }

    // Coupled (processor) solid-solid and solid-fluid faces
    if (Pstream::parRun())
    {
        const surfaceScalarField::Boundary& nonOrthDeltaBf =
            mesh.nonOrthDeltaCoeffs().boundaryField();

        forAll(procSolidFaces_, idx)
        {
            const ProcSolidFace& rec = procSolidFaces_[idx];
            if (rec.Rc > 0.0)
            {
                const scalar Gf =
                    monolithicCHT::seriesConductance
                    (
                        rec.deltaOwn,
                        rec.kappaOwnNormal,
                        rec.deltaNei,
                        rec.kappaNeiNormal,
                        rec.Rc
                    );
                const scalar dc =
                    max(nonOrthDeltaBf[rec.patchi][rec.localFacei], vSmall);
                kappaFace_.boundaryFieldRef()[rec.patchi][rec.localFacei] = Gf/dc;
            }
            else
            {
                const scalar pw = wBf[rec.patchi][rec.localFacei];
                kappaFace_.boundaryFieldRef()[rec.patchi][rec.localFacei] =
                    monolithicCHT::harmonicConductivity
                    (
                        pw,
                        rec.kappaOwnNormal,
                        rec.kappaNeiNormal
                    );
            }
        }

        scalarField bndKappaFw(mesh.nFaces() - mesh.nInternalFaces(), 0.0);
        forAll(procIfaceFaces_, idx)
        {
            const ProcInterfaceFace& rec = procIfaceFaces_[idx];
            if (rec.ownerIsFluid)
            {
                bndKappaFw[rec.bfi] = max(ifaceKappaF[rec.fluidLocalFacei], 1e-30);
            }
        }
        syncTools::swapBoundaryFaceList(mesh, bndKappaFw);

        forAll(procIfaceFaces_, idx)
        {
            const ProcInterfaceFace& rec = procIfaceFaces_[idx];
            const scalar kfW =
                rec.ownerIsFluid
              ? ifaceKappaF[rec.fluidLocalFacei]
              : bndKappaFw[rec.bfi];
            const scalar Gf =
                monolithicCHT::seriesConductance
                (
                    rec.deltaF,
                    kfW,
                    rec.deltaS,
                    rec.kappaSNormal,
                    rec.Rc
                );
            const scalar dc =
                max(nonOrthDeltaBf[rec.patchi][rec.localFacei], vSmall);
            kappaFace_.boundaryFieldRef()[rec.patchi][rec.localFacei] = Gf/dc;
        }
    }

    // 3. Mass flux phi_ [kg/s] and convective flux phiCp_ [W/K]
    phi_ = dimensionedScalar(phi_.dimensions(), 0.0);
    phiCp_ = dimensionedScalar(phiCp_.dimensions(), 0.0);
    const surfaceScalarField fPhiCp(fPhi*fvc::interpolate(fCp));
    const scalarField& fPhiInt = fPhi.primitiveField();
    const scalarField& fPhiCpInt = fPhiCp.primitiveField();
    scalarField& fullPhiInt = phi_.primitiveFieldRef();
    scalarField& fullPhiCpInt = phiCp_.primitiveFieldRef();

    for (label ff = 0; ff < fluidMesh.nInternalFaces(); ++ff)
    {
        const label fullF = fluidToFullFace_[ff];
        if (fullF < mesh.nInternalFaces())
        {
            const scalar sgn = fluidFaceFlipped_[ff] ? -1.0 : 1.0;
            fullPhiInt[fullF] = sgn*fPhiInt[ff];
            fullPhiCpInt[fullF] = sgn*fPhiCpInt[ff];
        }
    }
    forAll(fBm, fpi)
    {
        if (fpi == fluidInterfacePatchID_)
        {
            continue;
        }
        const scalarField& fPatchPhi = fPhi.boundaryField()[fpi];
        const scalarField& fPatchPhiCp = fPhiCp.boundaryField()[fpi];
        const label startF = fBm[fpi].start();

        forAll(fPatchPhiCp, lf)
        {
            const label fullF = fluidToFullFace_[startF + lf];
            const scalar sgn = fluidFaceFlipped_[startF + lf] ? -1.0 : 1.0;
            if (fullF < mesh.nInternalFaces())
            {
                fullPhiInt[fullF] = sgn*fPatchPhi[lf];
                fullPhiCpInt[fullF] = sgn*fPatchPhiCp[lf];
            }
            else
            {
                const label fullPi = fullBm.whichPatch(fullF);
                const label fullLf = fullF - fullBm[fullPi].start();
                phi_.boundaryFieldRef()[fullPi][fullLf] = sgn*fPatchPhi[lf];
                phiCp_.boundaryFieldRef()[fullPi][fullLf] = sgn*fPatchPhiCp[lf];
            }
        }
    }

    // 4. Optional fluid extra source terms: -div(phi, K) + rho*(U & g)
    Sfluid_ = dimensionedScalar(Sfluid_.dimensions(), 0.0);
    if (includeKineticEnergy_ || includeBuoyancyWork_)
    {
        scalarField fExtra(fluidMesh.nCells(), 0.0);
        if (includeKineticEnergy_)
        {
            const volScalarField fK("K", 0.5*magSqr(fU));
            const tmp<volScalarField> tDivPhiK =
                fvc::div(fPhi, fK, "div(phi,K)");
            fExtra -= tDivPhiK().primitiveField();
        }
        if
        (
            includeBuoyancyWork_
         && fluidMesh.foundObject<uniformDimensionedVectorField>("g")
        )
        {
            const uniformDimensionedVectorField& g =
                fluidMesh.lookupObject<uniformDimensionedVectorField>("g");
            fExtra += fRho.primitiveField()*(fU.primitiveField() & g.value());
        }
        scalarField& sFull = Sfluid_.primitiveFieldRef();
        forAll(fluidToFullCell_, fc)
        {
            sFull[fluidToFullCell_[fc]] = fExtra[fc];
        }
    }
}


void Foam::solvers::monolithicEnergy::syncFluidThermo()
{
    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fluidRegionName_);
    fluidThermo& fThermo =
        fluidMesh.lookupObjectRef<fluidThermo>(physicalProperties::typeName);
    const thermophysicalTransportModel& fTTM =
        fluidMesh.lookupType<thermophysicalTransportModel>();
    volScalarField& fRho =
        fluidMesh.lookupObjectRef<volScalarField>("rho");

    volScalarField& Tf = fThermo.T();
    scalarField& TfInt = Tf.primitiveFieldRef();
    const scalarField& Tfull = T_.primitiveField();

    forAll(fluidToFullCell_, fc)
    {
        TfInt[fc] = Tfull[fluidToFullCell_[fc]];
    }

    const tmp<scalarField> tIfaceKappa = fTTM.kappaEff(fluidInterfacePatchID_);
    const scalarField& ifaceKappaF = tIfaceKappa();
    fvPatchScalarField& TwPatch = Tf.boundaryFieldRef()[fluidInterfacePatchID_];

    // Local internal solid-fluid faces
    forAll(ifaceFaces_, idx)
    {
        const InterfaceFace& rec = ifaceFaces_[idx];
        const scalar kfW = ifaceKappaF[rec.fluidLocalFacei];
        const scalar Gf =
            monolithicCHT::seriesConductance
            (
                rec.deltaF,
                kfW,
                rec.deltaS,
                rec.kappaSNormal,
                rec.Rc
            );
        TwPatch[rec.fluidLocalFacei] =
            monolithicCHT::interfaceWallTemperature
            (
                Tfull[rec.fluidCelli],
                Tfull[rec.solidCelli],
                rec.deltaF,
                kfW,
                Gf
            );
    }

    // Processor-crossing solid-fluid faces
    if (Pstream::parRun() && !procIfaceFaces_.empty())
    {
        List<tmp<scalarField>> neiTByPatch(mesh.boundary().size());
        forAll(procIfaceFaces_, idx)
        {
            const ProcInterfaceFace& rec = procIfaceFaces_[idx];
            if (!rec.ownerIsFluid)
            {
                continue;
            }
            if (!neiTByPatch[rec.patchi].valid())
            {
                neiTByPatch[rec.patchi] =
                    T_.boundaryField()[rec.patchi].patchNeighbourField();
            }
            const scalar kfW = ifaceKappaF[rec.fluidLocalFacei];
            const scalar Gf =
                monolithicCHT::seriesConductance
                (
                    rec.deltaF,
                    kfW,
                    rec.deltaS,
                    rec.kappaSNormal,
                    rec.Rc
                );
            TwPatch[rec.fluidLocalFacei] =
                monolithicCHT::interfaceWallTemperature
                (
                    Tfull[rec.ownerCelli],
                    neiTByPatch[rec.patchi]()[rec.localFacei],
                    rec.deltaF,
                    kfW,
                    Gf
                );
        }
    }

    // Copy other external (non-coupled) boundary patch temperatures to fluid
    const polyBoundaryMesh& fBm = fluidMesh.poly().boundary();
    const polyBoundaryMesh& fullBm = mesh.poly().boundary();
    forAll(fBm, fpi)
    {
        if (fpi == fluidInterfacePatchID_ || fBm[fpi].coupled())
        {
            continue;
        }
        const label fullPi = fullBm.findIndex(fBm[fpi].name());
        if (fullPi == -1)
        {
            continue;
        }
        const fvPatchScalarField& srcP = T_.boundaryField()[fullPi];
        fvPatchScalarField& dstP = Tf.boundaryFieldRef()[fpi];
        const label startF = fBm[fpi].start();
        const label startFull = fullBm[fullPi].start();
        forAll(dstP, lf)
        {
            const label fullF = fluidToFullFace_[startF + lf];
            const label fullLf = fullF - startFull;
            if (fullLf >= 0 && fullLf < srcP.size())
            {
                dstP[lf] = srcP[fullLf];
            }
        }
    }

    Tf.correctBoundaryConditions();

    fThermo.he() == fThermo.he(fThermo.p(), Tf);
    fThermo.correct();
    fRho == fThermo.rho();
}


// * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

bool Foam::solvers::monolithicEnergy::dependenciesModified() const
{
    return runTime.controlDict().modified();
}


bool Foam::solvers::monolithicEnergy::read()
{
    solver::read();
    maxDeltaT_ =
        runTime.controlDict().found("maxDeltaT")
      ? runTime.controlDict().lookup<scalar>("maxDeltaT", runTime.userUnits())
      : vGreat;
    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::monolithicEnergy::monolithicEnergy(fvMesh& mesh)
:
    solver(mesh),
    maxDeltaT_(vGreat),

    solidProperties_
    (
        IOobject
        (
            "solidProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),

    fluidRegionName_
    (
        solidProperties_.lookupOrDefault<word>("fluidRegion", "fluid")
    ),
    interfacePatchName_
    (
        solidProperties_.lookupOrDefault<word>
        (
            "interfacePatch",
            "fluid_to_solid"
        )
    ),
    includeKineticEnergy_
    (
        solidProperties_.lookupOrDefault<bool>("includeKineticEnergy", true)
    ),
    includeBuoyancyWork_
    (
        solidProperties_.lookupOrDefault<bool>("includeBuoyancyWork", true)
    ),
    interfaceNonOrthoMask_
    (
        solidProperties_.lookupOrDefault<bool>("interfaceNonOrthoMask", true)
    ),
    kappaJumpMaskRatio_
    (
        solidProperties_.lookupOrDefault<scalar>("kappaJumpMaskRatio", 10.0)
    ),

    T_
    (
        IOobject
        (
            "T",
            runTime.name(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),

    U_
    (
        IOobject
        (
            "U",
            runTime.name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedVector(dimVelocity, Zero)
    ),

    kappaEff_
    (
        IOobject
        (
            "kappaEff",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/(dimLength*dimTemperature), 0.026)
    ),

    rhoC_
    (
        IOobject
        (
            "rhoC",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimEnergy/(dimVolume*dimTemperature), 1200.0)
    ),

    qVol_
    (
        IOobject
        (
            "qVol",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0.0)
    ),

    Sfluid_
    (
        IOobject
        (
            "Sfluid",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0.0)
    ),

    phi_
    (
        IOobject
        (
            "phi",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimMass/dimTime, 0.0)
    ),

    phiCp_
    (
        IOobject
        (
            "phiCp",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/dimTemperature, 0.0)
    ),

    kappaFace_
    (
        IOobject
        (
            "kappaFace",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPower/(dimLength*dimTemperature), 0.026)
    ),

    ttmAdapter_
    (
        new monolithicThermophysicalTransport(mesh, T_, kappaEff_)
    ),

    isSolid_(mesh.nCells(), false),
    kappaSolidVec_(mesh.nCells(), vector(10.0, 10.0, 10.0)),
    rhoCSolid_(mesh.nCells(), 2.0e6),
    solidZoneTag_(mesh.nCells(), -1),
    hasAnisoSolid_(false),
    addressingReady_(false),
    fluidInterfacePatchID_(-1)
{
    const dictionary& defDict = solidProperties_.subDict("default");
    const scalar defRho = defDict.lookupOrDefault<scalar>("rho", 2000.0);
    const scalar defCv = defDict.lookupOrDefault<scalar>("Cv", 1000.0);
    if (!defDict.found("kappa") && !defDict.found("Kappa"))
    {
        FatalErrorInFunction
            << "solidProperties::default must specify either 'kappa' or 'Kappa'."
            << exit(FatalError);
    }
    const vector defKappaVec =
        readKappaVector(defDict, vector(10.0, 10.0, 10.0), hasAnisoSolid_);

    kappaSolidVec_ = defKappaVec;
    rhoCSolid_ = defRho*defCv;

    DynamicList<word> tagNames;
    auto getOrAddTag = [&](const word& zName) -> label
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
    };

    const wordList solidZones(solidProperties_.lookup<wordList>("solidZones"));
    forAll(solidZones, zi)
    {
        const word& zName = solidZones[zi];
        const label tag = getOrAddTag(zName);
        const label zoneID = mesh.cellZones().findIndex(zName);
        if (zoneID != -1)
        {
            const labelList& cells = mesh.cellZones()[zoneID];
            forAll(cells, i)
            {
                isSolid_[cells[i]] = true;
                solidZoneTag_[cells[i]] = tag;
            }
        }
    }

    scalarField& qCells = qVol_.primitiveFieldRef();
    const scalarField& V = mesh.V().primitiveField();

    if (solidProperties_.found("zones"))
    {
        const dictionary& zonesDict = solidProperties_.subDict("zones");
        forAllConstIter(dictionary, zonesDict, iter)
        {
            const word& zName = iter().keyword();
            const dictionary& zDict = iter().dict();
            const label tag = getOrAddTag(zName);
            const label zoneID = mesh.cellZones().findIndex(zName);
            const vector zKappaVec =
                readKappaVector(zDict, defKappaVec, hasAnisoSolid_);
            const scalar zRho = zDict.lookupOrDefault<scalar>("rho", defRho);
            const scalar zCv = zDict.lookupOrDefault<scalar>("Cv", defCv);

            scalar Vtot = 0.0;
            if (zoneID != -1)
            {
                const labelList& cells = mesh.cellZones()[zoneID];
                forAll(cells, i)
                {
                    const label c = cells[i];
                    isSolid_[c] = true;
                    solidZoneTag_[c] = tag;
                    kappaSolidVec_[c] = zKappaVec;
                    rhoCSolid_[c] = zRho*zCv;
                    Vtot += V[c];
                }
            }
            reduce(Vtot, sumOp<scalar>());

            if (zDict.found("Q"))
            {
                const scalar Q = zDict.lookup<scalar>("Q");
                const scalar qDensity = Q/max(Vtot, vSmall);
                if (zoneID != -1)
                {
                    const labelList& cells = mesh.cellZones()[zoneID];
                    forAll(cells, i)
                    {
                        qCells[cells[i]] += qDensity;
                    }
                }
                Info<< "monolithicEnergy: zone '" << zName
                    << "' Kappa=" << zKappaVec << " W/mK, Q=" << Q
                    << " W (V=" << Vtot << " m^3, q=" << qDensity << " W/m^3)"
                    << endl;
            }
            else if (zDict.found("q"))
            {
                const scalar qDensity = zDict.lookup<scalar>("q");
                if (zoneID != -1)
                {
                    const labelList& cells = mesh.cellZones()[zoneID];
                    forAll(cells, i)
                    {
                        qCells[cells[i]] += qDensity;
                    }
                }
                Info<< "monolithicEnergy: zone '" << zName
                    << "' Kappa=" << zKappaVec << " W/mK, q=" << qDensity
                    << " W/m^3" << endl;
            }
            else
            {
                Info<< "monolithicEnergy: zone '" << zName
                    << "' Kappa=" << zKappaVec << " W/mK" << endl;
            }
        }
    }
    solidZoneNames_.transfer(tagNames);

    scalarField& kCell = kappaEff_.primitiveFieldRef();
    forAll(isSolid_, c)
    {
        if (isSolid_[c])
        {
            const vector& kv = kappaSolidVec_[c];
            kCell[c] = (kv.x() + kv.y() + kv.z())/3.0;
        }
    }

    read();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::monolithicEnergy::~monolithicEnergy()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::solvers::monolithicEnergy::maxDeltaT() const
{
    return min(fvModels().maxDeltaT(), maxDeltaT_);
}


void Foam::solvers::monolithicEnergy::preSolve()
{
    fvModels().preUpdateMesh();
    mesh_.update();
}


void Foam::solvers::monolithicEnergy::moveMesh()
{}


void Foam::solvers::monolithicEnergy::motionCorrector()
{}


void Foam::solvers::monolithicEnergy::prePredictor()
{}


void Foam::solvers::monolithicEnergy::momentumTransportPredictor()
{}


void Foam::solvers::monolithicEnergy::thermophysicalTransportPredictor()
{}


void Foam::solvers::monolithicEnergy::momentumPredictor()
{}


void Foam::solvers::monolithicEnergy::thermophysicalPredictor()
{
    initAddressing();
    updateCoefficients();

    T_.storePrevIter();

    while (pimple.correctNonOrthogonal())
    {
        const tmp<surfaceVectorField> tGradTf =
            fvc::interpolate(fvc::grad(T_));
        const surfaceVectorField& gradTf = tGradTf();

        tmp<surfaceScalarField> tNonOrthoFlux
        (
            kappaFace_*mesh.magSf()
           *(mesh.nonOrthCorrectionVectors() & gradTf)
        );
        surfaceScalarField& nonOrthoFlux = tNonOrthoFlux.ref();

        scalarField& nofInt = nonOrthoFlux.primitiveFieldRef();
        forAll(nonOrthoMask_, fi)
        {
            if (nonOrthoMask_[fi])
            {
                nofInt[fi] = 0.0;
            }
        }

        // Add tangential anisotropic cross-diffusion on unmasked non-axis-aligned faces
        if (hasAnisoSolid_ && !anisoCrossFaces_.empty())
        {
            const scalarField& magSf = mesh.magSf().primitiveField();
            const vectorField& gradTInt = gradTf.primitiveField();
            forAll(anisoCrossFaces_, idx)
            {
                const AnisoCrossFace& ac = anisoCrossFaces_[idx];
                nofInt[ac.fullFacei] +=
                    (ac.tK & gradTInt[ac.fullFacei])*magSf[ac.fullFacei];
            }
        }

        // Mask coupled (processor) interfaces & add coupled anisotropic cross-diffusion
        forAll(mesh.boundary(), pi)
        {
            const fvPatch& fvp = mesh.boundary()[pi];
            if (!fvp.coupled())
            {
                continue;
            }
            fvsPatchScalarField& nofP = nonOrthoFlux.boundaryFieldRef()[pi];
            const label start = fvp.start();
            forAll(nofP, lf)
            {
                const label bfi = (start + lf) - mesh.nInternalFaces();
                if (nonOrthoMaskBoundary_[bfi])
                {
                    nofP[lf] = 0.0;
                }
            }
        }
        if (hasAnisoSolid_ && Pstream::parRun() && !procSolidFaces_.empty())
        {
            forAll(procSolidFaces_, idx)
            {
                const ProcSolidFace& rec = procSolidFaces_[idx];
                if (mag(rec.tK) > 1e-12)
                {
                    const vector g = gradTf.boundaryField()[rec.patchi][rec.localFacei];
                    const scalar a = mesh.magSf().boundaryField()[rec.patchi][rec.localFacei];
                    nonOrthoFlux.boundaryFieldRef()[rec.patchi][rec.localFacei] +=
                        (rec.tK & g)*a;
                }
            }
        }

        fvScalarMatrix TEqn
        (
            fvm::ddt(rhoC_, T_)
          + fvm::div(phiCp_, T_, "div(phiCp,T)")
          - fvm::laplacian(kappaFace_, T_, "laplacian(kappaFace,T)")
         ==
            qVol_
          + Sfluid_
          + fvc::div(nonOrthoFlux)
          + fvModels().source(rhoC_, T_)
        );

        TEqn.relax();

        fvConstraints().constrain(TEqn);

        TEqn.solve();

        fvConstraints().constrain(T_);
    }

    // Optional explicit field relaxation (safe for high-k metals)
    T_.relax();

    syncFluidThermo();
}


void Foam::solvers::monolithicEnergy::pressureCorrector()
{}


void Foam::solvers::monolithicEnergy::momentumTransportCorrector()
{}


void Foam::solvers::monolithicEnergy::thermophysicalTransportCorrector()
{}


void Foam::solvers::monolithicEnergy::postSolve()
{
    if (!addressingReady_)
    {
        return;
    }

    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fluidRegionName_);
    const volVectorField& fU = fluidMesh.lookupObject<volVectorField>("U");
    vectorField& uFull = U_.primitiveFieldRef();
    uFull = Zero;
    const vectorField& uFluid = fU.primitiveField();
    forAll(fluidToFullCell_, fc)
    {
        uFull[fluidToFullCell_[fc]] = uFluid[fc];
    }
}


// ************************************************************************* //
