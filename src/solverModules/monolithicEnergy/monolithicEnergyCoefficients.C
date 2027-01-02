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
#include "fvcDiv.H"
#include "fvcSurfaceIntegrate.H"
#include "extrapolatedCalculatedFvPatchFields.H"
#include "surfaceInterpolate.H"
#include "syncTools.H"

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::solvers::monolithicEnergy::updateCoefficients()
{
    // 1. Cell-centred kappaEff_ and rhoC_ across solids and all fluid regions
    scalarField& kCell = kappaEff_.primitiveFieldRef();
    scalarField& rcCell = rhoC_.primitiveFieldRef();
    forAll(isSolid_, c)
    {
        if (isSolid_[c])
        {
            kCell[c] = monolithicCHT::meanConductivity(kappaSolid_[c]);
            rcCell[c] = rhoCSolid_[c];
        }
    }

    forAll(fluidViews_, ri)
    {
        const FluidRegionView& fv = fluidViews_[ri];
        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
        const fluidThermo& fThermo =
            fluidMesh.lookupObject<fluidThermo>(physicalProperties::typeName);
        const thermophysicalTransportModel& fTTM =
            fluidMesh.lookupType<thermophysicalTransportModel>();
        const volScalarField& fRho =
            fluidMesh.lookupObject<volScalarField>("rho");
        const volScalarField& fCp = fThermo.Cp();
        const tmp<volScalarField> tfKappaEff = fTTM.kappaEff();
        const volScalarField& fKappaEff = tfKappaEff();

        forAll(fv.fluidToFullCell, fc)
        {
            const label c = fv.fluidToFullCell[fc];
            kCell[c] = fKappaEff[fc];
            rcCell[c] = fRho[fc]*fCp[fc];
        }
    }

    kappaEff_.correctBoundaryConditions();
    rhoC_.correctBoundaryConditions();

    if (!rhoCInitialised_)
    {
        rhoC_.oldTimeRef() = rhoC_;
        rhoCInitialised_ = true;
    }

    // Boundary patch kappaEff_ and kappaFace_ default values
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
                kfP[lf] = pw[lf]*ownK[lf] + (scalar(1) - pw[lf])*neiK[lf];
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
                    const scalar kn =
                        monolithicCHT::normalConductivity(kappaSolid_[c], nf);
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

    // Override fluid external patches with each fluid region's patch kappaEff
    const polyBoundaryMesh& fullBm = mesh.poly().boundary();
    forAll(fluidViews_, ri)
    {
        const FluidRegionView& fv = fluidViews_[ri];
        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
        const thermophysicalTransportModel& fTTM =
            fluidMesh.lookupType<thermophysicalTransportModel>();
        const polyBoundaryMesh& fBm = fluidMesh.poly().boundary();

        forAll(fBm, fpi)
        {
            if (fpi == fv.interfacePatchID || fBm[fpi].coupled())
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
                const label fullFace = fv.fluidToFullFace[startF + lf];
                const label fullLf = fullFace - startFull;
                if (fullLf >= 0 && fullLf < kcP.size())
                {
                    kcP[fullLf] = pk[lf];
                    kfP[fullLf] = pk[lf];
                }
            }
        }
    }

    // 2. Internal face kappaFace_
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField& w = mesh.weights().primitiveField();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& nonOrthDelta =
        mesh.nonOrthDeltaCoeffs().primitiveField();
    scalarField& kFace = kappaFace_.primitiveFieldRef();

    for (label fi = 0; fi < mesh.nInternalFaces(); ++fi)
    {
        const label o = own[fi];
        const label n = nei[fi];
        if (!isSolid_[o] && !isSolid_[n])
        {
            kFace[fi] = w[fi]*kCell[o] + (scalar(1) - w[fi])*kCell[n];
        }
        else if (isSolid_[o] && isSolid_[n])
        {
            const vector nf = Sf[fi]/max(magSf[fi], vSmall);
            const scalar ko =
                monolithicCHT::normalConductivity(kappaSolid_[o], nf);
            const scalar kn =
                monolithicCHT::normalConductivity(kappaSolid_[n], nf);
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

    // Solid-fluid interface faces across all fluid regions (local + parallel)
    const surfaceScalarField::Boundary& nonOrthDeltaBf =
        mesh.nonOrthDeltaCoeffs().boundaryField();

    forAll(fluidViews_, ri)
    {
        const FluidRegionView& fv = fluidViews_[ri];
        tmp<scalarField> tIfaceKappa;
        const bool hasLocalIface = (fv.interfacePatchID != -1);
        if (hasLocalIface)
        {
            const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
            const thermophysicalTransportModel& fTTM =
                fluidMesh.lookupType<thermophysicalTransportModel>();
            tIfaceKappa = fTTM.kappaEff(fv.interfacePatchID);
        }

        if (hasLocalIface)
        {
            const scalarField& ifaceKappaF = tIfaceKappa();
            forAll(fv.ifaceFaces, idx)
            {
                const InterfaceFace& rec = fv.ifaceFaces[idx];
                const scalar Gf =
                    monolithicCHT::seriesConductance
                    (
                        rec.deltaF,
                        ifaceKappaF[rec.fluidLocalFacei],
                        rec.deltaS,
                        rec.kappaSNormal,
                        rec.Rc
                    );
                kFace[rec.fullFacei] =
                    Gf/max(nonOrthDelta[rec.fullFacei], vSmall);
            }
        }

        const bool anyProcIface =
            Pstream::parRun()
         && returnReduce(!fv.procIfaceFaces.empty(), orOp<bool>());
        if (anyProcIface)
        {
            scalarField bndKappaFw(mesh.nFaces() - mesh.nInternalFaces(), 0);
            if (hasLocalIface)
            {
                const scalarField& ifaceKappaF = tIfaceKappa();
                forAll(fv.procIfaceFaces, idx)
                {
                    const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
                    if (rec.ownerIsFluid)
                    {
                        bndKappaFw[rec.bfi] = max
                        (
                            ifaceKappaF[rec.fluidLocalFacei],
                            scalar(1e-30)
                        );
                    }
                }
            }
            syncTools::swapBoundaryFaceList(mesh, bndKappaFw);

            forAll(fv.procIfaceFaces, idx)
            {
                const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
                const scalar kfW =
                    (rec.ownerIsFluid && hasLocalIface)
                  ? tIfaceKappa()[rec.fluidLocalFacei]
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
                kappaFace_.boundaryFieldRef()[rec.patchi][rec.localFacei] =
                    Gf/dc;
            }
        }
    }

    // Coupled (processor) solid-solid faces
    if (Pstream::parRun())
    {
        forAll(procSolidFaces_, idx)
        {
            const ProcSolidFace& rec = procSolidFaces_[idx];
            fvsPatchScalarField& kfP =
                kappaFace_.boundaryFieldRef()[rec.patchi];
            if (rec.Rc > 0)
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
                kfP[rec.localFacei] = Gf/dc;
            }
            else
            {
                const scalar pw = wBf[rec.patchi][rec.localFacei];
                kfP[rec.localFacei] =
                    monolithicCHT::harmonicConductivity
                    (
                        pw,
                        rec.kappaOwnNormal,
                        rec.kappaNeiNormal
                    );
            }
        }
    }

    forAll(shells_, si)
    {
        shells_[si].zeroDecoupledKappa(kappaFace_);
    }

    // 3. Mass flux phi_, convective flux phiCp_, and optional Sfluid_
    phi_ = dimensionedScalar(phi_.dimensions(), 0);
    phiCp_ = dimensionedScalar(phiCp_.dimensions(), 0);
    Sfluid_ = dimensionedScalar(Sfluid_.dimensions(), 0);
    scalarField& fullPhiInt = phi_.primitiveFieldRef();
    scalarField& fullPhiCpInt = phiCp_.primitiveFieldRef();
    scalarField& sFull = Sfluid_.primitiveFieldRef();

    forAll(fluidViews_, ri)
    {
        const FluidRegionView& fv = fluidViews_[ri];
        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
        const fluidThermo& fThermo =
            fluidMesh.lookupObject<fluidThermo>(physicalProperties::typeName);
        const surfaceScalarField& fPhi =
            fluidMesh.lookupObject<surfaceScalarField>("phi");
        const volVectorField& fU =
            fluidMesh.lookupObject<volVectorField>("U");
        const volScalarField& fRho =
            fluidMesh.lookupObject<volScalarField>("rho");
        const volScalarField& fCp = fThermo.Cp();
        const polyBoundaryMesh& fBm = fluidMesh.poly().boundary();

        const surfaceScalarField fPhiCp(fPhi*fvc::interpolate(fCp));
        const scalarField& fPhiInt = fPhi.primitiveField();
        const scalarField& fPhiCpInt = fPhiCp.primitiveField();

        for (label ff = 0; ff < fluidMesh.nInternalFaces(); ++ff)
        {
            const label fullF = fv.fluidToFullFace[ff];
            if (fullF < mesh.nInternalFaces())
            {
                const scalar sgn = fv.fluidFaceFlipped[ff] ? -1 : 1;
                fullPhiInt[fullF] = sgn*fPhiInt[ff];
                fullPhiCpInt[fullF] = sgn*fPhiCpInt[ff];
            }
        }
        forAll(fBm, fpi)
        {
            if (fpi == fv.interfacePatchID)
            {
                continue;
            }
            const scalarField& fPatchPhi = fPhi.boundaryField()[fpi];
            const scalarField& fPatchPhiCp = fPhiCp.boundaryField()[fpi];
            const label startF = fBm[fpi].start();

            forAll(fPatchPhiCp, lf)
            {
                const label fullF = fv.fluidToFullFace[startF + lf];
                const scalar sgn = fv.fluidFaceFlipped[startF + lf] ? -1 : 1;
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
                    phiCp_.boundaryFieldRef()[fullPi][fullLf] =
                        sgn*fPatchPhiCp[lf];
                }
            }
        }

        if (includeKineticEnergy_ || includeBuoyancyWork_)
        {
            scalarField fExtra(fluidMesh.nCells(), 0);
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
                fExtra +=
                    fRho.primitiveField()*(fU.primitiveField() & g.value());
            }
            forAll(fv.fluidToFullCell, fc)
            {
                sFull[fv.fluidToFullCell[fc]] = fExtra[fc];
            }
        }
    }
}


Foam::tmp<Foam::volVectorField>
Foam::solvers::monolithicEnergy::computeInterfaceAwareGradT() const
{
    tmp<volVectorField> tGradT
    (
        volVectorField::New
        (
            "gradT",
            mesh,
            dimensionedVector(dimTemperature/dimLength, Zero),
            extrapolatedCalculatedFvPatchVectorField::typeName
        )
    );
    volVectorField& gradT = tGradT.ref();
    gradT.internalFieldRef() =
        fvc::surfaceIntegrate(mesh.Sf()*fvc::interpolate(T_));
    vectorField& gInt = gradT.primitiveFieldRef();

    const scalarField& Tfull = T_.primitiveField();
    const scalarField& V = mesh.V().primitiveField();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& w = mesh.weights().primitiveField();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    // 1. Replace linear face T with side-specific interface Tw on local and
    //    processor-crossing solid-fluid faces for every fluid region
    const surfaceScalarField::Boundary& wBf = mesh.weights().boundaryField();
    List<tmp<scalarField>> neiTByPatch(mesh.boundary().size());

    forAll(fluidViews_, ri)
    {
        const FluidRegionView& fv = fluidViews_[ri];
        const bool hasLocalIface = (fv.interfacePatchID != -1);
        tmp<scalarField> tIfaceKappa;
        bool useQr = false;
        if (hasLocalIface)
        {
            const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
            const thermophysicalTransportModel& fTTM =
                fluidMesh.lookupType<thermophysicalTransportModel>();
            tIfaceKappa = fTTM.kappaEff(fv.interfacePatchID);
            useQr =
                fv.radiationActive
             && (fv.qrIface.size() == tIfaceKappa().size());
        }

        if (hasLocalIface)
        {
            const scalarField& ifaceKappaF = tIfaceKappa();
            forAll(fv.ifaceFaces, idx)
            {
                const InterfaceFace& rec = fv.ifaceFaces[idx];
                const label fi = rec.fullFacei;
                const scalar Tf = Tfull[rec.fluidCelli];
                const scalar Ts = Tfull[rec.solidCelli];
                const scalar kfW =
                    max(ifaceKappaF[rec.fluidLocalFacei], scalar(1e-30));
                const scalar ksN = max(rec.kappaSNormal, scalar(1e-30));
                const scalar qrf =
                    useQr ? fv.qrIface[rec.fluidLocalFacei] : scalar(0);
                const scalar TwF =
                    monolithicCHT::interfaceWallTemperatureWithQr
                    (
                        Tf,
                        Ts,
                        rec.deltaF,
                        kfW,
                        rec.deltaS,
                        ksN,
                        rec.Rc,
                        qrf
                    );
                const scalar TwS =
                    monolithicCHT::solidSideWallTemperatureWithQr
                    (
                        Tf,
                        Ts,
                        rec.deltaF,
                        kfW,
                        rec.deltaS,
                        ksN,
                        rec.Rc,
                        qrf
                    );
                const scalar TfLin =
                    w[fi]*Tfull[own[fi]] + (scalar(1) - w[fi])*Tfull[nei[fi]];

                if (rec.fluidIsOwner)
                {
                    gInt[rec.fluidCelli] +=
                        ((TwF - TfLin)/V[rec.fluidCelli])*Sf[fi];
                    gInt[rec.solidCelli] -=
                        ((TwS - TfLin)/V[rec.solidCelli])*Sf[fi];
                }
                else
                {
                    gInt[rec.solidCelli] +=
                        ((TwS - TfLin)/V[rec.solidCelli])*Sf[fi];
                    gInt[rec.fluidCelli] -=
                        ((TwF - TfLin)/V[rec.fluidCelli])*Sf[fi];
                }
            }
        }

        const bool anyProcIface =
            Pstream::parRun()
         && returnReduce(!fv.procIfaceFaces.empty(), orOp<bool>());
        if (anyProcIface)
        {
            const bool anyUseQr = returnReduce(useQr, orOp<bool>());
            scalarField bndKappaFw(mesh.nFaces() - mesh.nInternalFaces(), 0);
            scalarField bndQr(mesh.nFaces() - mesh.nInternalFaces(), 0);
            if (hasLocalIface)
            {
                const scalarField& ifaceKappaF = tIfaceKappa();
                forAll(fv.procIfaceFaces, idx)
                {
                    const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
                    if (rec.ownerIsFluid)
                    {
                        bndKappaFw[rec.bfi] = ifaceKappaF[rec.fluidLocalFacei];
                        if (useQr)
                        {
                            bndQr[rec.bfi] = fv.qrIface[rec.fluidLocalFacei];
                        }
                    }
                }
            }
            syncTools::swapBoundaryFaceList(mesh, bndKappaFw);
            if (anyUseQr)
            {
                syncTools::swapBoundaryFaceList(mesh, bndQr);
            }

            forAll(fv.procIfaceFaces, idx)
            {
                const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
                if (!neiTByPatch[rec.patchi].valid())
                {
                    neiTByPatch[rec.patchi] =
                        T_.boundaryField()[rec.patchi].patchNeighbourField();
                }
                const scalar Town = Tfull[rec.ownerCelli];
                const scalar Tnei = neiTByPatch[rec.patchi]()[rec.localFacei];
                const scalar Tf = rec.ownerIsFluid ? Town : Tnei;
                const scalar Ts = rec.ownerIsFluid ? Tnei : Town;
                const scalar kfW =
                    max
                    (
                        (rec.ownerIsFluid && hasLocalIface)
                      ? tIfaceKappa()[rec.fluidLocalFacei]
                      : bndKappaFw[rec.bfi],
                        scalar(1e-30)
                    );
                const scalar ksN = max(rec.kappaSNormal, scalar(1e-30));
                const scalar qrf =
                    anyUseQr
                  ? ((rec.ownerIsFluid && useQr)
                       ? fv.qrIface[rec.fluidLocalFacei]
                       : bndQr[rec.bfi])
                  : scalar(0);
                const scalar TwOwn =
                    rec.ownerIsFluid
                  ? monolithicCHT::interfaceWallTemperatureWithQr
                    (
                        Tf,
                        Ts,
                        rec.deltaF,
                        kfW,
                        rec.deltaS,
                        ksN,
                        rec.Rc,
                        qrf
                    )
                  : monolithicCHT::solidSideWallTemperatureWithQr
                    (
                        Tf,
                        Ts,
                        rec.deltaF,
                        kfW,
                        rec.deltaS,
                        ksN,
                        rec.Rc,
                        qrf
                    );
                const scalar pw = wBf[rec.patchi][rec.localFacei];
                const scalar TfLin = pw*Town + (scalar(1) - pw)*Tnei;
                const vector& sfp =
                    mesh.Sf().boundaryField()[rec.patchi][rec.localFacei];

                gInt[rec.ownerCelli] +=
                    ((TwOwn - TfLin)/V[rec.ownerCelli])*sfp;
            }
        }
    }

    // 2. Replace linear face T on solid-solid contact-resistance faces
    forAll(solidContactFaces_, idx)
    {
        const SolidContactFace& sc = solidContactFaces_[idx];
        const label fi = sc.fullFacei;
        const label o = own[fi];
        const label n = nei[fi];
        const scalar ko = max(sc.kappaOwnNormal, scalar(1e-30));
        const scalar kn = max(sc.kappaNeiNormal, scalar(1e-30));
        const scalar Gf =
            monolithicCHT::seriesConductance
            (
                sc.deltaOwn,
                ko,
                sc.deltaNei,
                kn,
                sc.Rc
            );
        const scalar qf = Gf*(Tfull[n] - Tfull[o]);
        const scalar TwO = Tfull[o] + (max(sc.deltaOwn, scalar(1e-12))/ko)*qf;
        const scalar TwN = Tfull[n] - (max(sc.deltaNei, scalar(1e-12))/kn)*qf;
        const scalar TfLin = w[fi]*Tfull[o] + (scalar(1) - w[fi])*Tfull[n];

        gInt[o] += ((TwO - TfLin)/V[o])*Sf[fi];
        gInt[n] -= ((TwN - TfLin)/V[n])*Sf[fi];
    }

    // 3. Replace linear face T on processor solid-solid contact faces
    if (Pstream::parRun() && !procSolidFaces_.empty())
    {
        forAll(procSolidFaces_, idx)
        {
            const ProcSolidFace& rec = procSolidFaces_[idx];
            if (rec.Rc <= 0)
            {
                continue;
            }
            if (!neiTByPatch[rec.patchi].valid())
            {
                neiTByPatch[rec.patchi] =
                    T_.boundaryField()[rec.patchi].patchNeighbourField();
            }
            const scalar Town = Tfull[rec.ownerCelli];
            const scalar Tnei = neiTByPatch[rec.patchi]()[rec.localFacei];
            const scalar ko = max(rec.kappaOwnNormal, scalar(1e-30));
            const scalar kn = max(rec.kappaNeiNormal, scalar(1e-30));
            const scalar Gf =
                monolithicCHT::seriesConductance
                (
                    rec.deltaOwn,
                    ko,
                    rec.deltaNei,
                    kn,
                    rec.Rc
                );
            const scalar qf = Gf*(Tnei - Town);
            const scalar TwO = Town + (max(rec.deltaOwn, scalar(1e-12))/ko)*qf;
            const scalar pw = wBf[rec.patchi][rec.localFacei];
            const scalar TfLin = pw*Town + (scalar(1) - pw)*Tnei;
            const vector& sfp =
                mesh.Sf().boundaryField()[rec.patchi][rec.localFacei];
            gInt[rec.ownerCelli] += ((TwO - TfLin)/V[rec.ownerCelli])*sfp;
        }
    }

    gradT.correctBoundaryConditions();
    return tGradT;
}


void Foam::solvers::monolithicEnergy::syncFluidThermo()
{
    const scalarField& Tfull = T_.primitiveField();
    const polyBoundaryMesh& fullBm = mesh.poly().boundary();
    List<tmp<scalarField>> neiTByPatch(mesh.boundary().size());

    // Track patches owned by exterior thin shells so their wall T survives
    boolList isShellPatch(fullBm.size(), false);
    forAll(shells_, si)
    {
        if (shells_[si].isPatch() && shells_[si].patchID() >= 0)
        {
            isShellPatch[shells_[si].patchID()] = true;
        }
    }

    forAll(fluidViews_, ri)
    {
        const FluidRegionView& fv = fluidViews_[ri];
        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
        fluidThermo& fThermo =
            fluidMesh.lookupObjectRef<fluidThermo>
            (
                physicalProperties::typeName
            );
        const thermophysicalTransportModel& fTTM =
            fluidMesh.lookupType<thermophysicalTransportModel>();
        volScalarField& fRho =
            fluidMesh.lookupObjectRef<volScalarField>("rho");

        volScalarField& Tf = fThermo.T();
        scalarField& TfInt = Tf.primitiveFieldRef();

        forAll(fv.fluidToFullCell, fc)
        {
            TfInt[fc] = Tfull[fv.fluidToFullCell[fc]];
        }

        if (fv.interfacePatchID != -1)
        {
            const tmp<scalarField> tIfaceKappa =
                fTTM.kappaEff(fv.interfacePatchID);
            const scalarField& ifaceKappaF = tIfaceKappa();
            fvPatchScalarField& TwPatch =
                Tf.boundaryFieldRef()[fv.interfacePatchID];
            const bool useQr =
                fv.radiationActive
             && (fv.qrIface.size() == ifaceKappaF.size());
            const bool useBoil =
                wallBoiling_.active
             && wallBoiling_.initialised
             && (wallBoiling_.fluidIdx == ri);
            const bool useCond =
                condensation_.active
             && condensation_.initialised
             && (condensation_.fluidIdx == ri);

            forAll(fv.ifaceFaces, idx)
            {
                const InterfaceFace& rec = fv.ifaceFaces[idx];
                scalar kfW = ifaceKappaF[rec.fluidLocalFacei];
                if (useBoil)
                {
                    kfW += wallBoiling_.hBoilIface[idx]*rec.deltaF;
                }
                scalar qrf =
                    useQr ? fv.qrIface[rec.fluidLocalFacei] : scalar(0);
                if (useCond)
                {
                    qrf += condensation_.qCondIface[idx];
                }
                TwPatch[rec.fluidLocalFacei] =
                    monolithicCHT::interfaceWallTemperatureWithQr
                    (
                        Tfull[rec.fluidCelli],
                        Tfull[rec.solidCelli],
                        rec.deltaF,
                        kfW,
                        rec.deltaS,
                        rec.kappaSNormal,
                        rec.Rc,
                        qrf
                    );
            }

            if (Pstream::parRun() && !fv.procIfaceFaces.empty())
            {
                forAll(fv.procIfaceFaces, idx)
                {
                    const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
                    if (!rec.ownerIsFluid)
                    {
                        continue;
                    }
                    if (!neiTByPatch[rec.patchi].valid())
                    {
                        neiTByPatch[rec.patchi] =
                            T_.boundaryField()[rec.patchi]
                                .patchNeighbourField();
                    }
                    scalar kfW = ifaceKappaF[rec.fluidLocalFacei];
                    if (useBoil)
                    {
                        kfW += wallBoiling_.hBoilProcIface[idx]*rec.deltaF;
                    }
                    scalar qrf =
                        useQr ? fv.qrIface[rec.fluidLocalFacei] : scalar(0);
                    if (useCond)
                    {
                        qrf += condensation_.qCondProcIface[idx];
                    }
                    TwPatch[rec.fluidLocalFacei] =
                        monolithicCHT::interfaceWallTemperatureWithQr
                        (
                            Tfull[rec.ownerCelli],
                            neiTByPatch[rec.patchi]()[rec.localFacei],
                            rec.deltaF,
                            kfW,
                            rec.deltaS,
                            rec.kappaSNormal,
                            rec.Rc,
                            qrf
                        );
                }
            }
        }

        // Copy external (non-coupled) boundary patch temperatures to fluid
        const polyBoundaryMesh& fBm = fluidMesh.poly().boundary();
        forAll(fBm, fpi)
        {
            if (fpi == fv.interfacePatchID || fBm[fpi].coupled())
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
                const label fullF = fv.fluidToFullFace[startF + lf];
                const label fullLf = fullF - startFull;
                if (fullLf >= 0 && fullLf < srcP.size())
                {
                    dstP[lf] = srcP[fullLf];
                }
            }
        }

        Tf.correctBoundaryConditions();

        // Re-apply shell-owned exterior wall T so zeroGradient fluid patches
        // expose the true shell inner-skin temperature to radiation/wallFuncs
        forAll(fBm, fpi)
        {
            if (fpi == fv.interfacePatchID || fBm[fpi].coupled())
            {
                continue;
            }
            const label fullPi = fullBm.findIndex(fBm[fpi].name());
            if (fullPi == -1 || !isShellPatch[fullPi])
            {
                continue;
            }
            const fvPatchScalarField& srcP = T_.boundaryField()[fullPi];
            fvPatchScalarField& dstP = Tf.boundaryFieldRef()[fpi];
            const label startF = fBm[fpi].start();
            const label startFull = fullBm[fullPi].start();
            forAll(dstP, lf)
            {
                const label fullF = fv.fluidToFullFace[startF + lf];
                const label fullLf = fullF - startFull;
                if (fullLf >= 0 && fullLf < srcP.size())
                {
                    dstP[lf] = srcP[fullLf];
                }
            }
        }

        fThermo.he() == fThermo.he(fThermo.p(), Tf);
        fThermo.correct();
        fRho == fThermo.rho();
    }
}


// ************************************************************************* //
