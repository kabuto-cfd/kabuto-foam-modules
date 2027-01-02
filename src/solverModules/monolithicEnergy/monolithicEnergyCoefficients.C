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
            kCell[c] = (kv.x() + kv.y() + kv.z())/3;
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
    rhoC_.correctBoundaryConditions();

    if (!rhoCInitialised_)
    {
        rhoC_.oldTimeRef() = rhoC_;
        rhoCInitialised_ = true;
    }

    // Boundary patch kappaEff_ and kappaFace_ default values
    // (solid external boundary faces project orthotropic K onto boundary n)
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
                        monolithicCHT::normalConductivity
                        (
                            kappaSolidVec_[c],
                            nf
                        );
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

    // Override fluid external patches with fluid patch kappaEff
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
                monolithicCHT::normalConductivity(kappaSolidVec_[o], nf);
            const scalar kn =
                monolithicCHT::normalConductivity(kappaSolidVec_[n], nf);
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
    tmp<scalarField> tIfaceKappa;
    if (fluidInterfacePatchID_ != -1)
    {
        tIfaceKappa = fTTM.kappaEff(fluidInterfacePatchID_);
    }
    if (fluidInterfacePatchID_ != -1 && !ifaceFaces_.empty())
    {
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
    }

    // Coupled (processor) solid-solid and solid-fluid faces
    if (Pstream::parRun())
    {
        const surfaceScalarField::Boundary& nonOrthDeltaBf =
            mesh.nonOrthDeltaCoeffs().boundaryField();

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

        if (fluidInterfacePatchID_ != -1 && !procIfaceFaces_.empty())
        {
            const scalarField& ifaceKappaF = tIfaceKappa();
            scalarField bndKappaFw(mesh.nFaces() - mesh.nInternalFaces(), 0);
            forAll(procIfaceFaces_, idx)
            {
                const ProcInterfaceFace& rec = procIfaceFaces_[idx];
                if (rec.ownerIsFluid)
                {
                    bndKappaFw[rec.bfi] =
                        max(ifaceKappaF[rec.fluidLocalFacei], scalar(1e-30));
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
                kappaFace_.boundaryFieldRef()[rec.patchi][rec.localFacei] =
                    Gf/dc;
            }
        }
    }

    forAll(shells_, si)
    {
        shells_[si].zeroDecoupledKappa(kappaFace_);
    }

    // 3. Mass flux phi_ [kg/s] and convective flux phiCp_ [W/K]
    phi_ = dimensionedScalar(phi_.dimensions(), 0);
    phiCp_ = dimensionedScalar(phiCp_.dimensions(), 0);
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
            const scalar sgn = fluidFaceFlipped_[ff] ? -1 : 1;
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
            const scalar sgn = fluidFaceFlipped_[startF + lf] ? -1 : 1;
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
    Sfluid_ = dimensionedScalar(Sfluid_.dimensions(), 0);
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
            fExtra += fRho.primitiveField()*(fU.primitiveField() & g.value());
        }
        scalarField& sFull = Sfluid_.primitiveFieldRef();
        forAll(fluidToFullCell_, fc)
        {
            sFull[fluidToFullCell_[fc]] = fExtra[fc];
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

    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fluidRegionName_);
    const thermophysicalTransportModel& fTTM =
        fluidMesh.lookupType<thermophysicalTransportModel>();
    tmp<scalarField> tIfaceKappa;
    if (fluidInterfacePatchID_ != -1)
    {
        tIfaceKappa = fTTM.kappaEff(fluidInterfacePatchID_);
    }

    // 1. Replace linear face T with side-specific interface Tw on local
    //    solid-fluid faces so solid cells never see fluid T in their gradient
    if (fluidInterfacePatchID_ != -1 && !ifaceFaces_.empty())
    {
        const scalarField& ifaceKappaF = tIfaceKappa();
        const bool useQr =
            radiationActive_ && (qrIface_.size() == ifaceKappaF.size());
        forAll(ifaceFaces_, idx)
        {
            const InterfaceFace& rec = ifaceFaces_[idx];
            const label fi = rec.fullFacei;
            const scalar Tf = Tfull[rec.fluidCelli];
            const scalar Ts = Tfull[rec.solidCelli];
            const scalar kfW =
                max(ifaceKappaF[rec.fluidLocalFacei], scalar(1e-30));
            const scalar ksN = max(rec.kappaSNormal, scalar(1e-30));
            const scalar qrf =
                useQr ? qrIface_[rec.fluidLocalFacei] : scalar(0);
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

    // 3. Correct processor-crossing solid-fluid faces
    if
    (
        Pstream::parRun()
     && fluidInterfacePatchID_ != -1
     && !procIfaceFaces_.empty()
    )
    {
        const scalarField& ifaceKappaF = tIfaceKappa();
        const bool useQr =
            radiationActive_ && (qrIface_.size() == ifaceKappaF.size());
        scalarField bndKappaFw(mesh.nFaces() - mesh.nInternalFaces(), 0);
        scalarField bndQr(mesh.nFaces() - mesh.nInternalFaces(), 0);
        forAll(procIfaceFaces_, idx)
        {
            const ProcInterfaceFace& rec = procIfaceFaces_[idx];
            if (rec.ownerIsFluid)
            {
                bndKappaFw[rec.bfi] = ifaceKappaF[rec.fluidLocalFacei];
                if (useQr)
                {
                    bndQr[rec.bfi] = qrIface_[rec.fluidLocalFacei];
                }
            }
        }
        syncTools::swapBoundaryFaceList(mesh, bndKappaFw);
        if (useQr)
        {
            syncTools::swapBoundaryFaceList(mesh, bndQr);
        }

        const surfaceScalarField::Boundary& wBf =
            mesh.weights().boundaryField();
        List<tmp<scalarField>> neiTByPatch(mesh.boundary().size());
        forAll(procIfaceFaces_, idx)
        {
            const ProcInterfaceFace& rec = procIfaceFaces_[idx];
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
                    rec.ownerIsFluid
                  ? ifaceKappaF[rec.fluidLocalFacei]
                  : bndKappaFw[rec.bfi],
                    scalar(1e-30)
                );
            const scalar ksN = max(rec.kappaSNormal, scalar(1e-30));
            const scalar qrf =
                useQr
              ? (rec.ownerIsFluid
                   ? qrIface_[rec.fluidLocalFacei]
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

            gInt[rec.ownerCelli] += ((TwOwn - TfLin)/V[rec.ownerCelli])*sfp;
        }
    }

    gradT.correctBoundaryConditions();
    return tGradT;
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

    if (fluidInterfacePatchID_ != -1)
    {
        const tmp<scalarField> tIfaceKappa =
            fTTM.kappaEff(fluidInterfacePatchID_);
        const scalarField& ifaceKappaF = tIfaceKappa();
        fvPatchScalarField& TwPatch =
            Tf.boundaryFieldRef()[fluidInterfacePatchID_];
        const bool useQr =
            radiationActive_ && (qrIface_.size() == ifaceKappaF.size());

        // Local internal solid-fluid faces
        forAll(ifaceFaces_, idx)
        {
            const InterfaceFace& rec = ifaceFaces_[idx];
            const scalar kfW = ifaceKappaF[rec.fluidLocalFacei];
            const scalar qrf =
                useQr ? qrIface_[rec.fluidLocalFacei] : scalar(0);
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
                const scalar qrf =
                    useQr ? qrIface_[rec.fluidLocalFacei] : scalar(0);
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


// ************************************************************************* //
