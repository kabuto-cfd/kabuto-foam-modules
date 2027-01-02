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
#include "thermophysicalTransportModel.H"
#include "physicoChemicalConstants.H"
#include "syncTools.H"

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::solvers::monolithicEnergy::initRadiation()
{
    if (radiationChecked_)
    {
        return;
    }
    radiationChecked_ = true;

    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fluidRegionName_);

    if (fluidMesh.foundObject<radiationModel>(radiationModel::typeName))
    {
        radiationActive_ = true;
    }
    else
    {
        typeIOobject<IOdictionary> radIO
        (
            "radiationProperties",
            runTime.constant(),
            fluidMesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        );

        if (radIO.headerOk())
        {
            const fluidThermo& fThermo =
                fluidMesh.lookupObject<fluidThermo>
                (
                    physicalProperties::typeName
                );
            radiationPtr_ = radiationModel::New(fThermo.T());
            radiationActive_ = true;
        }
    }

    if (!radiationActive_)
    {
        return;
    }

    Info<< typeName << ": radiation coupling active on fluid region '"
        << fluidRegionName_ << "' (qrName=" << qrName_
        << ", qrRelax=" << qrRelax_ << ")" << endl;
}


void Foam::solvers::monolithicEnergy::updateRadiation()
{
    initRadiation();
    if (!radiationActive_)
    {
        return;
    }

    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fluidRegionName_);

    if (fluidInterfacePatchID_ != -1 && qrIface_.empty())
    {
        // Initialise fluid T and interface Tw before the first radiation sweep
        syncFluidThermo();
        const polyPatch& ifacePatch =
            fluidMesh.poly().boundary()[fluidInterfacePatchID_];
        qrIface_.setSize(ifacePatch.size(), 0);
    }

    radiationModel& radModel =
        radiationPtr_.valid()
      ? radiationPtr_()
      : fluidMesh.lookupObjectRef<radiationModel>(radiationModel::typeName);

    radModel.correct();

    scalarField& suCells = radSu_.primitiveFieldRef();
    scalarField& spCells = radSp_.primitiveFieldRef();
    suCells = 0;
    spCells = 0;

    // 1. Participating-media volumetric absorption/emission in fluid cells:
    //    S_rad(T) = Ru - Rp*T^4 linearized around current T0
    const tmp<volScalarField> tRp = radModel.Rp();
    const tmp<volScalarField::Internal> tRu = radModel.Ru();
    const scalarField& Rp = tRp().primitiveField();
    const scalarField& Ru = tRu().primitiveField();
    const scalarField& Tfull = T_.primitiveField();

    forAll(fluidToFullCell_, fc)
    {
        const label c = fluidToFullCell_[fc];
        const scalar rp = Rp[fc];
        const scalar ru = Ru[fc];
        if (mag(rp) > vSmall || mag(ru) > vSmall)
        {
            const scalar T0 = max(Tfull[c], scalar(1));
            const scalar T03 = T0*T0*T0;
            suCells[c] += ru + scalar(3)*rp*T03*T0;
            spCells[c] -= scalar(4)*rp*T03;
        }
    }

    if (!fluidMesh.foundObject<volScalarField>(qrName_))
    {
        return;
    }

    const volScalarField& fQr =
        fluidMesh.lookupObject<volScalarField>(qrName_);

    // 2. Mirror outer fluid patch qr onto region0 qr_ so externalTemperature
    //    BCs with "qr qr;" on region0 see the radiative flux unmodified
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
        const fvPatchScalarField& srcP = fQr.boundaryField()[fpi];
        fvPatchScalarField& dstP = qr_.boundaryFieldRef()[fullPi];
        const label startF = fBm[fpi].start();
        const label startFull = fullBm[fullPi].start();
        forAll(srcP, lf)
        {
            const label fullFace = fluidToFullFace_[startF + lf];
            const label fullLf = fullFace - startFull;
            if (fullLf >= 0 && fullLf < dstP.size())
            {
                dstP[fullLf] = srcP[lf];
            }
        }
    }

    if (fluidInterfacePatchID_ == -1)
    {
        return;
    }

    // 3. Relaxed interfacial radiative heat flux qr on fluid_to_solid
    const scalarField& fQrIface =
        fQr.boundaryField()[fluidInterfacePatchID_];
    if (qrIface_.size() != fQrIface.size())
    {
        qrIface_ = fQrIface;
    }
    else
    {
        forAll(qrIface_, lf)
        {
            qrIface_[lf] =
                qrRelax_*fQrIface[lf] + (scalar(1) - qrRelax_)*qrIface_[lf];
        }
    }

    // 4. Inject interfacial qr into TEqn using exact harmonic weights:
    //    wF = gF/(gF + gSeff), wS = 1 - wF (exact global energy conservation)
    const thermophysicalTransportModel& fTTM =
        fluidMesh.lookupType<thermophysicalTransportModel>();
    const tmp<scalarField> tIfaceKappa = fTTM.kappaEff(fluidInterfacePatchID_);
    const scalarField& ifaceKappaF = tIfaceKappa();
    const scalarField& V = mesh.V().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalar sigmaSB = constant::physicoChemical::sigma.value();

    forAll(ifaceFaces_, idx)
    {
        const InterfaceFace& rec = ifaceFaces_[idx];
        const scalar qrf = qrIface_[rec.fluidLocalFacei];
        const scalar kfW = ifaceKappaF[rec.fluidLocalFacei];
        const scalar wF =
            monolithicCHT::radiativeFluidWeight
            (
                rec.deltaF,
                kfW,
                rec.deltaS,
                rec.kappaSNormal,
                rec.Rc
            );
        const scalar wS = scalar(1) - wF;
        const scalar Af = magSf[rec.fullFacei];
        const scalar Qrf = qrf*Af;

        suCells[rec.fluidCelli] += (wF*Qrf)/V[rec.fluidCelli];
        suCells[rec.solidCelli] += (wS*Qrf)/V[rec.solidCelli];

        // Zero-bias deferred diagonal damping: hRad = 4*eps*sigma*Tw^3
        if (radLinearizationEmissivity_ > 0)
        {
            const scalar Tw =
                max
                (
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
                    ),
                    scalar(1)
                );
            const scalar hRadA =
                scalar(4)*radLinearizationEmissivity_*sigmaSB
               *Tw*Tw*Tw*Af;
            const scalar dF = (wF*hRadA)/V[rec.fluidCelli];
            const scalar dS = (wS*hRadA)/V[rec.solidCelli];
            spCells[rec.fluidCelli] -= dF;
            suCells[rec.fluidCelli] += dF*Tfull[rec.fluidCelli];
            spCells[rec.solidCelli] -= dS;
            suCells[rec.solidCelli] += dS*Tfull[rec.solidCelli];
        }
    }

    // 4. Processor-crossing solid-fluid interface faces
    if (Pstream::parRun() && !procIfaceFaces_.empty())
    {
        scalarField bndQr(mesh.nFaces() - mesh.nInternalFaces(), 0);
        scalarField bndKappaFw(mesh.nFaces() - mesh.nInternalFaces(), 0);
        forAll(procIfaceFaces_, idx)
        {
            const ProcInterfaceFace& rec = procIfaceFaces_[idx];
            if (rec.ownerIsFluid)
            {
                bndQr[rec.bfi] = qrIface_[rec.fluidLocalFacei];
                bndKappaFw[rec.bfi] = ifaceKappaF[rec.fluidLocalFacei];
            }
        }
        syncTools::swapBoundaryFaceList(mesh, bndQr);
        syncTools::swapBoundaryFaceList(mesh, bndKappaFw);

        List<tmp<scalarField>> neiTByPatch(mesh.boundary().size());
        forAll(procIfaceFaces_, idx)
        {
            const ProcInterfaceFace& rec = procIfaceFaces_[idx];
            const scalar qrf =
                rec.ownerIsFluid
              ? qrIface_[rec.fluidLocalFacei]
              : bndQr[rec.bfi];
            const scalar kfW =
                rec.ownerIsFluid
              ? ifaceKappaF[rec.fluidLocalFacei]
              : bndKappaFw[rec.bfi];
            const scalar wF =
                monolithicCHT::radiativeFluidWeight
                (
                    rec.deltaF,
                    kfW,
                    rec.deltaS,
                    rec.kappaSNormal,
                    rec.Rc
                );
            const scalar wOwn = rec.ownerIsFluid ? wF : (scalar(1) - wF);
            const scalar Af =
                mesh.magSf().boundaryField()[rec.patchi][rec.localFacei];
            const scalar Qrf = qrf*Af;

            suCells[rec.ownerCelli] += (wOwn*Qrf)/V[rec.ownerCelli];

            if (radLinearizationEmissivity_ > 0)
            {
                if (!neiTByPatch[rec.patchi].valid())
                {
                    neiTByPatch[rec.patchi] =
                        T_.boundaryField()[rec.patchi].patchNeighbourField();
                }
                const scalar Town = Tfull[rec.ownerCelli];
                const scalar Tnei = neiTByPatch[rec.patchi]()[rec.localFacei];
                const scalar Tf = rec.ownerIsFluid ? Town : Tnei;
                const scalar Ts = rec.ownerIsFluid ? Tnei : Town;
                const scalar Tw =
                    max
                    (
                        monolithicCHT::interfaceWallTemperatureWithQr
                        (
                            Tf,
                            Ts,
                            rec.deltaF,
                            kfW,
                            rec.deltaS,
                            rec.kappaSNormal,
                            rec.Rc,
                            qrf
                        ),
                        scalar(1)
                    );
                const scalar hRadA =
                    scalar(4)*radLinearizationEmissivity_*sigmaSB
                   *Tw*Tw*Tw*Af;
                const scalar dOwn = (wOwn*hRadA)/V[rec.ownerCelli];
                spCells[rec.ownerCelli] -= dOwn;
                suCells[rec.ownerCelli] += dOwn*Town;
            }
        }
    }
}


// ************************************************************************* //
