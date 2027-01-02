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
    forAll(fluidViews_, ri)
    {
        FluidRegionView& fv = fluidViews_[ri];
        if (fv.radiationChecked || !runTime.foundObject<fvMesh>(fv.name))
        {
            continue;
        }
        fv.radiationChecked = true;

        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);

        if (fluidMesh.foundObject<radiationModel>(radiationModel::typeName))
        {
            fv.radiationActive = true;
            Info<< typeName << ": using existing radiationModel on region '"
                << fv.name << "'." << endl;
            continue;
        }

        typeIOobject<IOdictionary> radPropIO
        (
            "radiationProperties",
            runTime.constant(),
            fluidMesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        );

        if (!radPropIO.headerOk())
        {
            fv.radiationActive = false;
            continue;
        }

        const IOdictionary radDict(radPropIO);
        const word radType
        (
            radDict.lookupOrDefault<word>("radiationModel", "none")
        );
        if (radType == "none")
        {
            fv.radiationActive = false;
            continue;
        }

        const fluidThermo& fThermo =
            fluidMesh.lookupObject<fluidThermo>(physicalProperties::typeName);

        fv.radiationPtr = radiationModel::New(fThermo.T());
        fv.radiationActive = true;

        Info<< typeName << ": coupled radiationModel '" << radType
            << "' on region '" << fv.name << "'." << endl;
    }
}


void Foam::solvers::monolithicEnergy::updateRadiation()
{
    initRadiation();

    scalarField& suCells = radSu_.primitiveFieldRef();
    scalarField& spCells = radSp_.primitiveFieldRef();
    suCells = 0;
    spCells = 0;

    bool anyActive = false;
    forAll(fluidViews_, ri)
    {
        if (fluidViews_[ri].radiationActive)
        {
            anyActive = true;
            break;
        }
    }
    if (!anyActive)
    {
        return;
    }

    const scalarField& Tfull = T_.primitiveField();
    const scalarField& V = mesh.V().primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const polyBoundaryMesh& fullBm = mesh.poly().boundary();
    const scalar sigmaSB = constant::physicoChemical::sigma.value();

    // Ensure initial fluid T and interface Tw are synced before first sweep
    bool needSync = false;
    forAll(fluidViews_, ri)
    {
        FluidRegionView& fv = fluidViews_[ri];
        if (fv.radiationActive && !fv.qrIfaceInitialised)
        {
            needSync = true;
            break;
        }
    }
    reduce(needSync, orOp<bool>());
    if (needSync)
    {
        syncFluidThermo();
    }

    const bool doRadLin =
        (radLinearizationEmissivity_ > 0) && mesh.schemes().steady();
    List<tmp<scalarField>> neiTByPatch(mesh.boundary().size());

    forAll(fluidViews_, ri)
    {
        FluidRegionView& fv = fluidViews_[ri];
        if (!fv.radiationActive)
        {
            continue;
        }

        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
        const bool firstPass = !fv.qrIfaceInitialised;
        fv.qrIfaceInitialised = true;

        radiationModel& radModel =
            fv.radiationPtr.valid()
          ? fv.radiationPtr()
          : fluidMesh.lookupObjectRef<radiationModel>
            (
                radiationModel::typeName
            );

        radModel.correct();

        // 1. Participating-media volumetric absorption/emission in fluid cells
        const tmp<volScalarField> tRp = radModel.Rp();
        const tmp<volScalarField::Internal> tRu = radModel.Ru();
        const scalarField& Rp = tRp().primitiveField();
        const scalarField& Ru = tRu().primitiveField();

        forAll(fv.fluidToFullCell, fc)
        {
            const label c = fv.fluidToFullCell[fc];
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

        const bool hasQrField =
            returnReduce
            (
                fluidMesh.foundObject<volScalarField>(qrName_),
                orOp<bool>()
            );
        if (!hasQrField || !fluidMesh.foundObject<volScalarField>(qrName_))
        {
            continue;
        }

        const volScalarField& fQr =
            fluidMesh.lookupObject<volScalarField>(qrName_);

        // 2. Mirror outer fluid patch qr onto region0 qr_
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
            const fvPatchScalarField& srcP = fQr.boundaryField()[fpi];
            fvPatchScalarField& dstP = qr_.boundaryFieldRef()[fullPi];
            const label startF = fBm[fpi].start();
            const label startFull = fullBm[fullPi].start();
            forAll(srcP, lf)
            {
                const label fullFace = fv.fluidToFullFace[startF + lf];
                const label fullLf = fullFace - startFull;
                if (fullLf >= 0 && fullLf < dstP.size())
                {
                    dstP[fullLf] = srcP[lf];
                }
            }
        }

        const bool hasLocalIface = (fv.interfacePatchID != -1);
        tmp<scalarField> tIfaceKappa;
        if (hasLocalIface)
        {
            // 3. Relaxed interfacial radiative heat flux qr on interface patch
            const scalarField& fQrIface =
                fQr.boundaryField()[fv.interfacePatchID];
            if (firstPass || fv.qrIface.size() != fQrIface.size())
            {
                fv.qrIface = fQrIface;
            }
            else
            {
                forAll(fv.qrIface, lf)
                {
                    fv.qrIface[lf] =
                        qrRelax_*fQrIface[lf]
                      + (scalar(1) - qrRelax_)*fv.qrIface[lf];
                }
            }

            // 4. Inject interfacial qr into TEqn using exact harmonic weights
            const thermophysicalTransportModel& fTTM =
                fluidMesh.lookupType<thermophysicalTransportModel>();
            tIfaceKappa = fTTM.kappaEff(fv.interfacePatchID);
            const scalarField& ifaceKappaF = tIfaceKappa();

            forAll(fv.ifaceFaces, idx)
            {
                const InterfaceFace& rec = fv.ifaceFaces[idx];
                const scalar qrf = fv.qrIface[rec.fluidLocalFacei];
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

                if (doRadLin)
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
        }

        const bool anyProcIface =
            Pstream::parRun()
         && returnReduce(!fv.procIfaceFaces.empty(), orOp<bool>());
        if (anyProcIface)
        {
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
                        bndQr[rec.bfi] = fv.qrIface[rec.fluidLocalFacei];
                    }
                }
            }
            syncTools::swapBoundaryFaceList(mesh, bndKappaFw);
            syncTools::swapBoundaryFaceList(mesh, bndQr);

            forAll(fv.procIfaceFaces, idx)
            {
                const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
                const scalar qrf =
                    (rec.ownerIsFluid && hasLocalIface)
                  ? fv.qrIface[rec.fluidLocalFacei]
                  : bndQr[rec.bfi];
                const scalar kfW =
                    (rec.ownerIsFluid && hasLocalIface)
                  ? tIfaceKappa()[rec.fluidLocalFacei]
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

                if (doRadLin)
                {
                    if (!neiTByPatch[rec.patchi].valid())
                    {
                        neiTByPatch[rec.patchi] =
                            T_.boundaryField()[rec.patchi]
                                .patchNeighbourField();
                    }
                    const scalar Town = Tfull[rec.ownerCelli];
                    const scalar Tnei =
                        neiTByPatch[rec.patchi]()[rec.localFacei];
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
}


// ************************************************************************* //
