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
#include "monolithicPhaseChangeMath.H"
#include "fluidThermo.H"
#include "thermophysicalTransportModel.H"
#include "fvmDdt.H"
#include "fvmDiv.H"
#include "fvmLaplacian.H"
#include "fvmSup.H"
#include "zeroGradientFvPatchFields.H"
#include "syncTools.H"

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::solvers::monolithicEnergy::assemblePcmSources
(
    const scalarField& alphaOld,
    const scalarField& alphaOldOld,
    const scalar c0,
    const scalar c1,
    const scalar c2
)
{
    scalarField& suCells = pcmSu_.primitiveFieldRef();
    scalarField& spCells = pcmSp_.primitiveFieldRef();
    suCells = 0;
    spCells = 0;

    if (pcmZones_.empty() || !alphaLPtr_.valid())
    {
        return;
    }

    const bool steady = mesh.schemes().steady();
    const scalar dt = runTime.deltaTValue();
    const scalarField& TInt = T_.primitiveField();
    const scalarField& alphaCur = alphaLPtr_->primitiveField();

    forAll(pcmZones_, zi)
    {
        const ZonePcm& zp = pcmZones_[zi];
        if (zp.zoneID == -1)
        {
            continue;
        }
        const labelList& cells = mesh.cellZones()[zp.zoneID];
        forAll(cells, ci)
        {
            const label c = cells[ci];
            const scalar a = min(max(alphaCur[c], scalar(0)), scalar(1));
            const scalar oneMinusA = scalar(1) - a;

            kappaSolid_[c] = oneMinusA*zp.kappaSolid + a*zp.kappaLiquid;
            rhoCSolid_[c] = zp.rho*(oneMinusA*zp.CvSolid + a*zp.CvLiquid);

            if (!steady && dt > vSmall)
            {
                scalar su = 0;
                scalar sp = 0;
                monolithicCHT::pcmLinearizedSourceBdf2
                (
                    zp.rho,
                    zp.L,
                    dt,
                    c0,
                    c1,
                    c2,
                    alphaOld[c],
                    alphaOldOld[c],
                    a,
                    TInt[c],
                    zp.Tsolidus,
                    zp.Tliquidus,
                    su,
                    sp
                );
                suCells[c] = su;
                spCells[c] = sp;
            }
        }
    }
}


Foam::scalar Foam::solvers::monolithicEnergy::updatePcmLiquidFraction()
{
    if (pcmZones_.empty() || !alphaLPtr_.valid())
    {
        return scalar(0);
    }

    const scalarField& TInt = T_.primitiveField();
    scalarField& alphaCur = alphaLPtr_->primitiveFieldRef();
    scalar maxDiff = 0;

    forAll(pcmZones_, zi)
    {
        const ZonePcm& zp = pcmZones_[zi];
        if (zp.zoneID == -1)
        {
            continue;
        }
        const labelList& cells = mesh.cellZones()[zp.zoneID];
        forAll(cells, ci)
        {
            const label c = cells[ci];
            const scalar oldA = alphaCur[c];
            const scalar newA =
                monolithicCHT::pcmUpdateAlpha
                (
                    oldA,
                    TInt[c],
                    zp.Tsolidus,
                    zp.Tliquidus,
                    zp.relax
                );
            alphaCur[c] = newA;
            maxDiff = max(maxDiff, mag(newA - oldA));
        }
    }

    alphaLPtr_->correctBoundaryConditions();
    reduce(maxDiff, maxOp<scalar>());
    return maxDiff;
}


void Foam::solvers::monolithicEnergy::initPhaseChangeModels()
{
    if (condensation_.active && !condensation_.initialised)
    {
        condensation_.fluidIdx = -1;
        forAll(fluidViews_, ri)
        {
            if (fluidViews_[ri].name == condensation_.fluidRegionName)
            {
                condensation_.fluidIdx = ri;
                break;
            }
        }
        if (condensation_.fluidIdx == -1)
        {
            FatalIOErrorInFunction(solidProperties_)
                << "condensation::fluidRegion '"
                << condensation_.fluidRegionName
                << "' not found in fluidRegions " << fluidRegionNames_
                << exit(FatalIOError);
        }

        const FluidRegionView& fv = fluidViews_[condensation_.fluidIdx];
        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);

        word yvInstance(runTime.name());
        bool foundYv =
            typeIOobject<volScalarField>
            (
                "Yv",
                yvInstance,
                fluidMesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            ).headerOk();
        if (!foundYv)
        {
            const word startInst(runTime.timeName(runTime.startTime().value()));
            if
            (
                typeIOobject<volScalarField>
                (
                    "Yv",
                    startInst,
                    fluidMesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                ).headerOk()
            )
            {
                yvInstance = startInst;
                foundYv = true;
            }
        }
        if (foundYv)
        {
            condensation_.YvPtr.reset
            (
                new volScalarField
                (
                    IOobject
                    (
                        "Yv",
                        yvInstance,
                        fluidMesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    fluidMesh
                )
            );
        }
        else
        {
            condensation_.YvPtr.reset
            (
                new volScalarField
                (
                    IOobject
                    (
                        "Yv",
                        runTime.name(),
                        fluidMesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    fluidMesh,
                    dimensionedScalar(dimless, condensation_.YvInlet),
                    zeroGradientFvPatchScalarField::typeName
                )
            );
        }
        condensation_.TdewPtr.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "Tdew",
                    runTime.name(),
                    fluidMesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                fluidMesh,
                dimensionedScalar(dimTemperature, 273.15)
            )
        );
        condensation_.RHPtr.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "RH",
                    runTime.name(),
                    fluidMesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                fluidMesh,
                dimensionedScalar(dimless, 0)
            )
        );
        condensation_.mDotCondPtr.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "mDotCond",
                    runTime.name(),
                    fluidMesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                fluidMesh,
                dimensionedScalar(dimMass/(dimArea*dimTime), 0)
            )
        );

        condensation_.qCondIface.setSize(fv.ifaceFaces.size(), 0);
        condensation_.qCondProcIface.setSize(fv.procIfaceFaces.size(), 0);
        condensation_.qCondExtraPatch.setSize
        (
            condensation_.extraPatches.size()
        );
        forAll(condensation_.extraPatches, epi)
        {
            const label fpi =
                fluidMesh.boundary().findIndex
                (
                    condensation_.extraPatches[epi]
                );
            if (fpi != -1)
            {
                condensation_.qCondExtraPatch[epi].setSize
                (
                    fluidMesh.boundary()[fpi].size(),
                    0
                );
            }
        }
        condensation_.initialised = true;

        Info<< typeName << ": wall condensation active on region '"
            << fv.name << "' (Sc=" << condensation_.Sc
            << ", hfg=" << condensation_.hfg << " J/kg)." << endl;
    }

    if (wallBoiling_.active && !wallBoiling_.initialised)
    {
        wallBoiling_.fluidIdx = -1;
        forAll(fluidViews_, ri)
        {
            if (fluidViews_[ri].name == wallBoiling_.fluidRegionName)
            {
                wallBoiling_.fluidIdx = ri;
                break;
            }
        }
        if (wallBoiling_.fluidIdx == -1)
        {
            FatalIOErrorInFunction(solidProperties_)
                << "wallBoiling::fluidRegion '"
                << wallBoiling_.fluidRegionName
                << "' not found in fluidRegions " << fluidRegionNames_
                << exit(FatalIOError);
        }

        const FluidRegionView& fv = fluidViews_[wallBoiling_.fluidIdx];
        const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);

        wallBoiling_.qBoilingPtr.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "qBoiling",
                    runTime.name(),
                    fluidMesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                fluidMesh,
                dimensionedScalar(dimPower/dimArea, 0)
            )
        );
        wallBoiling_.hBoilIface.setSize(fv.ifaceFaces.size(), 0);
        wallBoiling_.hBoilProcIface.setSize(fv.procIfaceFaces.size(), 0);
        wallBoiling_.initialised = true;

        Info<< typeName << ": wall subcooled nucleate boiling active on '"
            << fv.name << "' (Tsat=" << wallBoiling_.Tsat
            << " K, Csf=" << wallBoiling_.Csf
            << ", qCHF=" << wallBoiling_.qCHF << " W/m2)." << endl;
    }
}


void Foam::solvers::monolithicEnergy::updateCondensation()
{
    condSu_ = dimensionedScalar(condSu_.dimensions(), 0);
    condSp_ = dimensionedScalar(condSp_.dimensions(), 0);

    if (!condensation_.active)
    {
        return;
    }
    initPhaseChangeModels();

    const FluidRegionView& fv = fluidViews_[condensation_.fluidIdx];
    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
    const fluidThermo& fThermo =
        fluidMesh.lookupObject<fluidThermo>(physicalProperties::typeName);
    const volScalarField& fRho =
        fluidMesh.lookupObject<volScalarField>("rho");
    const surfaceScalarField& fPhi =
        fluidMesh.lookupObject<surfaceScalarField>("phi");
    const volScalarField& fP =
        fluidMesh.lookupObject<volScalarField>("p");
    const tmp<volScalarField> tfMu = fThermo.mu();
    const volScalarField& fMu = tfMu();

    volScalarField rhoDeff
    (
        IOobject
        (
            "rhoDeffYv",
            runTime.name(),
            fluidMesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fMu/condensation_.Sc
    );
    if (fluidMesh.foundObject<volScalarField>("nut"))
    {
        const volScalarField& fNut =
            fluidMesh.lookupObject<volScalarField>("nut");
        rhoDeff += fRho*fNut/condensation_.Sct;
    }

    volScalarField& Yv = condensation_.YvPtr();
    volScalarField& mDotField = condensation_.mDotCondPtr();
    mDotField = dimensionedScalar(mDotField.dimensions(), 0);

    volScalarField YvSu
    (
        IOobject
        (
            "YvSu",
            runTime.name(),
            fluidMesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fluidMesh,
        dimensionedScalar(dimMass/(dimVolume*dimTime), 0)
    );
    volScalarField YvSp
    (
        IOobject
        (
            "YvSp",
            runTime.name(),
            fluidMesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fluidMesh,
        dimensionedScalar(dimMass/(dimVolume*dimTime), 0)
    );

    const thermophysicalTransportModel& fTTM =
        fluidMesh.lookupType<thermophysicalTransportModel>();
    const volScalarField& fCp = fThermo.Cp();
    const tmp<volScalarField> tfKappa = fThermo.kappa();
    const volScalarField& fKappa = tfKappa();
    const bool hasLocalIface = (fv.interfacePatchID != -1);
    tmp<scalarField> tIfaceKappa;
    bool useQr = false;
    if (hasLocalIface)
    {
        tIfaceKappa = fTTM.kappaEff(fv.interfacePatchID);
        useQr =
            fv.radiationActive
         && (fv.qrIface.size() == tIfaceKappa().size());
    }

    const scalarField& Vreg0 = mesh.V().primitiveField();
    const scalarField& magSfReg0 = mesh.magSf().primitiveField();
    const scalarField& Vfluid = fluidMesh.V().primitiveField();
    const scalarField& TInt = T_.primitiveField();
    const scalarField& rhoDeffInt = rhoDeff.primitiveField();
    const scalarField& YvInt = Yv.primitiveField();
    const scalarField& pInt = fP.primitiveField();

    scalarField& condSuInt = condSu_.primitiveFieldRef();
    scalarField& condSpInt = condSp_.primitiveFieldRef();
    scalarField& YvSuInt = YvSu.primitiveFieldRef();
    scalarField& YvSpInt = YvSp.primitiveFieldRef();

    labelList fullToFluidCell(mesh.nCells(), -1);
    forAll(fv.fluidToFullCell, fc)
    {
        fullToFluidCell[fv.fluidToFullCell[fc]] = fc;
    }

    const scalar rel = condensation_.relax;
    scalar totalMDot = 0;
    scalar totalQCond = 0;

    // 1. Local internal solid-fluid interface faces
    if (hasLocalIface)
    {
        const scalarField& ifaceKappaF = tIfaceKappa();
        forAll(fv.ifaceFaces, idx)
        {
            const InterfaceFace& rec = fv.ifaceFaces[idx];
            const label fc = fullToFluidCell[rec.fluidCelli];
            if (fc < 0)
            {
                continue;
            }
            const scalar kf =
                max(ifaceKappaF[rec.fluidLocalFacei], scalar(1e-30));
            const scalar alphaTurbW =
                max
                (
                    (kf - fKappa[fc])/max(fCp[fc], scalar(1)),
                    scalar(0)
                );
            const scalar rhoDeffW =
                fMu[fc]/condensation_.Sc
              + alphaTurbW*(scalar(0.85)/condensation_.Sct);

            const scalar Tf = TInt[rec.fluidCelli];
            const scalar Ts = TInt[rec.solidCelli];
            const scalar qPrev = condensation_.qCondIface[idx];
            const scalar qrf =
                useQr ? fv.qrIface[rec.fluidLocalFacei] : scalar(0);
            const scalar Tw =
                monolithicCHT::interfaceWallTemperatureWithQr
                (
                    Tf,
                    Ts,
                    rec.deltaF,
                    kf,
                    rec.deltaS,
                    rec.kappaSNormal,
                    rec.Rc,
                    qPrev + qrf
                );

            scalar mDot = 0;
            scalar qRaw = 0;
            scalar dqDTw = 0;
            monolithicCHT::wallCondensationFlux
            (
                rhoDeffW,
                rec.deltaF,
                YvInt[fc],
                Tw,
                pInt[fc],
                condensation_.hfg,
                mDot,
                qRaw,
                dqDTw
            );

            const scalar qCur = (scalar(1) - rel)*qPrev + rel*qRaw;
            condensation_.qCondIface[idx] = qCur;

            const scalar A = magSfReg0[rec.fullFacei];
            if (rec.fluidLocalFacei >= 0)
            {
                mDotField.boundaryFieldRef()
                    [fv.interfacePatchID][rec.fluidLocalFacei] = mDot;
            }

            if (mDot > vSmall)
            {
                const scalar gm = rhoDeffW/max(rec.deltaF, scalar(1e-12));
                const scalar ySat =
                    monolithicCHT::vapourSatMassFraction(Tw, pInt[fc]);
                const scalar gAV = gm*A/max(Vfluid[fc], vSmall);
                YvSpInt[fc] -= gAV;
                YvSuInt[fc] += gAV*ySat;
                totalMDot += mDot*A;
                totalQCond += qCur*A;
            }

            if (qCur > vSmall || dqDTw < -vSmall)
            {
                const scalar wf =
                    monolithicCHT::radiativeFluidWeight
                    (
                        rec.deltaF,
                        kf,
                        rec.deltaS,
                        rec.kappaSNormal,
                        rec.Rc
                    );
                const scalar ws = scalar(1) - wf;
                // Linearize around each cell's own T so Su + Sp*T == w*qCur
                // identically at convergence (exact energy conservation).
                const scalar linF = wf*rel*dqDTw;
                const scalar linS = ws*rel*dqDTw;

                const scalar invVf =
                    scalar(1)/max(Vreg0[rec.fluidCelli], vSmall);
                const scalar invVs =
                    scalar(1)/max(Vreg0[rec.solidCelli], vSmall);
                condSuInt[rec.fluidCelli] += wf*(qCur - linF*Tf)*A*invVf;
                condSuInt[rec.solidCelli] += ws*(qCur - linS*Ts)*A*invVs;
                condSpInt[rec.fluidCelli] += wf*linF*A*invVf;
                condSpInt[rec.solidCelli] += ws*linS*A*invVs;
            }
        }
    }

    // 2. Parallel processor-crossing solid-fluid interface faces
    const bool anyProcIface =
        Pstream::parRun()
     && returnReduce(!fv.procIfaceFaces.empty(), orOp<bool>());
    if (anyProcIface)
    {
        const bool anyUseQr = returnReduce(useQr, orOp<bool>());
        const label nBnd = mesh.nFaces() - mesh.nInternalFaces();
        scalarField neiT(nBnd, 0);
        scalarField bKfW(nBnd, 0);
        scalarField bQr(nBnd, 0);
        scalarField bYv(nBnd, 0);
        scalarField bP(nBnd, condensation_.pRef);
        scalarField bRhoD(nBnd, 0);

        forAll(mesh.boundary(), pi)
        {
            const fvPatch& fvp = mesh.boundary()[pi];
            if (!fvp.coupled())
            {
                continue;
            }
            const label start = fvp.start() - mesh.nInternalFaces();
            const labelUList& fcList = fvp.faceCells();
            forAll(fcList, lf)
            {
                neiT[start + lf] = TInt[fcList[lf]];
            }
        }
        if (hasLocalIface)
        {
            const scalarField& ifaceKappaF = tIfaceKappa();
            forAll(fv.procIfaceFaces, idx)
            {
                const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
                if (rec.ownerIsFluid)
                {
                    const scalar kf =
                        max(ifaceKappaF[rec.fluidLocalFacei], scalar(1e-30));
                    bKfW[rec.bfi] = kf;
                    if (useQr)
                    {
                        bQr[rec.bfi] = fv.qrIface[rec.fluidLocalFacei];
                    }
                    const label fc = fullToFluidCell[rec.ownerCelli];
                    if (fc >= 0)
                    {
                        const scalar alphaTurbW =
                            max
                            (
                                (kf - fKappa[fc])/max(fCp[fc], scalar(1)),
                                scalar(0)
                            );
                        bYv[rec.bfi] = YvInt[fc];
                        bP[rec.bfi] = pInt[fc];
                        bRhoD[rec.bfi] =
                            fMu[fc]/condensation_.Sc
                          + alphaTurbW*(scalar(0.85)/condensation_.Sct);
                    }
                }
            }
        }
        syncTools::swapBoundaryFaceList(mesh, neiT);
        syncTools::swapBoundaryFaceList(mesh, bKfW);
        if (anyUseQr)
        {
            syncTools::swapBoundaryFaceList(mesh, bQr);
        }
        syncTools::swapBoundaryFaceList(mesh, bYv);
        syncTools::swapBoundaryFaceList(mesh, bP);
        syncTools::swapBoundaryFaceList(mesh, bRhoD);

        forAll(fv.procIfaceFaces, idx)
        {
            const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
            const scalar A =
                mesh.magSf().boundaryField()[rec.patchi][rec.localFacei];
            const scalar Town = TInt[rec.ownerCelli];
            const scalar Tf = rec.ownerIsFluid ? Town : neiT[rec.bfi];
            const scalar Ts = rec.ownerIsFluid ? neiT[rec.bfi] : Town;
            const scalar kf =
                max
                (
                    (rec.ownerIsFluid && hasLocalIface)
                  ? tIfaceKappa()[rec.fluidLocalFacei]
                  : bKfW[rec.bfi],
                    scalar(1e-30)
                );
            const scalar qrf =
                anyUseQr
              ? ((rec.ownerIsFluid && useQr)
                   ? fv.qrIface[rec.fluidLocalFacei]
                   : bQr[rec.bfi])
              : scalar(0);
            const scalar qPrev = condensation_.qCondProcIface[idx];
            const scalar Tw =
                monolithicCHT::interfaceWallTemperatureWithQr
                (
                    Tf,
                    Ts,
                    rec.deltaF,
                    kf,
                    rec.deltaS,
                    rec.kappaSNormal,
                    rec.Rc,
                    qPrev + qrf
                );

            scalar yvVal = 0;
            scalar pVal = condensation_.pRef;
            scalar rhoDVal = 0;
            label fc = -1;
            if (rec.ownerIsFluid)
            {
                fc = fullToFluidCell[rec.ownerCelli];
                if (fc >= 0)
                {
                    const scalar alphaTurbW =
                        max
                        (
                            (kf - fKappa[fc])/max(fCp[fc], scalar(1)),
                            scalar(0)
                        );
                    yvVal = YvInt[fc];
                    pVal = pInt[fc];
                    rhoDVal =
                        fMu[fc]/condensation_.Sc
                      + alphaTurbW*(scalar(0.85)/condensation_.Sct);
                }
            }
            else
            {
                yvVal = bYv[rec.bfi];
                pVal = bP[rec.bfi];
                rhoDVal = bRhoD[rec.bfi];
            }

            scalar mDot = 0;
            scalar qRaw = 0;
            scalar dqDTw = 0;
            monolithicCHT::wallCondensationFlux
            (
                rhoDVal,
                rec.deltaF,
                yvVal,
                Tw,
                pVal,
                condensation_.hfg,
                mDot,
                qRaw,
                dqDTw
            );

            const scalar qCur = (scalar(1) - rel)*qPrev + rel*qRaw;
            condensation_.qCondProcIface[idx] = qCur;

            if (rec.ownerIsFluid && fc >= 0)
            {
                if (hasLocalIface && rec.fluidLocalFacei >= 0)
                {
                    mDotField.boundaryFieldRef()
                        [fv.interfacePatchID][rec.fluidLocalFacei] = mDot;
                }
                if (mDot > vSmall)
                {
                    const scalar gm = rhoDVal/max(rec.deltaF, scalar(1e-12));
                    const scalar ySat =
                        monolithicCHT::vapourSatMassFraction(Tw, pVal);
                    const scalar gAV = gm*A/max(Vfluid[fc], vSmall);
                    YvSpInt[fc] -= gAV;
                    YvSuInt[fc] += gAV*ySat;
                    totalMDot += mDot*A;
                    totalQCond += qCur*A;
                }
            }

            if (qCur > vSmall || dqDTw < -vSmall)
            {
                const scalar wf =
                    monolithicCHT::radiativeFluidWeight
                    (
                        rec.deltaF,
                        kf,
                        rec.deltaS,
                        rec.kappaSNormal,
                        rec.Rc
                    );
                const scalar ws = scalar(1) - wf;
                const scalar wOwn = rec.ownerIsFluid ? wf : ws;
                const scalar linOwn = wOwn*rel*dqDTw;
                const scalar invV =
                    scalar(1)/max(Vreg0[rec.ownerCelli], vSmall);
                condSuInt[rec.ownerCelli] += wOwn*(qCur - linOwn*Town)*A*invV;
                condSpInt[rec.ownerCelli] += wOwn*linOwn*A*invV;
            }
        }
    }

    // 3. Optional extra cooled exterior patches on fluidMesh (e.g. cold glass)
    const polyBoundaryMesh& fBm = fluidMesh.poly().boundary();
    const polyBoundaryMesh& fullBm = mesh.poly().boundary();
    forAll(condensation_.extraPatches, epi)
    {
        const word& pName = condensation_.extraPatches[epi];
        const label fpi = fluidMesh.boundary().findIndex(pName);
        const label rpi = mesh.boundary().findIndex(pName);
        if (fpi == -1 || rpi == -1)
        {
            continue;
        }
        const fvPatch& fvp = fluidMesh.boundary()[fpi];
        const labelUList& fCells = fvp.faceCells();
        const scalarField& magSfP = fluidMesh.magSf().boundaryField()[fpi];
        const scalarField& deltaInv = fvp.deltaCoeffs();
        const scalarField& TwP = T_.boundaryField()[rpi];
        scalarField& qPrevP = condensation_.qCondExtraPatch[epi];
        const label startF = fBm[fpi].start();
        const label startFull = fullBm[rpi].start();

        forAll(fCells, lf)
        {
            const label fullFace = fv.fluidToFullFace[startF + lf];
            const label fullLf = fullFace - startFull;
            if (fullLf < 0 || fullLf >= TwP.size())
            {
                continue;
            }
            const label fc = fCells[lf];
            const label fullC = fv.fluidToFullCell[fc];
            const scalar deltaF = scalar(1)/max(deltaInv[lf], vSmall);
            const scalar Tw = TwP[fullLf];

            scalar mDot = 0;
            scalar qRaw = 0;
            scalar dqDTw = 0;
            monolithicCHT::wallCondensationFlux
            (
                rhoDeffInt[fc],
                deltaF,
                YvInt[fc],
                Tw,
                pInt[fc],
                condensation_.hfg,
                mDot,
                qRaw,
                dqDTw
            );

            const scalar qCur = (scalar(1) - rel)*qPrevP[lf] + rel*qRaw;
            qPrevP[lf] = qCur;
            mDotField.boundaryFieldRef()[fpi][lf] = mDot;

            const scalar A = magSfP[lf];
            if (mDot > vSmall)
            {
                const scalar gm = rhoDeffInt[fc]/max(deltaF, scalar(1e-12));
                const scalar ySat =
                    monolithicCHT::vapourSatMassFraction(Tw, pInt[fc]);
                const scalar gAV = gm*A/max(Vfluid[fc], vSmall);
                YvSpInt[fc] -= gAV;
                YvSuInt[fc] += gAV*ySat;
                totalMDot += mDot*A;
                totalQCond += qCur*A;
            }
            if (qCur > vSmall || dqDTw < -vSmall)
            {
                const scalar linSlope = rel*dqDTw;
                const scalar Tcell = TInt[fullC];
                const scalar invV = scalar(1)/max(Vreg0[fullC], vSmall);
                condSuInt[fullC] += (qCur - linSlope*Tcell)*A*invV;
                condSpInt[fullC] += linSlope*A*invV;
            }
        }
    }

    // 4. Solve water-vapour transport equation on fluidMesh
    bool hasYvAnchor = !fluidMesh.schemes().steady();
    if (!hasYvAnchor)
    {
        forAll(Yv.boundaryField(), pi)
        {
            if (Yv.boundaryField()[pi].fixesValue())
            {
                hasYvAnchor = true;
                break;
            }
        }
        reduce(hasYvAnchor, orOp<bool>());
    }
    if (!hasYvAnchor && gSum(mag(YvSpInt)) > vSmall)
    {
        hasYvAnchor = true;
    }

    if (hasYvAnchor)
    {
        fvScalarMatrix YvEqn
        (
            fvm::ddt(fRho, Yv)
          + fvm::div(fPhi, Yv, "div(phi,h)")
          - fvm::laplacian(rhoDeff, Yv)
         ==
            YvSu
          + fvm::Sp(YvSp, Yv)
        );
        YvEqn.relax();

        if (fluidMesh.solution().solversDict().found("Yv"))
        {
            YvEqn.solve();
        }
        else
        {
            dictionary yvSolDict;
            yvSolDict.add("solver", word("PBiCGStab"));
            yvSolDict.add("preconditioner", word("DILU"));
            yvSolDict.add("tolerance", scalar(1e-9));
            yvSolDict.add("relTol", scalar(0.01));
            YvEqn.solve(yvSolDict);
        }
    }

    scalarField& YvNew = Yv.primitiveFieldRef();
    forAll(YvNew, fc)
    {
        YvNew[fc] = min(max(YvNew[fc], scalar(0)), scalar(1));
    }
    Yv.correctBoundaryConditions();

    reduce(totalMDot, sumOp<scalar>());
    reduce(totalQCond, sumOp<scalar>());
    condensation_.lastTotalQCond = totalQCond;
    if (totalMDot > vSmall)
    {
        Info<< typeName << ": condensation rate = "
            << totalMDot*scalar(3.6e6) << " g/h, latent heat = "
            << totalQCond << " W" << endl;
    }
}


void Foam::solvers::monolithicEnergy::updateCondensationDiagnostics()
{
    if (!condensation_.active || !condensation_.initialised)
    {
        return;
    }
    const FluidRegionView& fv = fluidViews_[condensation_.fluidIdx];
    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
    const fluidThermo& fThermo =
        fluidMesh.lookupObject<fluidThermo>(physicalProperties::typeName);
    const volScalarField& fT = fThermo.T();
    const scalarField& pInt = fThermo.p().primitiveField();
    const scalarField& YvNew = condensation_.YvPtr->primitiveField();

    scalarField& tDewInt = condensation_.TdewPtr->primitiveFieldRef();
    scalarField& rhInt = condensation_.RHPtr->primitiveFieldRef();
    forAll(YvNew, fc)
    {
        tDewInt[fc] = monolithicCHT::dewPointTemperature(YvNew[fc], pInt[fc]);
        rhInt[fc] =
            monolithicCHT::relativeHumidity(YvNew[fc], fT[fc], pInt[fc]);
    }
    condensation_.TdewPtr->correctBoundaryConditions();
    condensation_.RHPtr->correctBoundaryConditions();
}


void Foam::solvers::monolithicEnergy::updateWallBoiling()
{
    if (!wallBoiling_.active)
    {
        return;
    }
    initPhaseChangeModels();

    const FluidRegionView& fv = fluidViews_[wallBoiling_.fluidIdx];
    const fvMesh& fluidMesh = runTime.lookupObject<fvMesh>(fv.name);
    const fluidThermo& fThermo =
        fluidMesh.lookupObject<fluidThermo>(physicalProperties::typeName);
    const thermophysicalTransportModel& fTTM =
        fluidMesh.lookupType<thermophysicalTransportModel>();
    const volScalarField& fRho =
        fluidMesh.lookupObject<volScalarField>("rho");
    const tmp<volScalarField> tfMu = fThermo.mu();
    const volScalarField& fMu = tfMu();
    const volScalarField& fCp = fThermo.Cp();
    const tmp<volScalarField> tfKappa = fThermo.kappa();
    const volScalarField& fKappa = tfKappa();

    volScalarField& qBoilField = wallBoiling_.qBoilingPtr();
    qBoilField = dimensionedScalar(qBoilField.dimensions(), 0);

    const bool hasLocalIface = (fv.interfacePatchID != -1);
    tmp<scalarField> tIfaceKappa;
    bool useQr = false;
    if (hasLocalIface)
    {
        tIfaceKappa = fTTM.kappaEff(fv.interfacePatchID);
        useQr =
            fv.radiationActive
         && (fv.qrIface.size() == tIfaceKappa().size());
    }

    const scalarField& TInt = T_.primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& nonOrthDelta =
        mesh.nonOrthDeltaCoeffs().primitiveField();
    const surfaceScalarField::Boundary& nonOrthDeltaBf =
        mesh.nonOrthDeltaCoeffs().boundaryField();
    scalarField& kfInt = kappaFace_.primitiveFieldRef();

    labelList fullToFluidCell(mesh.nCells(), -1);
    forAll(fv.fluidToFullCell, fc)
    {
        fullToFluidCell[fv.fluidToFullCell[fc]] = fc;
    }

    const scalar rel = wallBoiling_.relax;
    const scalar hBoilCap = scalar(1e6);
    scalar totalQBoil = 0;
    scalar maxQBoil = 0;
    scalar maxSuperheat = 0;

    // 1. Local internal solid-fluid faces
    if (hasLocalIface)
    {
        const scalarField& ifaceKappaF = tIfaceKappa();
        forAll(fv.ifaceFaces, idx)
        {
            const InterfaceFace& rec = fv.ifaceFaces[idx];
            if (kfInt[rec.fullFacei] <= vSmall)
            {
                // Preserve shell-decoupled faces
                continue;
            }
            const label fc = fullToFluidCell[rec.fluidCelli];
            if (fc < 0)
            {
                continue;
            }
            const scalar kf =
                max(ifaceKappaF[rec.fluidLocalFacei], scalar(1e-30));
            const scalar hPrev = wallBoiling_.hBoilIface[idx];
            const scalar kfPrev = kf + hPrev*rec.deltaF;
            const scalar Tf = TInt[rec.fluidCelli];
            const scalar Ts = TInt[rec.solidCelli];
            const scalar qrf =
                useQr ? fv.qrIface[rec.fluidLocalFacei] : scalar(0);
            const scalar Tw =
                monolithicCHT::interfaceWallTemperatureWithQr
                (
                    Tf,
                    Ts,
                    rec.deltaF,
                    kfPrev,
                    rec.deltaS,
                    rec.kappaSNormal,
                    rec.Rc,
                    qrf
                );

            const scalar muL = fMu[fc];
            const scalar CpL = fCp[fc];
            const scalar rhoL = fRho[fc];
            const scalar kL = max(fKappa[fc], scalar(1e-12));
            const scalar PrL = muL*CpL/kL;

            scalar qNb = 0;
            scalar dqNb = 0;
            if (Tw > wallBoiling_.Tsat && Tw > Tf)
            {
                monolithicCHT::rohsenowBoilingFlux
                (
                    Tw,
                    wallBoiling_.Tsat,
                    muL,
                    wallBoiling_.hfg,
                    rhoL,
                    wallBoiling_.rhoV,
                    wallBoiling_.sigma,
                    CpL,
                    PrL,
                    wallBoiling_.Csf,
                    wallBoiling_.nExp,
                    wallBoiling_.gMag,
                    wallBoiling_.suppression,
                    wallBoiling_.qCHF,
                    qNb,
                    dqNb
                );
            }

            const scalar dTFluid = max(Tw - Tf, scalar(0.1));
            const scalar hTarget = min(qNb/dTFluid, hBoilCap);
            const scalar hCur = (scalar(1) - rel)*hPrev + rel*hTarget;
            wallBoiling_.hBoilIface[idx] = hCur;

            // Leave non-boiling faces untouched (exact parity with boiling off)
            if (hCur > vSmall || hPrev > vSmall)
            {
                const scalar kfEff = kf + hCur*rec.deltaF;
                const scalar Gf =
                    monolithicCHT::seriesConductance
                    (
                        rec.deltaF,
                        kfEff,
                        rec.deltaS,
                        rec.kappaSNormal,
                        rec.Rc
                    );
                kfInt[rec.fullFacei] =
                    Gf/max(nonOrthDelta[rec.fullFacei], vSmall);
            }

            if (rec.fluidLocalFacei >= 0)
            {
                qBoilField.boundaryFieldRef()
                    [fv.interfacePatchID][rec.fluidLocalFacei] = qNb;
            }
            if (qNb > vSmall)
            {
                totalQBoil += qNb*magSf[rec.fullFacei];
                maxQBoil = max(maxQBoil, qNb);
                maxSuperheat = max(maxSuperheat, Tw - wallBoiling_.Tsat);
            }
        }
    }

    // 2. Parallel processor-crossing solid-fluid faces
    const bool anyProcIface =
        Pstream::parRun()
     && returnReduce(!fv.procIfaceFaces.empty(), orOp<bool>());
    if (anyProcIface)
    {
        const bool anyUseQr = returnReduce(useQr, orOp<bool>());
        const label nBnd = mesh.nFaces() - mesh.nInternalFaces();
        scalarField neiT(nBnd, 0);
        scalarField bKfW(nBnd, 0);
        scalarField bQr(nBnd, 0);
        scalarField bMu(nBnd, 0);
        scalarField bCp(nBnd, 0);
        scalarField bRho(nBnd, 0);
        scalarField bKL(nBnd, 1);

        forAll(mesh.boundary(), pi)
        {
            const fvPatch& fvp = mesh.boundary()[pi];
            if (!fvp.coupled())
            {
                continue;
            }
            const label start = fvp.start() - mesh.nInternalFaces();
            const labelUList& fcList = fvp.faceCells();
            forAll(fcList, lf)
            {
                neiT[start + lf] = TInt[fcList[lf]];
            }
        }
        if (hasLocalIface)
        {
            const scalarField& ifaceKappaF = tIfaceKappa();
            forAll(fv.procIfaceFaces, idx)
            {
                const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
                if (rec.ownerIsFluid)
                {
                    bKfW[rec.bfi] =
                        max(ifaceKappaF[rec.fluidLocalFacei], scalar(1e-30));
                    if (useQr)
                    {
                        bQr[rec.bfi] = fv.qrIface[rec.fluidLocalFacei];
                    }
                    const label fc = fullToFluidCell[rec.ownerCelli];
                    if (fc >= 0)
                    {
                        bMu[rec.bfi] = fMu[fc];
                        bCp[rec.bfi] = fCp[fc];
                        bRho[rec.bfi] = fRho[fc];
                        bKL[rec.bfi] = max(fKappa[fc], scalar(1e-12));
                    }
                }
            }
        }
        syncTools::swapBoundaryFaceList(mesh, neiT);
        syncTools::swapBoundaryFaceList(mesh, bKfW);
        if (anyUseQr)
        {
            syncTools::swapBoundaryFaceList(mesh, bQr);
        }
        syncTools::swapBoundaryFaceList(mesh, bMu);
        syncTools::swapBoundaryFaceList(mesh, bCp);
        syncTools::swapBoundaryFaceList(mesh, bRho);
        syncTools::swapBoundaryFaceList(mesh, bKL);

        forAll(fv.procIfaceFaces, idx)
        {
            const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
            scalar& kfBnd =
                kappaFace_.boundaryFieldRef()[rec.patchi][rec.localFacei];
            if (kfBnd <= vSmall)
            {
                continue;
            }
            const scalar Tf =
                rec.ownerIsFluid ? TInt[rec.ownerCelli] : neiT[rec.bfi];
            const scalar Ts =
                rec.ownerIsFluid ? neiT[rec.bfi] : TInt[rec.ownerCelli];
            const scalar kf =
                max
                (
                    (rec.ownerIsFluid && hasLocalIface)
                  ? tIfaceKappa()[rec.fluidLocalFacei]
                  : bKfW[rec.bfi],
                    scalar(1e-30)
                );
            const scalar qrf =
                anyUseQr
              ? ((rec.ownerIsFluid && useQr)
                   ? fv.qrIface[rec.fluidLocalFacei]
                   : bQr[rec.bfi])
              : scalar(0);
            const scalar hPrev = wallBoiling_.hBoilProcIface[idx];
            const scalar kfPrev = kf + hPrev*rec.deltaF;
            const scalar Tw =
                monolithicCHT::interfaceWallTemperatureWithQr
                (
                    Tf,
                    Ts,
                    rec.deltaF,
                    kfPrev,
                    rec.deltaS,
                    rec.kappaSNormal,
                    rec.Rc,
                    qrf
                );

            scalar muL = bMu[rec.bfi];
            scalar CpL = bCp[rec.bfi];
            scalar rhoL = bRho[rec.bfi];
            scalar kL = bKL[rec.bfi];
            if (rec.ownerIsFluid)
            {
                const label fc = fullToFluidCell[rec.ownerCelli];
                if (fc >= 0)
                {
                    muL = fMu[fc];
                    CpL = fCp[fc];
                    rhoL = fRho[fc];
                    kL = max(fKappa[fc], scalar(1e-12));
                }
            }
            const scalar PrL = muL*CpL/max(kL, scalar(1e-12));

            scalar qNb = 0;
            scalar dqNb = 0;
            if (Tw > wallBoiling_.Tsat && Tw > Tf)
            {
                monolithicCHT::rohsenowBoilingFlux
                (
                    Tw,
                    wallBoiling_.Tsat,
                    muL,
                    wallBoiling_.hfg,
                    rhoL,
                    wallBoiling_.rhoV,
                    wallBoiling_.sigma,
                    CpL,
                    PrL,
                    wallBoiling_.Csf,
                    wallBoiling_.nExp,
                    wallBoiling_.gMag,
                    wallBoiling_.suppression,
                    wallBoiling_.qCHF,
                    qNb,
                    dqNb
                );
            }

            const scalar dTFluid = max(Tw - Tf, scalar(0.1));
            const scalar hTarget = min(qNb/dTFluid, hBoilCap);
            const scalar hCur = (scalar(1) - rel)*hPrev + rel*hTarget;
            wallBoiling_.hBoilProcIface[idx] = hCur;

            if (hCur > vSmall || hPrev > vSmall)
            {
                const scalar kfEff = kf + hCur*rec.deltaF;
                const scalar Gf =
                    monolithicCHT::seriesConductance
                    (
                        rec.deltaF,
                        kfEff,
                        rec.deltaS,
                        rec.kappaSNormal,
                        rec.Rc
                    );
                const scalar dc =
                    max(nonOrthDeltaBf[rec.patchi][rec.localFacei], vSmall);
                kfBnd = Gf/dc;
            }

            if (rec.ownerIsFluid)
            {
                if (hasLocalIface && rec.fluidLocalFacei >= 0)
                {
                    qBoilField.boundaryFieldRef()
                        [fv.interfacePatchID][rec.fluidLocalFacei] = qNb;
                }
                if (qNb > vSmall)
                {
                    const scalar A =
                        mesh.magSf().boundaryField()
                            [rec.patchi][rec.localFacei];
                    totalQBoil += qNb*A;
                    maxQBoil = max(maxQBoil, qNb);
                    maxSuperheat = max(maxSuperheat, Tw - wallBoiling_.Tsat);
                }
            }
        }
    }

    reduce(totalQBoil, sumOp<scalar>());
    reduce(maxQBoil, maxOp<scalar>());
    reduce(maxSuperheat, maxOp<scalar>());
    if (totalQBoil > vSmall)
    {
        Info<< typeName << ": wall boiling Q = " << totalQBoil
            << " W, max q = " << maxQBoil
            << " W/m2, max superheat = " << maxSuperheat << " K" << endl;
    }
}


// ************************************************************************* //
