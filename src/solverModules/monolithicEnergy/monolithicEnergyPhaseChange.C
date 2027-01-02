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
#include "fvmDdt.H"
#include "fvmDiv.H"
#include "fvmLaplacian.H"
#include "fvmSup.H"
#include "zeroGradientFvPatchFields.H"
#include "syncTools.H"

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::solvers::monolithicEnergy::assemblePcmSources
(
    const scalarField& alphaOld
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
                monolithicCHT::pcmLinearizedSource
                (
                    zp.rho,
                    zp.L,
                    dt,
                    alphaOld[c],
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

    const scalarField& Vreg0 = mesh.V().primitiveField();
    const scalarField& magSfReg0 = mesh.magSf().primitiveField();
    const scalarField& Vfluid = fluidMesh.V().primitiveField();
    const scalarField& TInt = T_.primitiveField();
    const scalarField& kCell = kappaEff_.primitiveField();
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
    forAll(fv.ifaceFaces, idx)
    {
        const InterfaceFace& rec = fv.ifaceFaces[idx];
        const label fc = fullToFluidCell[rec.fluidCelli];
        if (fc < 0)
        {
            continue;
        }
        const scalar kf = kCell[rec.fluidCelli];
        const scalar Tf = TInt[rec.fluidCelli];
        const scalar Ts = TInt[rec.solidCelli];
        const scalar qPrev = condensation_.qCondIface[idx];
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
                qPrev
            );

        scalar mDot = 0;
        scalar qRaw = 0;
        scalar dqDTw = 0;
        monolithicCHT::wallCondensationFlux
        (
            rhoDeffInt[fc],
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
        if (fv.interfacePatchID != -1 && rec.fluidLocalFacei >= 0)
        {
            mDotField.boundaryFieldRef()
                [fv.interfacePatchID][rec.fluidLocalFacei] = mDot;
        }

        if (mDot > vSmall)
        {
            const scalar gm = rhoDeffInt[fc]/max(rec.deltaF, scalar(1e-12));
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
            const scalar linSlope = rel*dqDTw;
            const scalar qConst = qCur - linSlope*Tw;

            const scalar invVf = scalar(1)/max(Vreg0[rec.fluidCelli], vSmall);
            const scalar invVs = scalar(1)/max(Vreg0[rec.solidCelli], vSmall);
            condSuInt[rec.fluidCelli] += wf*qConst*A*invVf;
            condSuInt[rec.solidCelli] += ws*qConst*A*invVs;
            condSpInt[rec.fluidCelli] += wf*linSlope*A*invVf;
            condSpInt[rec.solidCelli] += ws*linSlope*A*invVs;
        }
    }

    // 2. Parallel processor-crossing solid-fluid interface faces
    if (Pstream::parRun() && !fv.procIfaceFaces.empty())
    {
        scalarField neiT(mesh.nFaces() - mesh.nInternalFaces(), 0);
        scalarField neiK(mesh.nFaces() - mesh.nInternalFaces(), 0);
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
                neiK[start + lf] = kCell[fcList[lf]];
            }
        }
        syncTools::swapBoundaryFaceList(mesh, neiT);
        syncTools::swapBoundaryFaceList(mesh, neiK);

        // Exchange Yv, p, and rhoDeff across processor interface faces
        scalarField bYv(mesh.nFaces() - mesh.nInternalFaces(), 0);
        scalarField bP
        (
            mesh.nFaces() - mesh.nInternalFaces(),
            condensation_.pRef
        );
        scalarField bRhoD(mesh.nFaces() - mesh.nInternalFaces(), 0);
        forAll(fv.procIfaceFaces, idx)
        {
            const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
            if (rec.ownerIsFluid)
            {
                const label fc = fullToFluidCell[rec.ownerCelli];
                if (fc >= 0)
                {
                    bYv[rec.bfi] = YvInt[fc];
                    bP[rec.bfi] = pInt[fc];
                    bRhoD[rec.bfi] = rhoDeffInt[fc];
                }
            }
        }
        syncTools::swapBoundaryFaceList(mesh, bYv);
        syncTools::swapBoundaryFaceList(mesh, bP);
        syncTools::swapBoundaryFaceList(mesh, bRhoD);

        forAll(fv.procIfaceFaces, idx)
        {
            const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
            const scalar A =
                mesh.magSf().boundaryField()[rec.patchi][rec.localFacei];
            const scalar Tf =
                rec.ownerIsFluid ? TInt[rec.ownerCelli] : neiT[rec.bfi];
            const scalar Ts =
                rec.ownerIsFluid ? neiT[rec.bfi] : TInt[rec.ownerCelli];
            const scalar kf =
                rec.ownerIsFluid ? kCell[rec.ownerCelli] : neiK[rec.bfi];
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
                    qPrev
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
                    yvVal = YvInt[fc];
                    pVal = pInt[fc];
                    rhoDVal = rhoDeffInt[fc];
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
                if (fv.interfacePatchID != -1 && rec.fluidLocalFacei >= 0)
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
                const scalar linSlope = rel*dqDTw;
                const scalar qConst = qCur - linSlope*Tw;
                const scalar invV =
                    scalar(1)/max(Vreg0[rec.ownerCelli], vSmall);
                condSuInt[rec.ownerCelli] += wOwn*qConst*A*invV;
                condSpInt[rec.ownerCelli] += wOwn*linSlope*A*invV;
            }
        }
    }

    // 3. Optional extra cooled exterior patches on fluidMesh (e.g. cold glass)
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

        if (TwP.size() != fvp.size())
        {
            continue;
        }
        forAll(fCells, lf)
        {
            const label fc = fCells[lf];
            const label fullC = fv.fluidToFullCell[fc];
            const scalar deltaF = scalar(1)/max(deltaInv[lf], vSmall);
            const scalar Tw = TwP[lf];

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
                const scalar qConst = qCur - linSlope*Tw;
                const scalar invV = scalar(1)/max(Vreg0[fullC], vSmall);
                condSuInt[fullC] += qConst*A*invV;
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

    // 5. Update Tdew and RH diagnostics on fluidMesh
    const volScalarField& fT = fThermo.T();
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

    reduce(totalMDot, sumOp<scalar>());
    reduce(totalQCond, sumOp<scalar>());
    if (totalMDot > vSmall)
    {
        Info<< typeName << ": condensation rate = "
            << totalMDot*scalar(3.6e6) << " g/h, latent heat = "
            << totalQCond << " W" << endl;
    }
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
    const volScalarField& fRho =
        fluidMesh.lookupObject<volScalarField>("rho");
    const tmp<volScalarField> tfMu = fThermo.mu();
    const volScalarField& fMu = tfMu();
    const volScalarField& fCp = fThermo.Cp();
    const tmp<volScalarField> tfKappa = fThermo.kappa();
    const volScalarField& fKappa = tfKappa();

    volScalarField& qBoilField = wallBoiling_.qBoilingPtr();
    qBoilField = dimensionedScalar(qBoilField.dimensions(), 0);

    const scalarField& TInt = T_.primitiveField();
    const scalarField& kCell = kappaEff_.primitiveField();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& deltaInv = mesh.deltaCoeffs().primitiveField();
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
    forAll(fv.ifaceFaces, idx)
    {
        const InterfaceFace& rec = fv.ifaceFaces[idx];
        const label fc = fullToFluidCell[rec.fluidCelli];
        if (fc < 0)
        {
            continue;
        }
        const scalar kf = kCell[rec.fluidCelli];
        const scalar hPrev = wallBoiling_.hBoilIface[idx];
        const scalar kfPrev = kf + hPrev*rec.deltaF;
        const scalar Tf = TInt[rec.fluidCelli];
        const scalar Ts = TInt[rec.solidCelli];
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
                scalar(0)
            );

        const scalar muL = fMu[fc];
        const scalar CpL = fCp[fc];
        const scalar rhoL = fRho[fc];
        const scalar kL = max(fKappa[fc], scalar(1e-12));
        const scalar PrL = muL*CpL/kL;

        scalar qNb = 0;
        scalar dqNb = 0;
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

        const scalar dTFluid = max(Tw - Tf, scalar(0.1));
        const scalar hTarget = min(qNb/dTFluid, hBoilCap);
        const scalar hCur = (scalar(1) - rel)*hPrev + rel*hTarget;
        wallBoiling_.hBoilIface[idx] = hCur;

        const scalar kfEff = kf + hCur*rec.deltaF;
        const scalar d = scalar(1)/max(deltaInv[rec.fullFacei], vSmall);
        kfInt[rec.fullFacei] =
            d*monolithicCHT::seriesConductance
            (
                rec.deltaF,
                kfEff,
                rec.deltaS,
                rec.kappaSNormal,
                rec.Rc
            );

        if (fv.interfacePatchID != -1 && rec.fluidLocalFacei >= 0)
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

    // 2. Parallel processor-crossing solid-fluid faces
    if (Pstream::parRun() && !fv.procIfaceFaces.empty())
    {
        const label nBnd = mesh.nFaces() - mesh.nInternalFaces();
        scalarField neiT(nBnd, 0);
        scalarField neiK(nBnd, 0);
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
                neiK[start + lf] = kCell[fcList[lf]];
            }
        }
        forAll(fv.procIfaceFaces, idx)
        {
            const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
            if (rec.ownerIsFluid)
            {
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
        syncTools::swapBoundaryFaceList(mesh, neiT);
        syncTools::swapBoundaryFaceList(mesh, neiK);
        syncTools::swapBoundaryFaceList(mesh, bMu);
        syncTools::swapBoundaryFaceList(mesh, bCp);
        syncTools::swapBoundaryFaceList(mesh, bRho);
        syncTools::swapBoundaryFaceList(mesh, bKL);

        forAll(fv.procIfaceFaces, idx)
        {
            const ProcInterfaceFace& rec = fv.procIfaceFaces[idx];
            const scalar Tf =
                rec.ownerIsFluid ? TInt[rec.ownerCelli] : neiT[rec.bfi];
            const scalar Ts =
                rec.ownerIsFluid ? neiT[rec.bfi] : TInt[rec.ownerCelli];
            const scalar kf =
                rec.ownerIsFluid ? kCell[rec.ownerCelli] : neiK[rec.bfi];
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
                    scalar(0)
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

            const scalar dTFluid = max(Tw - Tf, scalar(0.1));
            const scalar hTarget = min(qNb/dTFluid, hBoilCap);
            const scalar hCur = (scalar(1) - rel)*hPrev + rel*hTarget;
            wallBoiling_.hBoilProcIface[idx] = hCur;

            const scalar kfEff = kf + hCur*rec.deltaF;
            const scalar d =
                scalar(1)
               /max
                (
                    mesh.boundary()[rec.patchi].deltaCoeffs()[rec.localFacei],
                    vSmall
                );
            kappaFace_.boundaryFieldRef()[rec.patchi][rec.localFacei] =
                d*monolithicCHT::seriesConductance
                (
                    rec.deltaF,
                    kfEff,
                    rec.deltaS,
                    rec.kappaSNormal,
                    rec.Rc
                );

            if (rec.ownerIsFluid)
            {
                if (fv.interfacePatchID != -1 && rec.fluidLocalFacei >= 0)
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
