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

Namespace
    Foam::monolithicCHT

Description
    Point-wise interface math helpers for monolithic conjugate heat transfer,
    unit-tested by test/monolithicCHT:
      - isotropic and orthotropic diagonal-tensor normal conductivity kappa_n,
      - tangential anisotropic cross-diffusion vector t_K = K*n - kappa_n*n,
      - distance-weighted harmonic conductivity interpolation,
      - exact series interface conductance Gf with optional contact resistance,
      - interface wall temperature reconstruction,
      - high-contrast conductivity jump detection.

SourceFiles
    monolithicInterfaceMath.H (inline only)

\*---------------------------------------------------------------------------*/

#ifndef monolithicInterfaceMath_H
#define monolithicInterfaceMath_H

#include "vector.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace monolithicCHT
{

//- Normal component kappa_n = n . (K . n) [W/(m K)] for a diagonal
//  orthotropic conductivity vector K = (kx, ky, kz) and unit face normal n.
inline scalar normalConductivity
(
    const vector& K,
    const vector& n,
    const scalar kFloor = 1e-30
)
{
    const scalar kn = K.x()*sqr(n.x()) + K.y()*sqr(n.y()) + K.z()*sqr(n.z());
    return max(kn, kFloor);
}


//- Tangential anisotropic conductivity vector t_K = K*n - kappa_n*n [W/(m K)]
//  for a diagonal orthotropic K = (kx, ky, kz) and unit normal n.
//  Vanishes identically when K is isotropic or n is axis-aligned.
inline vector anisoTangentialVector
(
    const vector& K,
    const vector& n
)
{
    const scalar kn = K.x()*sqr(n.x()) + K.y()*sqr(n.y()) + K.z()*sqr(n.z());
    return vector
    (
        (K.x() - kn)*n.x(),
        (K.y() - kn)*n.y(),
        (K.z() - kn)*n.z()
    );
}


//- Distance-weighted harmonic mean of thermal conductivities [W/(m K)].
//  w is the OpenFOAM face interpolation weight (distance from neighbour to
//  face divided by total distance), so (1 - w) weights the owner resistance.
inline scalar harmonicConductivity
(
    const scalar w,
    const scalar kOwn,
    const scalar kNei,
    const scalar kFloor = 1e-30
)
{
    const scalar ko = max(kOwn, kFloor);
    const scalar kn = max(kNei, kFloor);
    const scalar denom = (scalar(1) - w)*ko + w*kn;
    return (ko*kn)/max(denom, kFloor);
}


//- Exact series thermal conductance Gf [W/(m^2 K)] across a material or
//  solid-fluid interface with normal-projected cell-to-face distances
//  deltaA, deltaB [m], normal conductivities kappaA, kappaB [W/(m K)], and
//  optional interfacial contact resistance Rc [m^2 K / W].
inline scalar seriesConductance
(
    const scalar deltaA,
    const scalar kappaA,
    const scalar deltaB,
    const scalar kappaB,
    const scalar Rc = 0,
    const scalar kFloor = 1e-30,
    const scalar dFloor = 1e-12
)
{
    const scalar da = max(deltaA, dFloor);
    const scalar db = max(deltaB, dFloor);
    const scalar ka = max(kappaA, kFloor);
    const scalar kb = max(kappaB, kFloor);
    const scalar rc = max(Rc, scalar(0));
    const scalar Rtot = da/ka + db/kb + rc;
    return scalar(1)/max(Rtot, scalar(1e-30));
}


//- Fluid-side interface wall temperature Tw [K] reconstructed from continuous
//  series heat flux q = Gf*(Ts - Tf) across the interface.
//  When Rc = 0, reduces identically to (Kf*Tf + Ks*Ts)/(Kf + Ks).
inline scalar interfaceWallTemperature
(
    const scalar Tf,
    const scalar Ts,
    const scalar deltaF,
    const scalar kappaF,
    const scalar Gf,
    const scalar kFloor = 1e-30,
    const scalar dFloor = 1e-12
)
{
    const scalar df = max(deltaF, dFloor);
    const scalar kf = max(kappaF, kFloor);
    const scalar qf = Gf*(Ts - Tf);
    return Tf + (df/kf)*qf;
}


//- Fraction of interfacial radiative heat flux qr [W/m^2] allocated to the
//  fluid-side cell: wF = gF / (gF + gSeff), with solid fraction wS = 1 - wF.
inline scalar radiativeFluidWeight
(
    const scalar deltaF,
    const scalar kappaF,
    const scalar deltaS,
    const scalar kappaS,
    const scalar Rc = 0,
    const scalar kFloor = 1e-30,
    const scalar dFloor = 1e-12
)
{
    const scalar df = max(deltaF, dFloor);
    const scalar ds = max(deltaS, dFloor);
    const scalar kf = max(kappaF, kFloor);
    const scalar ks = max(kappaS, kFloor);
    const scalar gF = kf/df;
    const scalar gSeff = scalar(1)/(ds/ks + max(Rc, scalar(0)));
    return gF/max(gF + gSeff, kFloor);
}


//- Fluid-side interface temperature Tw [K] with net radiative heat flux qr
//  [W/m^2] absorbed by the surface (OpenFOAM sign: qr > 0 heats surface,
//  qr < 0 cools surface by emission).
inline scalar interfaceWallTemperatureWithQr
(
    const scalar Tf,
    const scalar Ts,
    const scalar deltaF,
    const scalar kappaF,
    const scalar deltaS,
    const scalar kappaS,
    const scalar Rc,
    const scalar qr,
    const scalar kFloor = 1e-30,
    const scalar dFloor = 1e-12
)
{
    const scalar df = max(deltaF, dFloor);
    const scalar ds = max(deltaS, dFloor);
    const scalar kf = max(kappaF, kFloor);
    const scalar ks = max(kappaS, kFloor);
    const scalar gF = kf/df;
    const scalar gSeff = scalar(1)/(ds/ks + max(Rc, scalar(0)));
    return (gF*Tf + gSeff*Ts + qr)/max(gF + gSeff, kFloor);
}


//- Solid-side interface temperature TwS [K] with net radiative heat flux qr
//  [W/m^2] on the fluid-exposed surface (equals TwF when Rc = 0).
inline scalar solidSideWallTemperatureWithQr
(
    const scalar Tf,
    const scalar Ts,
    const scalar deltaF,
    const scalar kappaF,
    const scalar deltaS,
    const scalar kappaS,
    const scalar Rc,
    const scalar qr,
    const scalar kFloor = 1e-30,
    const scalar dFloor = 1e-12
)
{
    const scalar ds = max(deltaS, dFloor);
    const scalar ks = max(kappaS, kFloor);
    const scalar gSeff = scalar(1)/(ds/ks + max(Rc, scalar(0)));
    const scalar TwF =
        interfaceWallTemperatureWithQr
        (
            Tf,
            Ts,
            deltaF,
            kappaF,
            deltaS,
            kappaS,
            Rc,
            qr,
            kFloor,
            dFloor
        );
    const scalar qSolid = gSeff*(Ts - TwF);
    return Ts - (ds/ks)*qSolid;
}


//- True when the conductivity ratio across a solid-solid face exceeds
//  ratioThreshold and explicit non-orthogonal correction should be masked.
inline bool shouldMaskKappaJump
(
    const scalar kOwn,
    const scalar kNei,
    const scalar ratioThreshold,
    const scalar kFloor = 1e-30
)
{
    const scalar hi = max(kOwn, kNei);
    const scalar lo = max(min(kOwn, kNei), kFloor);
    return (hi/lo) >= ratioThreshold;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace monolithicCHT
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
