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

Description
    Pure inline scalar helpers for single- and multi-layer 0-thickness
    thin-shell thermal conduction (through-plane series conductance,
    interlayer conductance, outer boundary conditions including external
    radiation, in-plane surface-FV edge conductance, inner/outer skin
    temperature reconstruction, and analytical 1D fin reference).

\*---------------------------------------------------------------------------*/

#ifndef monolithicShellMath_H
#define monolithicShellMath_H

#include "scalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace monolithicCHT
{

//- Thermal conductance [W/K] between a 3D cell centre and the mid-plane of a
//  thin shell layer of thickness d and normal conductivity kappaNormal:
//      G = A / (deltaCell/kappaCell + Rc + d/(2*kappaNormal))
inline scalar shellSideConductance
(
    const scalar area,
    const scalar deltaCell,
    const scalar kappaCell,
    const scalar thickness,
    const scalar kappaNormal,
    const scalar Rc
)
{
    const scalar dC = max(deltaCell, scalar(1e-12));
    const scalar kC = max(kappaCell, scalar(1e-30));
    const scalar dS = max(thickness, scalar(0));
    const scalar kN = max(kappaNormal, scalar(1e-30));
    const scalar rTot = dC/kC + max(Rc, scalar(0)) + scalar(0.5)*dS/kN;
    return max(area, scalar(0))/max(rTot, scalar(1e-30));
}


//- Through-plane thermal conductance [W/K] between two adjacent shell layers:
//      G = A / (dA/(2*kNormA) + Rc + dB/(2*kNormB))
inline scalar shellInterlayerConductance
(
    const scalar area,
    const scalar dA,
    const scalar kNormA,
    const scalar dB,
    const scalar kNormB,
    const scalar Rc
)
{
    const scalar rA =
        scalar(0.5)*max(dA, scalar(0))/max(kNormA, scalar(1e-30));
    const scalar rB =
        scalar(0.5)*max(dB, scalar(0))/max(kNormB, scalar(1e-30));
    const scalar rTot = rA + max(Rc, scalar(0)) + rB;
    return max(area, scalar(0))/max(rTot, scalar(1e-30));
}


//- Thermal conductance [W/K] between the outermost shell layer mid-plane and
//  a prescribed fixed outer surface temperature:
//      G = A / (dOuter/(2*kNormOuter))
inline scalar shellFixedTempConductance
(
    const scalar area,
    const scalar dOuter,
    const scalar kNormOuter
)
{
    const scalar rHalf =
        scalar(0.5)*max(dOuter, scalar(0))/max(kNormOuter, scalar(1e-30));
    return max(area, scalar(0))/max(rHalf, scalar(1e-30));
}


//- Thermal conductance [W/K] between a thin-shell outer layer mid-plane and
//  an external convective/radiative environment with total HTC hTot:
//      G_ext = A / (1/hTot + d/(2*kappaNormal))   (0 when hTot <= 0)
inline scalar shellExteriorConductance
(
    const scalar area,
    const scalar hExt,
    const scalar thickness,
    const scalar kappaNormal
)
{
    if (hExt <= 0)
    {
        return 0;
    }
    const scalar dS = max(thickness, scalar(0));
    const scalar kN = max(kappaNormal, scalar(1e-30));
    const scalar rTot = scalar(1)/hExt + scalar(0.5)*dS/kN;
    return max(area, scalar(0))/max(rTot, scalar(1e-30));
}


//- Exact secant radiative heat transfer coefficient [W/(m^2 K)]:
//      hRad = emissivity * sigmaSB * (Tout^2 + Trad^2) * (Tout + Trad)
//  so hRad*(Tout - Trad) == emissivity*sigmaSB*(Tout^4 - Trad^4) identically.
inline scalar shellRadiativeHtc
(
    const scalar emissivity,
    const scalar sigmaSB,
    const scalar Tout,
    const scalar Trad
)
{
    if (emissivity <= 0)
    {
        return 0;
    }
    const scalar to = max(Tout, scalar(1));
    const scalar tr = max(Trad, scalar(1));
    return emissivity*sigmaSB*(to*to + tr*tr)*(to + tr);
}


//- Outer skin temperature [K] of the outermost shell layer under combined
//  external convection (hConv, Ta) and radiation (hRad, Trad)
inline scalar shellOuterWallTemperature
(
    const scalar Tshell,
    const scalar dOuter,
    const scalar kNormOuter,
    const scalar hConv,
    const scalar Ta,
    const scalar hRad,
    const scalar Trad
)
{
    const scalar hC = max(hConv, scalar(0));
    const scalar hR = max(hRad, scalar(0));
    const scalar rHalf =
        scalar(0.5)*max(dOuter, scalar(0))/max(kNormOuter, scalar(1e-30));
    if (rHalf <= scalar(1e-30))
    {
        return Tshell;
    }
    const scalar gHalf = scalar(1)/rHalf;
    return (gHalf*Tshell + hC*Ta + hR*Trad)/max(gHalf + hC + hR, scalar(1e-30));
}


//- Half-edge in-plane thermal conductance [W/K] from a shell face centre to a
//  shared edge of length edgeLength at perpendicular surface distance dist:
//      g = kappaParallel * thickness * edgeLength / dist
inline scalar shellHalfEdgeConductance
(
    const scalar thickness,
    const scalar kappaParallel,
    const scalar edgeLength,
    const scalar distToEdge
)
{
    const scalar d = max(thickness, scalar(0));
    const scalar k = max(kappaParallel, scalar(0));
    const scalar L = max(edgeLength, scalar(0));
    const scalar dist = max(distToEdge, scalar(1e-12));
    return k*d*L/dist;
}


//- Series in-plane thermal conductance [W/K] across a shared edge between
//  two shell faces with half-edge conductances gA and gB
inline scalar shellEdgeConductance
(
    const scalar gA,
    const scalar gB
)
{
    const scalar denom = gA + gB;
    if (denom <= scalar(1e-30))
    {
        return 0;
    }
    return gA*gB/denom;
}


//- Exact skin temperature [K] on the 3D-cell side of a thin shell
inline scalar shellInnerWallTemperature
(
    const scalar Tcell,
    const scalar Tshell,
    const scalar deltaCell,
    const scalar kappaCell,
    const scalar thickness,
    const scalar kappaNormal,
    const scalar Rc
)
{
    const scalar dC = max(deltaCell, scalar(1e-12));
    const scalar kC = max(kappaCell, scalar(1e-30));
    const scalar gCell = kC/dC;
    const scalar rShellHalf =
        max(Rc, scalar(0))
      + scalar(0.5)*max(thickness, scalar(0))/max(kappaNormal, scalar(1e-30));
    if (rShellHalf <= scalar(1e-30))
    {
        return Tshell;
    }
    const scalar gHalf = scalar(1)/rShellHalf;
    return (gCell*Tcell + gHalf*Tshell)/max(gCell + gHalf, scalar(1e-30));
}


//- Analytical 1D steady fin temperature profile (insulated tip at x = L):
//      T(x) = Ta + (Tbase - Ta) * cosh(m*(L - x)) / cosh(m*L),
//  where m = sqrt(hEff / (kappa * thickness)).
inline scalar analyticalFinTemperature
(
    const scalar x,
    const scalar L,
    const scalar Tbase,
    const scalar Ta,
    const scalar hEff,
    const scalar kappa,
    const scalar thickness
)
{
    const scalar kd = max(kappa*thickness, scalar(1e-30));
    const scalar m = sqrt(max(hEff, scalar(0))/kd);
    const scalar mL = m*max(L, scalar(0));
    if (mL <= scalar(1e-12))
    {
        return Tbase;
    }
    const scalar mx = m*max(x, scalar(0));
    const scalar mLmx = m*max(L - x, scalar(0));
    const scalar ratio =
        Foam::exp(-mx)
       *(scalar(1) + Foam::exp(-scalar(2)*mLmx))
       /(scalar(1) + Foam::exp(-scalar(2)*mL));
    return Ta + (Tbase - Ta)*ratio;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace monolithicCHT
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
