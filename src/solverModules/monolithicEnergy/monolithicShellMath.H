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
    Pure inline scalar helpers for 0-thickness thin-shell thermal conduction
    (through-plane series conductance, in-plane surface-FV edge conductance,
    inner skin temperature reconstruction, and analytical 1D fin reference).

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
//  thin shell of thickness d and normal conductivity kappaNormal:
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


//- Thermal conductance [W/K] between a thin-shell mid-plane and an external
//  convective ambient with heat transfer coefficient h [W/(m^2 K)]:
//      G_ext = A / (1/h + d/(2*kappaNormal))   (0 when h <= 0)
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
    return Ta + (Tbase - Ta)*cosh(m*max(L - x, scalar(0)))/cosh(mL);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace monolithicCHT
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
