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

    You should have received a copy of the GNU General Public License
    along with it.  If not, see <http://www.gnu.org/licenses/>.

Description
    Pure, OpenFOAM-version-independent point-wise math helpers (Layer 1) for
    monolithic conjugate heat transfer interface conductance, wall temperature
    reconstruction, harmonic conductivity interpolation, and high-contrast
    interface detection. Unit-tested by test/monolithicCHT.

\*---------------------------------------------------------------------------*/

#ifndef monolithicInterfaceMath_H
#define monolithicInterfaceMath_H

#include <algorithm>
#include <cmath>

namespace Foam
{
namespace monolithicCHT
{

//- Distance-weighted harmonic mean of thermal conductivities [W/(m K)].
//  w is the OpenFOAM face interpolation weight (distance from neighbour to face
//  divided by total distance), so (1 - w) weights the owner resistance.
inline double harmonicConductivity
(
    const double w,
    const double kOwn,
    const double kNei,
    const double kFloor = 1e-30
)
{
    const double ko = std::max(kOwn, kFloor);
    const double kn = std::max(kNei, kFloor);
    const double denom = (1.0 - w)*ko + w*kn;
    return (ko*kn)/std::max(denom, kFloor);
}


//- Exact series thermal conductance Gf [W/(m^2 K)] across a solid-fluid
//  interface with normal-projected cell-to-face distances deltaF, deltaS [m],
//  effective fluid wall conductivity kappaF [W/(m K)], solid conductivity
//  kappaS [W/(m K)], and optional contact resistance Rc [m^2 K / W].
inline double seriesConductance
(
    const double deltaF,
    const double kappaF,
    const double deltaS,
    const double kappaS,
    const double Rc = 0.0,
    const double kFloor = 1e-30,
    const double dFloor = 1e-12
)
{
    const double df = std::max(deltaF, dFloor);
    const double ds = std::max(deltaS, dFloor);
    const double kf = std::max(kappaF, kFloor);
    const double ks = std::max(kappaS, kFloor);
    const double rc = std::max(Rc, 0.0);
    const double Rtot = df/kf + ds/ks + rc;
    return 1.0/std::max(Rtot, 1e-30);
}


//- Fluid-side interface wall temperature Tw [K] reconstructed from continuous
//  series heat flux q = Gf*(Ts - Tf) across the interface.
//  When Rc = 0, reduces identically to (Kf*Tf + Ks*Ts)/(Kf + Ks).
inline double interfaceWallTemperature
(
    const double Tf,
    const double Ts,
    const double deltaF,
    const double kappaF,
    const double Gf,
    const double kFloor = 1e-30,
    const double dFloor = 1e-12
)
{
    const double df = std::max(deltaF, dFloor);
    const double kf = std::max(kappaF, kFloor);
    const double qf = Gf*(Ts - Tf);
    return Tf + (df/kf)*qf;
}


//- True when the conductivity ratio across a solid-solid face exceeds
//  threshold and explicit non-orthogonal correction should be masked.
inline bool shouldMaskKappaJump
(
    const double kOwn,
    const double kNei,
    const double ratioThreshold,
    const double kFloor = 1e-30
)
{
    const double hi = std::max(kOwn, kNei);
    const double lo = std::max(std::min(kOwn, kNei), kFloor);
    return (hi/lo) >= ratioThreshold;
}

} // End namespace monolithicCHT
} // End namespace Foam

#endif
