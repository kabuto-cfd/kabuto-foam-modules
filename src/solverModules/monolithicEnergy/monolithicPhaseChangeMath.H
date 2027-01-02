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
    Pure mathematical helpers for Level 1 and Level 2 phase-change models in
    solvers::monolithicEnergy:
      - Level 1: Solid PCM melting/solidification via Voller-Swaminathan
                 enthalpy-conserving latent heat linearization.
      - Level 2A: Wall condensation & dew-point thermodynamics (Tetens /
                  Magnus-August-Roche vapour pressure, dew point, RH,
                  diffusive condensation mass & latent heat flux).
      - Level 2B: Wall subcooled nucleate boiling enhancement (Rohsenow
                  correlation with CHF cap and implicit tangent derivative).

\*---------------------------------------------------------------------------*/

#ifndef monolithicPhaseChangeMath_H
#define monolithicPhaseChangeMath_H

#include "scalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace monolithicCHT
{

// -------------------------------------------------------------------------
// Level 1: Solid PCM (Voller-Swaminathan enthalpy-conserving formulation)
// -------------------------------------------------------------------------

//- Equilibrium liquid fraction alphaL(T) in [0, 1] over [Tsolidus, Tliquidus]
inline scalar pcmLiquidFraction
(
    const scalar T,
    const scalar Tsolidus,
    const scalar Tliquidus
)
{
    const scalar dT = max(Tliquidus - Tsolidus, scalar(1e-6));
    return min(max((T - Tsolidus)/dT, scalar(0)), scalar(1));
}


//- Inverse curve Tf(alphaL) = Tsolidus + alphaL*(Tliquidus - Tsolidus)
inline scalar pcmInverseTemp
(
    const scalar alphaL,
    const scalar Tsolidus,
    const scalar Tliquidus
)
{
    return Tsolidus + alphaL*max(Tliquidus - Tsolidus, scalar(1e-6));
}


//- Effective slope d(alphaL)/dT active inside mushy range or partial melt
inline scalar pcmSlope
(
    const scalar T,
    const scalar alphaL,
    const scalar Tsolidus,
    const scalar Tliquidus
)
{
    const scalar dT = max(Tliquidus - Tsolidus, scalar(1e-6));
    const bool inMushy =
        (alphaL > scalar(1e-9) && alphaL < scalar(1) - scalar(1e-9))
     || (T >= Tsolidus && T <= Tliquidus);
    return inMushy ? scalar(1)/dT : scalar(0);
}


//- Voller-Swaminathan linearized latent heat RHS terms (Su + Sp*T) for TEqn
//  with general 1st/2nd-order time coefficients (c0, c1, c2):
//      Euler:    c0 = 1, c1 = 1, c2 = 0
//      BDF2:     r = dt/dtOld, c0 = (1+2r)/(1+r), c1 = 1+r, c2 = -r*r/(1+r)
//  At convergence:
//      pcmSu + pcmSp*T = -(rho*L/dt)*(c0*alphaCur - c1*alphaOld - c2*alphaOO)
inline void pcmLinearizedSourceBdf2
(
    const scalar rho,
    const scalar L,
    const scalar dt,
    const scalar c0,
    const scalar c1,
    const scalar c2,
    const scalar alphaOld,
    const scalar alphaOldOld,
    const scalar alphaCur,
    const scalar Tcur,
    const scalar Tsolidus,
    const scalar Tliquidus,
    scalar& Su,
    scalar& Sp
)
{
    const scalar rhoLdt = rho*L/max(dt, scalar(1e-30));
    const scalar s = pcmSlope(Tcur, alphaCur, Tsolidus, Tliquidus);
    const scalar Tf = pcmInverseTemp(alphaCur, Tsolidus, Tliquidus);
    Sp = -rhoLdt*c0*s;
    Su = -rhoLdt*(c0*alphaCur - c1*alphaOld - c2*alphaOldOld - c0*s*Tf);
}


//- Voller-Swaminathan linearized latent heat RHS terms (Euler overload)
inline void pcmLinearizedSource
(
    const scalar rho,
    const scalar L,
    const scalar dt,
    const scalar alphaOld,
    const scalar alphaCur,
    const scalar Tcur,
    const scalar Tsolidus,
    const scalar Tliquidus,
    scalar& Su,
    scalar& Sp
)
{
    pcmLinearizedSourceBdf2
    (
        rho,
        L,
        dt,
        scalar(1),
        scalar(1),
        scalar(0),
        alphaOld,
        alphaOld,
        alphaCur,
        Tcur,
        Tsolidus,
        Tliquidus,
        Su,
        Sp
    );
}


//- Damped Voller-Swaminathan liquid fraction update from solved temperature
inline scalar pcmUpdateAlpha
(
    const scalar alphaCur,
    const scalar Tnew,
    const scalar Tsolidus,
    const scalar Tliquidus,
    const scalar relax
)
{
    const scalar dT = max(Tliquidus - Tsolidus, scalar(1e-6));
    if (alphaCur <= scalar(1e-9) && Tnew > Tsolidus)
    {
        return scalar(0.5)*pcmLiquidFraction(Tnew, Tsolidus, Tliquidus);
    }
    if (alphaCur >= scalar(1) - scalar(1e-9) && Tnew < Tliquidus)
    {
        return
            scalar(1)
          - scalar(0.5)
           *(scalar(1) - pcmLiquidFraction(Tnew, Tsolidus, Tliquidus));
    }
    const scalar Tf = pcmInverseTemp(alphaCur, Tsolidus, Tliquidus);
    const scalar raw = alphaCur + relax*(Tnew - Tf)/dT;
    return min(max(raw, scalar(0)), scalar(1));
}


// -------------------------------------------------------------------------
// Level 2A: Moist-air thermodynamics & diffusive wall condensation
// -------------------------------------------------------------------------

//- Water vapour saturation pressure [Pa] via Magnus-August-Roche formula
inline scalar waterSatPressure(const scalar T)
{
    const scalar Tc = min(max(T - scalar(273.15), scalar(-50)), scalar(100));
    return scalar(610.94)*Foam::exp(scalar(17.625)*Tc/(Tc + scalar(243.04)));
}


//- Analytical derivative d(pSat)/dT [Pa/K] (0 outside clamped Magnus range)
inline scalar waterSatPressureDeriv(const scalar T)
{
    const scalar rawTc = T - scalar(273.15);
    if (rawTc <= scalar(-50) || rawTc >= scalar(100))
    {
        return scalar(0);
    }
    const scalar pSat = waterSatPressure(T);
    const scalar denom = rawTc + scalar(243.04);
    return pSat*scalar(17.625)*scalar(243.04)/(denom*denom);
}


//- Saturation water-vapour mass fraction YvSat(T, p) in dry-air mixture
inline scalar vapourSatMassFraction(const scalar T, const scalar p)
{
    const scalar Mv = scalar(18.01528);
    const scalar Ma = scalar(28.9647);
    const scalar pTot = max(p, scalar(100));
    const scalar pSat = min(waterSatPressure(T), scalar(0.99)*pTot);
    const scalar num = Mv*pSat;
    return num/(num + Ma*(pTot - pSat));
}


//- Analytical derivative d(YvSat)/dT [1/K]
inline scalar vapourSatMassFractionDeriv(const scalar T, const scalar p)
{
    const scalar Mv = scalar(18.01528);
    const scalar Ma = scalar(28.9647);
    const scalar pTot = max(p, scalar(100));
    const scalar pSat = waterSatPressure(T);
    if (pSat >= scalar(0.99)*pTot)
    {
        return scalar(0);
    }
    const scalar dpSat = waterSatPressureDeriv(T);
    const scalar denom = Mv*pSat + Ma*(pTot - pSat);
    return Mv*Ma*pTot*dpSat/(denom*denom);
}


//- Water vapour partial pressure [Pa] from mass fraction Yv and total p [Pa]
inline scalar vapourPartialPressure(const scalar Yv, const scalar p)
{
    const scalar Mv = scalar(18.01528);
    const scalar Ma = scalar(28.9647);
    const scalar y = min(max(Yv, scalar(0)), scalar(1));
    const scalar nv = y/Mv;
    const scalar na = (scalar(1) - y)/Ma;
    const scalar xv = nv/max(nv + na, scalar(1e-30));
    return xv*max(p, scalar(100));
}


//- Dew-point temperature [K] for moist air with vapour mass fraction Yv at p
inline scalar dewPointTemperature(const scalar Yv, const scalar p)
{
    const scalar pv = max(vapourPartialPressure(Yv, p), scalar(1e-3));
    const scalar gamma = Foam::log(pv/scalar(610.94));
    const scalar denom = max(scalar(17.625) - gamma, scalar(1e-3));
    return scalar(273.15) + scalar(243.04)*gamma/denom;
}


//- Relative humidity RH = pv / pSat(T) (clamped to [0, 1.5])
inline scalar relativeHumidity
(
    const scalar Yv,
    const scalar T,
    const scalar p
)
{
    const scalar pv = vapourPartialPressure(Yv, p);
    const scalar pSat = max(waterSatPressure(T), scalar(1e-6));
    return min(max(pv/pSat, scalar(0)), scalar(1.5));
}


//- Diffusive wall condensation mass flux [kg/(m^2 s)], latent heat flux
//  qCond [W/m^2] (> 0 heating the cold wall), and implicit slope dqCond/dTw
//  [W/(m^2 K)] (<= 0, unconditionally stabilizing)
inline void wallCondensationFlux
(
    const scalar rhoDeff,
    const scalar deltaF,
    const scalar YvCell,
    const scalar Tw,
    const scalar p,
    const scalar hfg,
    scalar& mDot,
    scalar& qCond,
    scalar& dqConddTw
)
{
    const scalar ySat = vapourSatMassFraction(Tw, p);
    if (YvCell <= ySat)
    {
        mDot = scalar(0);
        qCond = scalar(0);
        dqConddTw = scalar(0);
        return;
    }

    const scalar gm = max(rhoDeff, scalar(0))/max(deltaF, scalar(1e-12));
    mDot = gm*(YvCell - ySat);
    qCond = mDot*hfg;
    dqConddTw = -gm*hfg*vapourSatMassFractionDeriv(Tw, p);
}


// -------------------------------------------------------------------------
// Level 2B: Wall subcooled nucleate boiling (Rohsenow correlation + CHF cap)
// -------------------------------------------------------------------------

//- Nucleate boiling heat flux qNb [W/m^2] and tangent derivative dqNb/dTw
//  [W/(m^2 K)] via the Rohsenow correlation with Chen suppression factor S
//  and CHF upper cap qCHF [W/m^2]
inline void rohsenowBoilingFlux
(
    const scalar Tw,
    const scalar Tsat,
    const scalar muL,
    const scalar hfg,
    const scalar rhoL,
    const scalar rhoV,
    const scalar sigma,
    const scalar CpL,
    const scalar PrL,
    const scalar Csf,
    const scalar nExp,
    const scalar gMag,
    const scalar suppression,
    const scalar qCHF,
    scalar& qNb,
    scalar& dqNbdTw
)
{
    const scalar dTsup = Tw - Tsat;
    if (dTsup <= scalar(0) || suppression <= scalar(0))
    {
        qNb = scalar(0);
        dqNbdTw = scalar(0);
        return;
    }

    const scalar deltaRho = max(rhoL - rhoV, scalar(1e-6));
    const scalar buoy = Foam::sqrt(gMag*deltaRho/max(sigma, scalar(1e-12)));
    const scalar prTerm = Foam::pow(max(PrL, scalar(1e-6)), nExp);
    const scalar base =
        CpL/max(Csf*hfg*prTerm, scalar(1e-30));
    const scalar coeff = suppression*muL*hfg*buoy*base*base*base;
    const scalar rawQ = coeff*dTsup*dTsup*dTsup;

    if (qCHF > scalar(0) && rawQ >= qCHF)
    {
        qNb = qCHF;
        dqNbdTw = scalar(0);
    }
    else
    {
        qNb = rawQ;
        dqNbdTw = scalar(3)*coeff*dTsup*dTsup;
    }
}


} // End namespace monolithicCHT
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
