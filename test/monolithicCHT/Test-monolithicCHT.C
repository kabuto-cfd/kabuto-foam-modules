/*---------------------------------------------------------------------------*\
  Kabuto CFD modules for OpenFOAM-14
  Copyright (C) 2026-2027 Kabuto CFD
-------------------------------------------------------------------------------
License
    This file is part of kabuto-foam-modules, add-on libraries for OpenFOAM,
    distributed under the GNU General Public License version 3 or later.

Application
    Test-monolithicCHT

Description
    Unit tests for the point-wise monolithic CHT interface math helpers
    (src/solverModules/monolithicEnergy/monolithicInterfaceMath.H).
    Exits with status 1 on a failure.

\*---------------------------------------------------------------------------*/

#include "monolithicInterfaceMath.H"
#include "IOstreams.H"
#include "monolithicShellMath.H"
#include "monolithicPhaseChangeMath.H"
#include "mathematicalConstants.H"

using namespace Foam;
using namespace Foam::monolithicCHT;

namespace
{

label nFailed = 0;

void checkNear
(
    const char* name,
    const scalar actual,
    const scalar expected,
    const scalar relTol = 1e-12
)
{
    const scalar scale = max(mag(expected), scalar(1));
    const scalar err = mag(actual - expected);
    const bool ok = (err <= relTol*scale);
    Info<< (ok ? "    ok    " : "    FAIL  ") << name;
    if (!ok)
    {
        Info<< " (actual=" << actual << " expected=" << expected
            << " err=" << err << ")";
        nFailed++;
    }
    Info<< nl;
}


void checkBool(const char* name, const bool actual, const bool expected)
{
    const bool ok = (actual == expected);
    Info<< (ok ? "    ok    " : "    FAIL  ") << name;
    if (!ok)
    {
        Info<< " (actual=" << actual << " expected=" << expected << ")";
        nFailed++;
    }
    Info<< nl;
}

} // End anonymous namespace


int main()
{
    Info<< "Test-monolithicCHT:" << nl;

    // 1. Harmonic conductivity: uniform, midpoint, weighted, and closed floor
    checkNear("harmonic_uniform", harmonicConductivity(0.5, 200, 200), 200);
    checkNear
    (
        "harmonic_midpoint_Al_air",
        harmonicConductivity(0.5, 200, 0.025),
        2*200*0.025/(200 + 0.025)
    );
    checkNear
    (
        "harmonic_weighted",
        harmonicConductivity(0.25, 100, 10),
        (100*10)/(0.25*100 + 0.75*10)
    );
    checkNear
    (
        "harmonic_weighted_swapped",
        harmonicConductivity(0.75, 10, 100),
        (100*10)/(0.25*100 + 0.75*10)
    );
    checkNear
    (
        "pd_valid_tensor",
        isPositiveDefiniteTensor(symmTensor(10, 2, 0, 10, 0, 5)) ? 1 : 0,
        1
    );
    checkNear
    (
        "pd_invalid_tensor",
        isPositiveDefiniteTensor(symmTensor(1, 2, 0, 1, 0, 1)) ? 1 : 0,
        0
    );
    {
        const symmTensor kCol =
            rotatedKappaTensor
            (
                vector(10, 20, 30),
                vector(1, 0, 0),
                vector(1, 0, 0)
            );
        checkNear("rot_collinear_x_trace", tr(kCol), 60);
    }
    checkNear
    (
        "harmonic_zero_floor",
        harmonicConductivity(0.5, 200, 0),
        2e-30,
        1e-9
    );

    // 2. Orthotropic (PCB) normal conductivity & tangential cross-diffusion
    const vector Kpcb(20, 20, 0.4);
    checkNear("aniso_normal_x", normalConductivity(Kpcb, vector(1, 0, 0)), 20);
    checkNear("aniso_normal_z", normalConductivity(Kpcb, vector(0, 0, 1)), 0.4);

    const scalar invSqrt2 = scalar(1)/Foam::sqrt(scalar(2));
    const vector n45(invSqrt2, 0, invSqrt2);
    checkNear
    (
        "aniso_normal_45deg_xz",
        normalConductivity(Kpcb, n45),
        0.5*(20 + 0.4)
    );

    const vector tAxis = anisoTangentialVector(Kpcb, vector(0, 0, 1));
    checkNear("aniso_tangential_axis_aligned_x", tAxis.x(), 0);
    checkNear("aniso_tangential_axis_aligned_y", tAxis.y(), 0);
    checkNear("aniso_tangential_axis_aligned_z", tAxis.z(), 0);

    const vector t45 = anisoTangentialVector(Kpcb, n45);
    const scalar kn45 = normalConductivity(Kpcb, n45);
    checkNear("aniso_tangential_orthogonal", t45 & n45, 0);
    checkNear("aniso_reconstruct_Kn_x", kn45*n45.x() + t45.x(), 20*invSqrt2);
    checkNear("aniso_reconstruct_Kn_z", kn45*n45.z() + t45.z(), 0.4*invSqrt2);

    // 3. Series conductance & wall temperature continuity (Al 200 vs air)
    const scalar df = 1e-4;
    const scalar ds = 2e-3;
    const scalar kf = 0.026;
    const scalar ks = 200;
    const scalar Gf = seriesConductance(df, kf, ds, ks, 0);
    const scalar Kf = kf/df;
    const scalar Ks = ks/ds;
    checkNear("series_Gf_no_Rc", Gf, scalar(1)/(scalar(1)/Kf + scalar(1)/Ks));

    const scalar Tf = 300;
    const scalar Ts = 400;
    const scalar Tw = interfaceWallTemperature(Tf, Ts, df, kf, Gf);
    const scalar TwExact = (Kf*Tf + Ks*Ts)/(Kf + Ks);
    checkNear("Tw_matches_Robin_exact", Tw, TwExact);
    checkNear("flux_continuity_fluid", Kf*(Tw - Tf), Gf*(Ts - Tf), 1e-11);
    checkNear("flux_continuity_solid", Ks*(Ts - Tw), Gf*(Ts - Tf), 1e-11);

    // 4. Contact resistance Rc > 0
    const scalar Rc = 5e-4;
    const scalar GfRc = seriesConductance(df, kf, ds, ks, Rc);
    checkNear("series_Gf_with_Rc", GfRc, scalar(1)/(df/kf + ds/ks + Rc));
    const scalar TwF = interfaceWallTemperature(Tf, Ts, df, kf, GfRc);
    const scalar qRc = GfRc*(Ts - Tf);
    const scalar TwS = Ts - (ds/ks)*qRc;
    checkNear("contact_temp_jump", TwS - TwF, qRc*Rc, 1e-11);

    // 5. High-contrast conductivity jump mask
    checkBool("jump_mask_Al_TIM", shouldMaskKappaJump(200, 1.5, 10), true);
    checkBool("jump_mask_Al_Cu", shouldMaskKappaJump(200, 400, 10), false);
    checkBool
    (
        "jump_mask_exact_threshold",
        shouldMaskKappaJump(100, 10, 10),
        true
    );

    // 6. Radiative interface weight & surface energy conservation
    {
        const scalar qr = -500; // hot solid emitting 500 W/m^2 into fluid
        const scalar wF = radiativeFluidWeight(df, kf, ds, ks, 0);
        const scalar wS = scalar(1) - wF;
        checkNear("rad_weight_fluid", wF, Kf/(Kf + Ks));
        checkNear("rad_weight_sum", wF + wS, scalar(1));

        const scalar TwRad =
            interfaceWallTemperatureWithQr(Tf, Ts, df, kf, ds, ks, 0, qr);
        const scalar TwRadS =
            solidSideWallTemperatureWithQr(Tf, Ts, df, kf, ds, ks, 0, qr);
        checkNear("rad_Tw_continuous_no_Rc", TwRad, TwRadS);
        // Energy balance at interface: Kf*(Tw - Tf) + Ks*(Tw - Ts) = qr
        checkNear
        (
            "rad_surface_balance_no_Rc",
            Kf*(TwRad - Tf) + Ks*(TwRad - Ts),
            qr,
            1e-10
        );

        // With contact resistance Rc: TwS - TwF = qSolid * Rc
        const scalar TwRadRc =
            interfaceWallTemperatureWithQr(Tf, Ts, df, kf, ds, ks, Rc, qr);
        const scalar TwRadRcS =
            solidSideWallTemperatureWithQr(Tf, Ts, df, kf, ds, ks, Rc, qr);
        const scalar gSeff = scalar(1)/(ds/ks + Rc);
        checkNear
        (
            "rad_surface_balance_with_Rc",
            Kf*(TwRadRc - Tf) + gSeff*(TwRadRc - Ts),
            qr,
            1e-10
        );
        checkNear
        (
            "rad_contact_jump_with_Rc",
            TwRadRcS - TwRadRc,
            gSeff*(Ts - TwRadRc)*Rc,
            1e-10
        );
    }

    // 7. Thin-shell conduction helpers
    {
        const scalar area = 0.01;
        const scalar dShell = 0.002;
        const scalar kPar = 200;
        const scalar kNorm = 0.5;
        const scalar G1 =
            shellSideConductance(area, df, kf, dShell, kNorm, 0);
        const scalar G2 =
            shellSideConductance(area, ds, ks, dShell, kNorm, 0);
        const scalar Gseries = G1*G2/(G1 + G2);
        const scalar Gexact =
            area/(df/kf + ds/ks + dShell/kNorm);
        checkNear("shell_through_thickness_series", Gseries, Gexact);

        const scalar hExt = 25;
        const scalar Gext =
            shellExteriorConductance(area, hExt, dShell, kNorm);
        checkNear
        (
            "shell_exterior_conductance",
            Gext,
            area/(scalar(1)/hExt + scalar(0.5)*dShell/kNorm)
        );
        checkNear
        (
            "shell_exterior_adiabatic",
            shellExteriorConductance(area, 0, dShell, kNorm),
            0
        );

        const scalar dx = 0.01;
        const scalar Ly = 0.02;
        const scalar gA =
            shellHalfEdgeConductance(dShell, kPar, Ly, scalar(0.5)*dx);
        const scalar gB =
            shellHalfEdgeConductance(dShell, kPar, Ly, scalar(0.5)*dx);
        checkNear
        (
            "shell_edge_conductance_uniform",
            shellEdgeConductance(gA, gB),
            kPar*dShell*Ly/dx
        );

        const scalar Twin =
            shellInnerWallTemperature(310, 350, df, kf, dShell, kNorm, 0);
        const scalar qCell = (kf/df)*(Twin - 310);
        const scalar qHalf = (scalar(2)*kNorm/dShell)*(350 - Twin);
        checkNear("shell_inner_skin_flux_continuity", qCell, qHalf, 1e-10);

        checkNear
        (
            "shell_fin_base_temp",
            analyticalFinTemperature(0, 0.1, 350, 300, 20, kPar, 0.001),
            350
        );

        const scalar gInter =
            shellInterlayerConductance(area, 0.002, 16, 0.02, 0.04, 0.001);
        checkNear
        (
            "shell_interlayer_conductance",
            gInter,
            area/(0.001/16 + 0.001 + 0.01/0.04)
        );
        checkNear
        (
            "shell_fixed_temp_conductance",
            shellFixedTempConductance(area, 0.002, 16),
            area/(0.001/16)
        );
        const scalar sigma = 5.670374419e-8;
        const scalar hRad = shellRadiativeHtc(0.8, sigma, 400, 300);
        checkNear
        (
            "shell_radiative_htc_exact_q",
            hRad*(scalar(400) - scalar(300)),
            scalar(0.8)*sigma*(pow(scalar(400), 4) - pow(scalar(300), 4)),
            1e-10
        );
        const scalar tOut =
            shellOuterWallTemperature(420, 0.02, 0.04, 10, 300, hRad, 300);
        const scalar qIn = (scalar(2)*0.04/0.02)*(420 - tOut);
        const scalar qOut = (10 + hRad)*(tOut - 300);
        checkNear("shell_outer_skin_balance", qIn, qOut, 1e-10);
    }

    // 8. Arbitrary rotated symmetric conductivity tensor
    {
        const scalar c30 = Foam::cos(constant::mathematical::pi/scalar(6));
        const scalar s30 = Foam::sin(constant::mathematical::pi/scalar(6));
        const symmTensor K30 =
            rotatedKappaTensor
            (
                vector(100, 10, 5),
                vector(c30, s30, 0),
                vector(0, 0, 1)
            );
        checkNear
        (
            "rot30_Kxx",
            K30.xx(),
            100*c30*c30 + 10*s30*s30,
            1e-12
        );
        checkNear
        (
            "rot30_Kyy",
            K30.yy(),
            100*s30*s30 + 10*c30*c30,
            1e-12
        );
        checkNear
        (
            "rot30_Kxy",
            K30.xy(),
            (100 - 10)*c30*s30,
            1e-12
        );
        checkNear("rot30_Kzz", K30.zz(), 5, 1e-12);
        checkNear
        (
            "rot30_normal_x",
            normalConductivity(K30, vector(1, 0, 0)),
            K30.xx(),
            1e-12
        );
        const vector tX = anisoTangentialVector(K30, vector(1, 0, 0));
        checkNear("rot30_tX_x_zero", tX.x(), 0, 1e-12);
        checkNear("rot30_tX_y_Kxy", tX.y(), K30.xy(), 1e-12);
        checkBool("rot30_is_aniso", isAnisotropicTensor(K30), true);
        checkBool
        (
            "iso_not_aniso",
            isAnisotropicTensor(symmTensor(50, 0, 0, 50, 0, 50)),
            false
        );
    }

    // 7. Level 1 PCM (Voller-Swaminathan)
    {
        checkNear
        (
            "pcm_alpha_below",
            pcmLiquidFraction(310, 315, 319),
            0,
            1e-12
        );
        checkNear
        (
            "pcm_alpha_mid",
            pcmLiquidFraction(317, 315, 319),
            0.5,
            1e-12
        );
        checkNear
        (
            "pcm_alpha_above",
            pcmLiquidFraction(325, 315, 319),
            1,
            1e-12
        );
        scalar su = 0;
        scalar sp = 0;
        pcmLinearizedSource
        (
            850,
            2e5,
            2.0,
            0.25,
            0.5,
            317,
            315,
            319,
            su,
            sp
        );
        // At converged T = Tf(0.5) = 317 K: su + sp*T == -(rho*L/dt)*(0.5-0.25)
        checkNear
        (
            "pcm_source_exact_enthalpy",
            su + sp*scalar(317),
            -scalar(850)*scalar(2e5)/scalar(2)*(scalar(0.5) - scalar(0.25)),
            1e-12
        );
        checkBool("pcm_sp_negative", sp < 0, true);
    }

    // 8. Level 2A Moist-air thermodynamics & wall condensation
    {
        // At 20 degC (293.15 K), Magnus pSat ~ 2333.4 Pa (IAPWS 2338.1 Pa)
        const scalar pSat20 = waterSatPressure(293.15);
        checkNear("cond_pSat_20C", pSat20, 2338.1, 3e-3);
        const scalar dpNum =
            (waterSatPressure(293.16) - waterSatPressure(293.14))/scalar(0.02);
        checkNear
        (
            "cond_dpSat_deriv",
            waterSatPressureDeriv(293.15),
            dpNum,
            1e-5
        );
        // Round-trip dew point: dewPointTemperature(YvSat(T, p), p) == T
        const scalar ySat15 = vapourSatMassFraction(288.15, 101325);
        checkNear
        (
            "cond_dewpoint_roundtrip",
            dewPointTemperature(ySat15, 101325),
            288.15,
            1e-5
        );
        checkNear
        (
            "cond_RH_at_dewpoint",
            relativeHumidity(ySat15, 288.15, 101325),
            1.0,
            1e-6
        );
        const scalar dyNum =
            (
                vapourSatMassFraction(288.16, 101325)
              - vapourSatMassFraction(288.14, 101325)
            )/scalar(0.02);
        checkNear
        (
            "cond_dYvSat_deriv",
            vapourSatMassFractionDeriv(288.15, 101325),
            dyNum,
            1e-4
        );
        scalar mDot = 0;
        scalar qCond = 0;
        scalar dqDTw = 0;
        wallCondensationFlux
        (
            2.5e-5,
            1e-3,
            ySat15,
            283.15,
            101325,
            2.45e6,
            mDot,
            qCond,
            dqDTw
        );
        checkBool("cond_flux_positive_below_dew", mDot > 0 && qCond > 0, true);
        checkBool("cond_slope_stabilizing", dqDTw < 0, true);
        wallCondensationFlux
        (
            2.5e-5,
            1e-3,
            ySat15,
            298.15,
            101325,
            2.45e6,
            mDot,
            qCond,
            dqDTw
        );
        checkNear("cond_zero_above_dew", qCond, 0, 1e-12);
    }

    // 9. Level 2B Wall nucleate boiling (Rohsenow correlation + CHF cap)
    {
        scalar qNb = 0;
        scalar dqNb = 0;
        rohsenowBoilingFlux
        (
            370.0,
            373.15,
            2.82e-4,
            2.257e6,
            958.0,
            0.598,
            0.0589,
            4216.0,
            1.75,
            0.013,
            1.0,
            9.81,
            1.0,
            1.2e6,
            qNb,
            dqNb
        );
        checkNear("boil_zero_below_Tsat", qNb, 0, 1e-12);

        rohsenowBoilingFlux
        (
            383.15,
            373.15,
            2.82e-4,
            2.257e6,
            958.0,
            0.598,
            0.0589,
            4216.0,
            1.75,
            0.013,
            1.0,
            9.81,
            1.0,
            1.2e6,
            qNb,
            dqNb
        );
        // Classic Rohsenow water-copper at dT=10 K: ~1.5e5 W/m2
        checkBool("boil_qNb_physical_10K", qNb > 5e4 && qNb < 5e5, true);
        checkNear("boil_cubic_slope", dqNb, scalar(3)*qNb/scalar(10), 1e-12);

        scalar qCap = 0;
        scalar dqCap = 0;
        rohsenowBoilingFlux
        (
            430.0,
            373.15,
            2.82e-4,
            2.257e6,
            958.0,
            0.598,
            0.0589,
            4216.0,
            1.75,
            0.013,
            1.0,
            9.81,
            1.0,
            1.2e6,
            qCap,
            dqCap
        );
        checkNear("boil_CHF_cap", qCap, 1.2e6, 1e-12);
        checkNear("boil_CHF_slope_zero", dqCap, 0, 1e-12);

        // Narrow mushy zone: large T overshoot must enter (0, 1), never 1.0
        const scalar aStep =
            monolithicCHT::pcmUpdateAlpha(0, 335, 314.8, 315.2, 0.5);
        checkNear("pcm_update_no_overshoot", aStep, 0.5, 1e-12);
    }

    if (nFailed > 0)
    {
        Info<< "Test-monolithicCHT: " << nFailed << " failure(s)" << nl;
        return 1;
    }

    Info<< "Test-monolithicCHT: all checks passed" << nl;
    return 0;
}


// ************************************************************************* //
