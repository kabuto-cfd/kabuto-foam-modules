/*---------------------------------------------------------------------------*\
  Kabuto CFD modules for OpenFOAM-14
  Copyright (C) 2026-2027 Kabuto CFD
-------------------------------------------------------------------------------
License
    This file is part of kabuto-foam-modules, add-on libraries for OpenFOAM.
    GPL-3.0-or-later.

Description
    Standalone unit tests for Layer 1 monolithic CHT interface math helpers
    (monolithicInterfaceMath.H). Exits 0 on pass, 1 on failure.
\*---------------------------------------------------------------------------*/

#include "monolithicInterfaceMath.H"
#include <cmath>
#include <iostream>

using namespace Foam::monolithicCHT;

namespace
{

int failures = 0;

void checkNear(const char* name, double actual, double expected, double relTol = 1e-12)
{
    const double scale = std::max(std::abs(expected), 1.0);
    const double err = std::abs(actual - expected);
    if (err > relTol*scale)
    {
        std::cerr << "FAIL [" << name << "]: actual=" << actual
                  << " expected=" << expected << " err=" << err << "\n";
        failures++;
    }
}

void checkBool(const char* name, bool actual, bool expected)
{
    if (actual != expected)
    {
        std::cerr << "FAIL [" << name << "]: actual=" << actual
                  << " expected=" << expected << "\n";
        failures++;
    }
}

} // namespace

int main()
{
    // 1. Harmonic conductivity: uniform, midpoint, weighted, and closed-cell floor
    checkNear("harmonic_uniform", harmonicConductivity(0.5, 200.0, 200.0), 200.0);
    checkNear("harmonic_midpoint_Al_air",
              harmonicConductivity(0.5, 200.0, 0.025),
              2.0*200.0*0.025/(200.0 + 0.025));
    checkNear("harmonic_weighted",
              harmonicConductivity(0.25, 100.0, 10.0),
              (100.0*10.0)/(0.75*100.0 + 0.25*10.0));
    checkNear("harmonic_zero_floor", harmonicConductivity(0.5, 200.0, 0.0), 2e-30, 1e-9);

    // 2. Orthotropic (PCB) normal conductivity & tangential cross-diffusion vector
    //    PCB: 20 W/(m K) in-plane (x, y), 0.4 W/(m K) through-plane (z)
    checkNear("aniso_normal_x", normalConductivity(20.0, 20.0, 0.4, 1.0, 0.0, 0.0), 20.0);
    checkNear("aniso_normal_z", normalConductivity(20.0, 20.0, 0.4, 0.0, 0.0, 1.0), 0.4);
    const double invSqrt2 = 1.0/std::sqrt(2.0);
    checkNear("aniso_normal_45deg_xz",
              normalConductivity(20.0, 20.0, 0.4, invSqrt2, 0.0, invSqrt2),
              0.5*(20.0 + 0.4));

    double tx = 0.0, ty = 0.0, tz = 0.0;
    anisoTangentialVector(20.0, 20.0, 0.4, 0.0, 0.0, 1.0, tx, ty, tz);
    checkNear("aniso_tangential_axis_aligned_x", tx, 0.0);
    checkNear("aniso_tangential_axis_aligned_y", ty, 0.0);
    checkNear("aniso_tangential_axis_aligned_z", tz, 0.0);

    anisoTangentialVector(20.0, 20.0, 0.4, invSqrt2, 0.0, invSqrt2, tx, ty, tz);
    // t_K must be orthogonal to n and satisfy K*n = kappa_n*n + t_K
    const double kn45 = normalConductivity(20.0, 20.0, 0.4, invSqrt2, 0.0, invSqrt2);
    checkNear("aniso_tangential_orthogonal", tx*invSqrt2 + tz*invSqrt2, 0.0);
    checkNear("aniso_reconstruct_Kn_x", kn45*invSqrt2 + tx, 20.0*invSqrt2);
    checkNear("aniso_reconstruct_Kn_z", kn45*invSqrt2 + tz, 0.4*invSqrt2);

    // 3. Series conductance and wall temperature continuity (Al 200 vs air 0.026)
    const double df = 1e-4, ds = 2e-3, kf = 0.026, ks = 200.0;
    const double Gf = seriesConductance(df, kf, ds, ks, 0.0);
    const double Kf = kf/df;
    const double Ks = ks/ds;
    checkNear("series_Gf_no_Rc", Gf, 1.0/(1.0/Kf + 1.0/Ks));

    const double Tf = 300.0, Ts = 400.0;
    const double Tw = interfaceWallTemperature(Tf, Ts, df, kf, Gf);
    const double Tw_exact = (Kf*Tf + Ks*Ts)/(Kf + Ks);
    checkNear("Tw_matches_Robin_exact", Tw, Tw_exact);
    checkNear("flux_continuity_fluid", Kf*(Tw - Tf), Gf*(Ts - Tf), 1e-11);
    checkNear("flux_continuity_solid", Ks*(Ts - Tw), Gf*(Ts - Tf), 1e-11);

    // 4. Contact resistance Rc > 0 (both solid-fluid and solid-solid)
    const double Rc = 5e-4; // [m^2 K / W] (typical TIM pad)
    const double Gf_rc = seriesConductance(df, kf, ds, ks, Rc);
    checkNear("series_Gf_with_Rc", Gf_rc, 1.0/(df/kf + ds/ks + Rc));
    const double Tw_f = interfaceWallTemperature(Tf, Ts, df, kf, Gf_rc);
    const double q_rc = Gf_rc*(Ts - Tf);
    const double Tw_s = Ts - (ds/ks)*q_rc;
    checkNear("contact_temp_jump", Tw_s - Tw_f, q_rc*Rc, 1e-11);

    // 5. High-contrast conductivity jump mask
    checkBool("jump_mask_Al_TIM", shouldMaskKappaJump(200.0, 1.5, 10.0), true);
    checkBool("jump_mask_Al_Cu", shouldMaskKappaJump(200.0, 400.0, 10.0), false);
    checkBool("jump_mask_exact_threshold", shouldMaskKappaJump(100.0, 10.0, 10.0), true);

    if (failures > 0)
    {
        std::cerr << "Test-monolithicCHT: " << failures << " failure(s)\n";
        return 1;
    }
    std::cout << "Test-monolithicCHT: all checks passed\n";
    return 0;
}
