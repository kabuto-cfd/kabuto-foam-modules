#!/usr/bin/env python3
"""Analytical verification checks for Level 1 & Level 2 phase change."""
import math
import re
import sys
from pathlib import Path

from makeCase import CP_W, KF_AIR, KF_W, MU_AIR, MU_W, PR_W, RHO_W

ROOT = Path(__file__).resolve().parent
FAILED = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global FAILED
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {name}" + (f" ({detail})" if detail else ""))
    if not ok:
        FAILED += 1


def read_internal(path: Path) -> list[float]:
    text = path.read_text(encoding="ascii")
    m = re.search(
        r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)\s*;",
        text,
        re.S,
    )
    if m:
        return [float(x) for x in m.group(2).split()]
    m_u = re.search(r"internalField\s+uniform\s+([0-9eE.+-]+)\s*;", text)
    if m_u:
        return [float(m_u.group(1))]
    raise RuntimeError(f"Could not parse internalField in {path}")


def read_patch_value(path: Path, patch: str) -> float:
    text = path.read_text(encoding="ascii")
    m = re.search(rf"\b{patch}\s*\{{([^}}]*)\}}", text, re.S)
    if not m:
        raise RuntimeError(f"Patch {patch} not found in {path}")
    block = m.group(1)
    m_u = re.search(r"value\s+uniform\s+([0-9eE.+-]+)\s*;", block)
    if m_u:
        return float(m_u.group(1))
    m_n = re.search(r"value\s+nonuniform\s+List<scalar>\s+\d+\s*\(([^)]+)\)", block)
    if m_n:
        vals = [float(x) for x in m_n.group(1).split()]
        return sum(vals) / len(vals)
    raise RuntimeError(f"Could not parse patch value for {patch} in {path}")


def check_pcm_lumped() -> None:
    print("1. Level 1 PCM: Lumped melting (large dt=2.5s) + restart energy conservation")
    case = ROOT / "pcm_lumped_melt"
    # m = 850 * 2e-6 = 1.7e-3 kg, Cv=2000, L=2e5, Ts=315, Tl=319, Q=10 W, T0=305 K
    m = 850.0 * 2e-6
    cv = 2000.0
    lat = 200000.0
    e_to_ts = m * cv * (315.0 - 305.0)  # 34 J
    e_mush = m * (cv * 4.0 + lat)       # 353.6 J

    # At t=20s (E_in=200 J): mid-melt plateau
    t20 = read_internal(case / "20" / "T")[0]
    a20 = read_internal(case / "20" / "alphaL")[0]
    a20_ex = (200.0 - e_to_ts) / e_mush
    t20_ex = 315.0 + 4.0 * a20_ex
    check(
        "pcm_lumped_mid_melt_t20s",
        abs(t20 - t20_ex) < 0.05 and abs(a20 - a20_ex) < 0.005,
        f"T={t20:.3f} K (ex {t20_ex:.3f}), alphaL={a20:.4f} (ex {a20_ex:.4f})",
    )

    # After restart t=20s -> t=50s (E_in=500 J): fully melted
    t50 = read_internal(case / "50" / "T")[0]
    a50 = read_internal(case / "50" / "alphaL")[0]
    t50_ex = 319.0 + (500.0 - e_to_ts - e_mush) / (m * cv)
    rel_e = abs((t50 - 305.0) - (t50_ex - 305.0)) / (t50_ex - 305.0)
    check(
        "pcm_lumped_post_melt_restart_t50s",
        abs(t50 - t50_ex) < 0.05 and abs(a50 - 1.0) < 1e-4,
        f"T={t50:.3f} K (ex {t50_ex:.3f}, err={100*rel_e:.3f}%), alphaL={a50:.4f}",
    )


def check_pcm_stefan() -> None:
    print("2. Level 1 PCM: 1D Neumann Stefan melting front problem")
    case = ROOT / "pcm_stefan_1d"
    alpha_l = read_internal(case / "1000" / "alphaL")[:50]
    dx = 0.05 / 50.0
    x_num = sum(alpha_l) * dx

    # Exact Neumann root: lambda * exp(lambda^2) * erf(lambda) = Ste / sqrt(pi)
    # Ste = Cv * (Tw - Tm) / L = 2000 * 20 / 2e5 = 0.2
    ste = 2000.0 * (335.0 - 315.0) / 200000.0
    target = ste / math.sqrt(math.pi)
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        val = mid * math.exp(mid * mid) * math.erf(mid)
        if val < target:
            lo = mid
        else:
            hi = mid
    lam = 0.5 * (lo + hi)
    therm_diff = 0.5 / (850.0 * 2000.0)
    x_exact = 2.0 * lam * math.sqrt(therm_diff * 1000.0)
    rel_err = abs(x_num - x_exact) / x_exact
    check(
        "pcm_stefan_1d_melt_front",
        rel_err < 0.03,
        f"X_num={x_num*1e3:.3f} mm vs exact={x_exact*1e3:.3f} mm (relErr={100*rel_err:.2f}%)",
    )


def yv_sat(t_k: float, p: float = 101325.0) -> float:
    tc = t_k - 273.15
    ps = 610.94 * math.exp(17.625 * tc / (tc + 243.04))
    mv, ma = 18.01528, 28.9647
    return (mv * ps) / (mv * ps + ma * (p - ps))


def check_condensation() -> None:
    print("3. Level 2A: Wall condensation on cold plate + dry-air control")
    wet = ROOT / "condensation_cold"
    dry = ROOT / "condensation_dry"

    mdot_wet = read_patch_value(wet / "40" / "fluid" / "mDotCond", "fluid_to_solid")
    mdot_dry = read_patch_value(dry / "40" / "fluid" / "mDotCond", "fluid_to_solid")
    tw_wet = read_patch_value(wet / "40" / "fluid" / "T", "fluid_to_solid")
    tw_dry = read_patch_value(dry / "40" / "fluid" / "T", "fluid_to_solid")

    # Exact 1D coupled steady condensation balance:
    # Sensible through air: KF_AIR * (303.15 - Tw) / 0.02
    # Diffusive vapour through air: (MU_AIR / 0.6) * (0.020 - yv_sat(Tw)) / 0.02
    # Total leaving through solid plate (k=0.5, L=0.01): 0.5 * (Tw - 283.15) / 0.01
    rho_d = MU_AIR / 0.6
    hfg = 2.45e6

    def residual(tw: float) -> float:
        q_sens = KF_AIR * (303.15 - tw) / 0.02
        mdot = max(0.0, rho_d * (0.020 - yv_sat(tw)) / 0.02)
        q_solid = 0.5 * (tw - 283.15) / 0.01
        return q_sens + mdot * hfg - q_solid

    lo, hi = 283.15, 303.15
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if residual(mid) > 0:
            lo = mid
        else:
            hi = mid
    tw_ex = 0.5 * (lo + hi)
    mdot_ex = rho_d * (0.020 - yv_sat(tw_ex)) / 0.02

    rel_mdot = abs(mdot_wet - mdot_ex) / mdot_ex
    check(
        "condensation_wet_mass_flux",
        rel_mdot < 0.05,
        f"mDot={mdot_wet:.4e} vs exact={mdot_ex:.4e} kg/(m2 s) (relErr={100*rel_mdot:.2f}%)",
    )
    check(
        "condensation_latent_warming",
        abs(tw_wet - tw_ex) < 0.15 and tw_wet > tw_dry + 0.5,
        f"Tw_wet={tw_wet:.3f} K (ex {tw_ex:.3f} K) > Tw_dry={tw_dry:.3f} K",
    )
    check(
        "condensation_dry_control_zero",
        abs(mdot_dry) < 1e-12,
        f"mDot_dry={mdot_dry:.2e}",
    )


def check_wall_boiling() -> None:
    print("4. Level 2B: Subcooled Rohsenow wall nucleate boiling on 320 kW/m^2 cold plate")
    case = ROOT / "wall_boiling_plate"
    tw_num = read_patch_value(case / "60" / "fluid" / "T", "fluid_to_solid")
    qb_num = read_patch_value(case / "60" / "fluid" / "qBoiling", "fluid_to_solid")
    t_reg0 = read_internal(case / "60" / "T")
    tf_cell = t_reg0[4]  # first water cell at x=0.01005 (deltaF=5e-5 m)

    q_tot = 3.2e5
    gf = KF_W / 5.0e-5  # 13580 W/(m2 K)
    hfg = 2.257e6
    buoy = math.sqrt(9.81 * (RHO_W - 0.598) / 0.0589)
    base = CP_W / (0.013 * hfg * (PR_W ** 1.0))
    coeff = MU_W * hfg * buoy * (base ** 3)

    def q_nb(tw: float) -> float:
        dt = max(tw - 373.15, 0.0)
        return min(coeff * dt * dt * dt, 2.0e6)

    lo, hi = 373.15, 450.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if gf * (mid - tf_cell) + q_nb(mid) < q_tot:
            lo = mid
        else:
            hi = mid
    tw_ex = 0.5 * (lo + hi)
    qb_ex = q_nb(tw_ex)
    tw_no_boil = tf_cell + q_tot / gf

    t_s_adj = t_reg0[3]  # last solid cell, deltaS = 0.00125 m, ks = 200
    q_solid = 200.0 * (t_s_adj - tw_num) / 0.00125
    bal_err = abs(q_solid - q_tot) / q_tot

    check(
        "wall_boiling_subcooled_and_superheat_exact",
        tf_cell < 373.15 and abs(tw_num - tw_ex) < 0.20 and tw_num < tw_no_boil - 5.0,
        f"Tf={tf_cell:.2f} K (<373.15), Tw={tw_num:.3f} K vs exact={tw_ex:.3f} K "
        f"(noBoil={tw_no_boil:.2f} K, superheat={tw_num-373.15:.2f} K)",
    )
    check(
        "wall_boiling_qNb_and_energy_balance",
        abs(qb_num - qb_ex) / max(qb_ex, 1.0) < 0.03 and bal_err < 0.005,
        f"qBoil={qb_num:.1f} vs exact={qb_ex:.1f} W/m2, q_solid={q_solid:.1f} W/m2 (balErr={100*bal_err:.3f}%)",
    )


def main() -> int:
    check_pcm_lumped()
    check_pcm_stefan()
    check_condensation()
    check_wall_boiling()
    if FAILED:
        print(f"\nFAILED: {FAILED} check(s) failed.")
        return 1
    print("\nALL phaseChangeLevel12 checks PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
