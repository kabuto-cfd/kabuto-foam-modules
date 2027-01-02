#!/usr/bin/env python3
"""Analytical verification checks for tutorials/monolithicCHT/advancedFeatures."""
import math
import re
import sys
from pathlib import Path

from makeCase import KF_AIR, KF_HIGH, KF_WATER

ROOT = Path(__file__).resolve().parent
FAILED = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global FAILED
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {name}" + (f" ({detail})" if detail else ""))
    if not ok:
        FAILED += 1


def read_internal_scalar(path: Path) -> list[float]:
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


def read_cell_centres_1d_2d(case_dir: Path, nx_blocks: list[tuple[float, float, int]], ny: int, ly: float) -> list[tuple[float, float]]:
    """Compute exact structured blockMesh cell centres (x, y) matching block ordering."""
    pts: list[tuple[float, float]] = []
    dy = ly / ny
    for x0, x1, nx in nx_blocks:
        dx = (x1 - x0) / nx
        for j in range(ny):
            y = (j + 0.5) * dy
            for i in range(nx):
                x = x0 + (i + 0.5) * dx
                pts.append((x, y))
    return pts


def check_aniso_1d() -> None:
    print("1. Rotated 30-deg anisotropic solid (1D, exact K_xx)")
    case = ROOT / "aniso_rot30_1d"
    t = read_internal_scalar(case / "15" / "T")
    pts = read_cell_centres_1d_2d(case, [(0.0, 0.08, 16), (0.08, 0.10, 4)], 1, 0.01)

    c = math.cos(math.pi / 6.0)
    s = math.sin(math.pi / 6.0)
    kxx = 100.0 * c * c + 10.0 * s * s  # 77.5 W/(m K)
    r_s = 0.08 / kxx
    r_f = 0.02 / KF_HIGH
    q = (400.0 - 300.0) / (r_s + r_f)
    t_if = 400.0 - q * r_s

    max_err = 0.0
    for val, (x, _) in zip(t, pts):
        t_exact = (400.0 - q * x / kxx) if x < 0.08 else (t_if - q * (x - 0.08) / KF_HIGH)
        max_err = max(max_err, abs(val - t_exact))
    check("aniso_rot30_1d_profile", max_err < 0.05, f"maxErr={max_err:.5f} K, Kxx={kxx:.2f}")


def check_aniso_2d() -> None:
    print("2. Rotated 30-deg anisotropic solid (2D insulated strip, off-diagonal K_xy)")
    case = ROOT / "aniso_rot30_2d"
    t = read_internal_scalar(case / "40" / "T")
    pts = read_cell_centres_1d_2d(case, [(0.0, 0.18, 36), (0.18, 0.20, 4)], 16, 0.04)

    c = math.cos(math.pi / 6.0)
    s = math.sin(math.pi / 6.0)
    kxx = 100.0 * c * c + 10.0 * s * s
    kyy = 100.0 * s * s + 10.0 * c * c
    kxy = (100.0 - 10.0) * c * s
    slope_exact = -kxy / kyy  # dT/dy / dT/dx = -Kxy/Kyy = -1.19911

    # Solid block is first 36*16 cells, indexed as j*36 + i
    nx_s, ny = 36, 16
    dx = 0.18 / nx_s
    dy = 0.04 / ny
    # Measure gradient at strip center (i=18, j=7..8) far from x=0 and x=0.18 boundaries
    i_mid = 18
    j_mid = 8
    dtdx = (t[j_mid * nx_s + (i_mid + 1)] - t[j_mid * nx_s + (i_mid - 1)]) / (2.0 * dx)
    dtdy = (t[(j_mid + 1) * nx_s + i_mid] - t[(j_mid - 1) * nx_s + i_mid]) / (2.0 * dy)
    slope_num = dtdy / dtdx
    rel_slope_err = abs(slope_num - slope_exact) / abs(slope_exact)

    # Also verify non-trivial transverse tilt (top vs bottom at x=0.09)
    delta_t_y = t[(ny - 1) * nx_s + i_mid] - t[0 * nx_s + i_mid]
    check(
        "aniso_rot30_2d_transverse_tilt",
        rel_slope_err < 0.03 and delta_t_y > 10.0,
        f"slope={slope_num:.4f} vs exact={slope_exact:.4f} (relErr={100*rel_slope_err:.2f}%), dTy={delta_t_y:.2f} K",
    )


def check_temp_dep_kappa() -> None:
    print("3. Temperature-dependent solid kappa(T) = 50 + 0.5*(T - 300)")
    case = ROOT / "temp_dep_kappa"
    t = read_internal_scalar(case / "25" / "T")
    pts = read_cell_centres_1d_2d(case, [(0.0, 0.08, 32), (0.08, 0.10, 8)], 1, 0.01)

    # Kirchhoff potential: Psi(T) = int_300^T (50 + 0.5*(s-300)) ds = 50*u + 0.25*u^2, u = T - 300
    # Continuity: (Psi(400) - Psi(T_if)) / 0.08 = KF_HIGH * (T_if - 300) / 0.02
    # Let u = T_if - 300: (50*100 + 0.25*100^2 - 50*u - 0.25*u^2) / 0.08 = 1000 * u
    # => 0.25*u^2 + 130*u - 7500 = 0
    u_if = (-130.0 + math.sqrt(130.0**2 + 4.0 * 0.25 * 7500.0)) / (2.0 * 0.25)
    t_if = 300.0 + u_if
    q = KF_HIGH * u_if / 0.02
    psi_l = 50.0 * 100.0 + 0.25 * 100.0**2

    max_err = 0.0
    for val, (x, _) in zip(t, pts):
        if x < 0.08:
            psi_x = psi_l - q * x
            # 0.25*u^2 + 50*u - psi_x = 0
            u_x = (-50.0 + math.sqrt(50.0**2 + psi_x)) / 0.5
            t_ex = 300.0 + u_x
        else:
            t_ex = t_if - q * (x - 0.08) / KF_HIGH
        max_err = max(max_err, abs(val - t_ex))
    check("temp_dep_kappa_kirchhoff", max_err < 0.05, f"maxErr={max_err:.5f} K, T_if={t_if:.3f} K")


def check_temp_dep_qoft_cv() -> None:
    print("4. Transient temperature-dependent Cv(T) + PTC heater QofT(T)")
    case = ROOT / "temp_dep_qoft_cv"
    # Exact ODE: rho * V_s * Cv(T) * dT/dt = Q(T)
    # V_s = 0.02*0.01*0.01 = 2e-6 m3, rho = 2000 -> rho*V_s = 4e-3 kg
    # Cv(T) = 500 + 2*(T - 300), Q(T) = 20 - 0.2*(T - 300)
    # Compare numerical Euler (dt=0.05) against fine RK4 at t=5s and t=10s
    rho_vs = 2000.0 * (0.02 * 0.01 * 0.01)

    def dTdt(temp: float) -> float:
        cv = 500.0 + 2.0 * (temp - 300.0)
        q = 20.0 - 0.2 * (temp - 300.0)
        return q / (rho_vs * cv)

    t_rk = 300.0
    dt_rk = 1e-3
    n_steps = int(10.0 / dt_rk)
    t_exact_at = {}
    for step in range(1, n_steps + 1):
        k1 = dTdt(t_rk)
        k2 = dTdt(t_rk + 0.5 * dt_rk * k1)
        k3 = dTdt(t_rk + 0.5 * dt_rk * k2)
        k4 = dTdt(t_rk + dt_rk * k3)
        t_rk += (dt_rk / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        if step == 5000:
            t_exact_at["5"] = t_rk
        elif step == 10000:
            t_exact_at["10"] = t_rk

    for ts in ("5", "10"):
        vals = read_internal_scalar(case / ts / "T")
        t_solid = 0.5 * (vals[0] + vals[1])
        err = abs(t_solid - t_exact_at[ts])
        rel = err / (t_exact_at[ts] - 300.0)
        check(
            f"temp_dep_qoft_cv_t{ts}s",
            rel < 0.005,
            f"T={t_solid:.3f} K vs RK4={t_exact_at[ts]:.3f} K (relErr={100*rel:.3f}%)",
        )


def check_multi_fluid() -> None:
    print("5. Simultaneous multiple fluid regions (air + water, serial & 2-core MPI)")
    case_s = ROOT / "multi_fluid_air_water"
    case_p = ROOT / "multi_fluid_par2"
    t_s = read_internal_scalar(case_s / "20" / "T")
    t_p = read_internal_scalar(case_p / "20" / "T")

    # 1D exact analytical: heater [0.04, 0.06] (k_s=200, Q=2 W, A=1e-4 m2 -> q_vol = 1e6 W/m3)
    # T'' = -q_vol/k_s in heater -> T(x) = -q_vol/(2 k_s) x^2 + C1 x + C2
    # At x=0.04: k_s T'(0.04) = (T(0.04) - 300)/R_air, R_air = 0.04/KF_AIR
    # At x=0.06: -k_s T'(0.06) = (T(0.06) - 300)/R_water, R_water = 0.04/KF_WATER
    area = 0.01 * 0.01
    q_vol = 2.0 / (0.02 * area)
    ks = 200.0
    r_air = 0.04 / KF_AIR
    r_wat = 0.04 / KF_WATER
    # Solve 2x2 linear system for u(x) = T(x) - 300 = -a*x^2 + c1*x + c2, a = q_vol/(2*ks)
    a = q_vol / (2.0 * ks)
    x1, x2 = 0.04, 0.06
    # Eq1: ks*(-2*a*x1 + c1) = (-a*x1^2 + c1*x1 + c2)/r_air
    #   => (ks - x1/r_air)*c1 - (1/r_air)*c2 = a*(2*ks*x1 - x1^2/r_air)
    # Eq2: -ks*(-2*a*x2 + c1) = (-a*x2^2 + c1*x2 + c2)/r_wat
    #   => (-ks - x2/r_wat)*c1 - (1/r_wat)*c2 = a*(-2*ks*x2 - x2^2/r_wat)
    a11 = ks - x1 / r_air
    a12 = -1.0 / r_air
    b1 = a * (2.0 * ks * x1 - x1 * x1 / r_air)
    a21 = -ks - x2 / r_wat
    a22 = -1.0 / r_wat
    b2 = a * (-2.0 * ks * x2 - x2 * x2 / r_wat)
    det = a11 * a22 - a12 * a21
    c1 = (b1 * a22 - a12 * b2) / det
    c2 = (a11 * b2 - b1 * a21) / det

    u1 = -a * x1 * x1 + c1 * x1 + c2
    u2 = -a * x2 * x2 + c1 * x2 + c2
    q_air_ex = area * u1 / r_air
    q_wat_ex = area * u2 / r_wat

    pts = read_cell_centres_1d_2d(
        case_s, [(0.0, 0.04, 8), (0.04, 0.06, 4), (0.06, 0.10, 8)], 2, 0.01
    )
    max_err = 0.0
    for val, (x, _) in zip(t_s, pts):
        if x < x1:
            t_ex = 300.0 + u1 * (x / x1)
        elif x <= x2:
            t_ex = 300.0 + (-a * x * x + c1 * x + c2)
        else:
            t_ex = 300.0 + u2 * ((0.10 - x) / (0.10 - x2))
        max_err = max(max_err, abs(val - t_ex))

    par_diff = max(abs(a_v - b_v) for a_v, b_v in zip(t_s, t_p))
    check(
        "multi_fluid_analytical_profile",
        max_err < 0.05,
        f"maxErr={max_err:.5f} K, Q_air={q_air_ex:.4f} W, Q_water={q_wat_ex:.4f} W (ratio={q_wat_ex/q_air_ex:.1f}x)",
    )
    check(
        "multi_fluid_serial_vs_par2",
        par_diff < 0.01,
        f"maxParDiff={par_diff:.2e} K",
    )


def check_mpi_cellweights() -> None:
    print("6. MPI empty-fluid-rank avoidance via prepMonolithicCHT -cellWeights (4 ranks)")
    case = ROOT / "mpi_cellweights_4p"
    map_log = (case / "log.prepMonolithicCHT.map").read_text(encoding="ascii")
    m = re.search(r"Fluid cells per processor \(fluid\):\s*4\(([^)]+)\)", map_log)
    counts = [int(x) for x in m.group(1).split()] if m else []
    no_empty = len(counts) == 4 and all(c > 0 for c in counts)
    check("mpi_cellweights_no_empty_ranks", no_empty, f"fluidCellsPerRank={counts}")

    t = read_internal_scalar(case / "20" / "T")
    pts = read_cell_centres_1d_2d(case, [(0.0, 0.09, 36), (0.09, 0.10, 4)], 16, 0.04)
    # 1D exact: q = 10 W / (0.04 * 0.01) = 25000 W/m2 leaving x=0.09 -> fluid dT = q*0.01/20 = 12.5 K
    # In solid [0, 0.09]: q_vol = 10 / (0.09 * 0.04 * 0.01), T(x) = T_if + q_vol/(2*100)*(0.09^2 - x^2)
    area = 0.04 * 0.01
    q = 10.0 / area
    t_if = 300.0 + q * 0.01 / KF_HIGH
    q_vol = 10.0 / (0.09 * area)
    max_err = 0.0
    for val, (x, _) in zip(t, pts):
        if x < 0.09:
            t_ex = t_if + q_vol / (2.0 * 100.0) * (0.09**2 - x**2)
        else:
            t_ex = 300.0 + q * (0.10 - x) / KF_HIGH
        max_err = max(max_err, abs(val - t_ex))
    check("mpi_cellweights_4p_accuracy", max_err < 0.05, f"maxErr={max_err:.5f} K")


def check_contact_facezones() -> None:
    print("7. Automatic contactFaceZones (zonePair + plane + box) + contactResistance")
    case = ROOT / "contact_facezones_auto"
    prep_log = (case / "log.prepMonolithicCHT").read_text(encoding="ascii")
    m_tim = re.search(r"generated faceZone 'timPad' with (\d+) faces", prep_log)
    m_ins = re.search(r"generated faceZone 'upperInsulator' with (\d+) faces", prep_log)
    n_tim = int(m_tim.group(1)) if m_tim else -1
    n_ins = int(m_ins.group(1)) if m_ins else -1
    check(
        "contact_facezones_counts",
        n_tim == 4 and n_ins == 2,
        f"timPad={n_tim} (expect 4), upperInsulator={n_ins} (expect 2)",
    )

    t = read_internal_scalar(case / "20" / "T")
    # chip: first 4*8=32 cells (i=0..3, j=0..7); sink: next 6*8=48 cells (i=0..5, j=0..7)
    # Compare jump T_chip(i=3, j) - T_sink(i=0, j) across the 3 bands:
    #   j=0,1 (y in [0, 0.01]): Rc = 0
    #   j=2..5 (y in [0.01, 0.03]): timPad Rc = 0.005
    #   j=6,7 (y in [0.03, 0.04]): upperInsulator Rc = 0.10
    def jump(j: int) -> float:
        t_chip = t[j * 4 + 3]
        t_sink = t[32 + j * 6 + 0]
        return t_chip - t_sink

    j_direct = 0.5 * (jump(0) + jump(1))
    j_tim = 0.5 * (jump(3) + jump(4))
    j_ins = 0.5 * (jump(6) + jump(7))
    check(
        "contact_facezones_jump_ordering",
        j_direct < j_tim < j_ins and j_tim > 2.0 * j_direct and j_ins > j_tim + 1.0,
        f"dT_direct={j_direct:.2f} K < dT_timPad={j_tim:.2f} K < dT_insulator={j_ins:.2f} K",
    )


def main() -> int:
    check_aniso_1d()
    check_aniso_2d()
    check_temp_dep_kappa()
    check_temp_dep_qoft_cv()
    check_multi_fluid()
    check_mpi_cellweights()
    check_contact_facezones()
    if FAILED:
        print(f"\nFAILED: {FAILED} check(s) failed.")
        return 1
    print("\nALL advancedFeatures checks PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
