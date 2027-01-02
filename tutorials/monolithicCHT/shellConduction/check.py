#!/usr/bin/env python3
"""Verify all 4 thin-shell conduction cases against analytical solutions."""
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MU = 1.8e-5
CP = 1005.0
PR = 0.71
KF = MU * CP / PR  # 0.025478873...


def read_iofield(path: Path) -> list[float]:
    text = path.read_text()
    m = re.search(r"(\d+)\s*\(\s*([^)]+)\)", text, re.S)
    if m:
        return [float(tok) for tok in m.group(2).split()]
    mu = re.search(r"(\d+)\s*\{\s*([^\s}]+)\s*\}", text)
    if mu:
        return [float(mu.group(2))] * int(mu.group(1))
    raise RuntimeError(f"Could not parse scalar list in {path}")


def parse_last_shell_line(log_path: Path, name: str) -> dict[str, float]:
    pat = re.compile(
        rf"monolithicShell '{re.escape(name)}': "
        r"T min/mean/max = ([\deE.+\-]+) / ([\deE.+\-]+) / ([\deE.+\-]+) K, "
        r"Qsrc=([\deE.+\-]+) W, Q1=([\deE.+\-]+) W, Q2=([\deE.+\-]+) W, "
        r"Qedge=([\deE.+\-]+) W"
    )
    matches = pat.findall(log_path.read_text())
    if not matches:
        raise RuntimeError(f"No shell summary line for '{name}' in {log_path}")
    t_min, t_mean, t_max, q_src, q1, q2, q_edge = map(float, matches[-1])
    return {
        "t_min": t_min,
        "t_mean": t_mean,
        "t_max": t_max,
        "q_src": q_src,
        "q1": q1,
        "q2": q2,
        "q_edge": q_edge,
    }


def check_fin(case: Path, label: str, serial_ref: dict[str, float] | None = None) -> dict[str, float]:
    stats = parse_last_shell_line(case / "log.foamMultiRun", "casing")
    L = 0.10
    nx = 40
    dx = L / nx
    d = 0.001
    k = 200.0
    h = 20.0
    ta = 300.0
    t_base = 350.0
    h_eff = 1.0 / (1.0 / h + 0.5 * d / k)
    m = math.sqrt(h_eff / (k * d))

    # Exact values at first & last face centres and area mean
    t_tip_exact = ta + (t_base - ta) * math.cosh(m * (0.5 * dx)) / math.cosh(m * L)
    t_base_cell_exact = ta + (t_base - ta) * math.cosh(m * (L - 0.5 * dx)) / math.cosh(m * L)
    t_mean_exact = ta + (t_base - ta) * math.tanh(m * L) / (m * L)
    q_fin_exact = k * d * 0.01 * m * (t_base - ta) * math.tanh(m * L)

    err_mean = abs(stats["t_mean"] - t_mean_exact)
    err_tip = abs(stats["t_min"] - t_tip_exact)
    err_base = abs(stats["t_max"] - t_base_cell_exact)
    bal = abs(stats["q_src"] - (stats["q1"] + stats["q2"] + stats["q_edge"])) / max(q_fin_exact, 1e-12) * 100.0

    # If serial, also verify full 40-face shellT_casing profile point-by-point
    max_prof_err = 0.0
    shell_file = case / "40" / "shellT_casing"
    if shell_file.is_file():
        ts = read_iofield(shell_file)
        assert len(ts) == nx, f"Expected {nx} shell faces, got {len(ts)}"
        for i, val in enumerate(ts):
            x = (i + 0.5) * dx
            tex = ta + (t_base - ta) * math.cosh(m * (L - x)) / math.cosh(m * L)
            max_prof_err = max(max_prof_err, abs(val - tex))

    extra = ""
    if serial_ref is not None:
        diff_par = abs(stats["t_mean"] - serial_ref["t_mean"])
        extra = f", par_diff={diff_par:.5f} K"
        assert diff_par < 1e-3, f"{label}: parallel diff {diff_par} K too large"

    print(
        f"  {label:16s}: Tmean={stats['t_mean']:.4f} (ex {t_mean_exact:.4f}, err {err_mean:.4f} K), "
        f"Ttip={stats['t_min']:.4f} (ex {t_tip_exact:.4f}, err {err_tip:.4f} K), "
        f"maxProfErr={max_prof_err:.4f} K, bal={bal:.4f}%{extra}"
    )
    assert err_mean < 0.05, f"{label}: mean T error {err_mean} K too large"
    assert err_tip < 0.10, f"{label}: tip T error {err_tip} K too large"
    assert err_base < 0.05, f"{label}: base cell T error {err_base} K too large"
    assert max_prof_err < 0.10, f"{label}: profile error {max_prof_err} K too large"
    assert bal < 0.05, f"{label}: energy imbalance {bal}%"
    return stats


def check_baffle(case: Path) -> None:
    stats = parse_last_shell_line(case / "log.foamMultiRun", "baffle")
    area = 0.01 * 0.01
    r_left = 0.005 / 10.0 + 0.0075 / KF + 0.002 / (2.0 * 0.02)
    r_right = 0.0075 / KF + 0.002 / (2.0 * 0.02)
    q_shell = 0.02
    ts_exact = (350.0 / r_left + 300.0 / r_right + q_shell / area) / (1.0 / r_left + 1.0 / r_right)
    q1_exact = area * (ts_exact - 350.0) / r_left
    q2_exact = area * (ts_exact - 300.0) / r_right

    err_ts = abs(stats["t_mean"] - ts_exact)
    err_q1 = abs(stats["q1"] - q1_exact) / abs(q_shell) * 100.0
    err_q2 = abs(stats["q2"] - q2_exact) / abs(q_shell) * 100.0
    bal = abs(stats["q_src"] - (stats["q1"] + stats["q2"])) / abs(q_shell) * 100.0

    print(
        f"  {'baffle_internal':16s}: Ts={stats['t_mean']:.4f} (ex {ts_exact:.4f}, err {err_ts:.4f} K), "
        f"Q1={stats['q1']:.6f} (ex {q1_exact:.6f}), Q2={stats['q2']:.6f} (ex {q2_exact:.6f}), "
        f"bal={bal:.4f}%"
    )
    assert err_ts < 0.05, f"baffle Ts error {err_ts} K too large"
    assert err_q1 < 0.2 and err_q2 < 0.2, f"baffle flux error too large ({err_q1}%, {err_q2}%)"
    assert bal < 0.05, f"baffle energy imbalance {bal}%"


def check_transient(case: Path) -> None:
    t100 = read_iofield(case / "100" / "shellT_plate")[0]
    t200 = read_iofield(case / "200" / "shellT_plate")[0]
    d, rho, cv, k, h, q, ta = 0.002, 2700.0, 900.0, 200.0, 50.0, 2000.0, 300.0
    h_eff = 1.0 / (1.0 / h + 0.5 * d / k)
    c_surf = d * rho * cv
    tau = c_surf / h_eff
    t100_ex = ta + (q / h_eff) * (1.0 - math.exp(-100.0 / tau))
    t200_ex = ta + (t100_ex - ta) * math.exp(-100.0 / tau)

    err100 = abs(t100 - t100_ex) / (t100_ex - ta) * 100.0
    err200 = abs(t200 - t200_ex) / (t200_ex - ta) * 100.0
    print(
        f"  {'transient_shell':16s}: T(100)={t100:.4f} (ex {t100_ex:.4f}, err {err100:.3f}%), "
        f"T(200)={t200:.4f} (ex {t200_ex:.4f}, err {err200:.3f}%)"
    )
    assert err100 < 0.5, f"transient shell T(100) error {err100}% too large"
    assert err200 < 1.0, f"transient shell T(200) error {err200}% too large"


def main() -> int:
    print("shellConduction verification:")
    ref = check_fin(ROOT / "fin_patch", "fin_patch")
    check_fin(ROOT / "fin_par2", "fin_par2", serial_ref=ref)
    check_baffle(ROOT / "baffle_internal")
    check_transient(ROOT / "transient_shell")
    print("PASS: all 4 thin-shell conduction cases verified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
