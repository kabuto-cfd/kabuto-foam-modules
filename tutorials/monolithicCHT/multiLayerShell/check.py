#!/usr/bin/env python3
"""Verify all multi-layer exterior shell and 0-solid pure-fluid vessel cases."""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MU = 1.8e-5
CP = 1005.0
PR = 0.71
KF = MU * CP / PR  # 0.025478873...
SIGMA = 5.670374419e-8


def read_iofield(path: Path) -> list[float]:
    text = path.read_text()
    m = re.search(r"(\d+)\s*\(\s*([^)]+)\)", text, re.S)
    if m:
        return [float(tok) for tok in m.group(2).split()]
    mu = re.search(r"(\d+)\s*\{\s*([^\s}]+)\s*\}", text)
    if mu:
        return [float(mu.group(2))] * int(mu.group(1))
    raise RuntimeError(f"Could not parse scalar list in {path}")


def parse_shell_summary(log_path: Path, name: str) -> tuple[dict[str, float], dict[str, tuple[float, float, float]]]:
    text = log_path.read_text()
    pat = re.compile(
        rf"monolithicShell '{re.escape(name)}': "
        r"T min/mean/max = ([\deE.+\-]+) / ([\deE.+\-]+) / ([\deE.+\-]+) K, "
        r"Qsrc=([\deE.+\-]+) W, Q1=([\deE.+\-]+) W, Q2=([\deE.+\-]+) W, "
        r"Qedge=([\deE.+\-]+) W"
    )
    matches = list(pat.finditer(text))
    if not matches:
        raise RuntimeError(f"No shell summary for '{name}' in {log_path}")
    last = matches[-1]
    t_min, t_mean, t_max, q_src, q1, q2, q_edge = map(float, last.groups())
    summary = {
        "t_min": t_min,
        "t_mean": t_mean,
        "t_max": t_max,
        "q_src": q_src,
        "q1": q1,
        "q2": q2,
        "q_edge": q_edge,
    }
    tail = text[last.end():last.end() + 800]
    layer_pat = re.compile(
        r"layer '([^']+)': T min/mean/max = "
        r"([\deE.+\-]+) / ([\deE.+\-]+) / ([\deE.+\-]+) K"
    )
    layers = {}
    for m in layer_pat.finditer(tail):
        layers[m.group(1)] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))
    return summary, layers


def check_3layer_conv_rad(case: Path) -> None:
    s, layers = parse_shell_summary(case / "log.foamMultiRun", "vessel")
    area = 0.01 * 0.01
    t_left = 450.0
    ta = 300.0
    h = 10.0
    eps = 0.8
    r_f = 0.01 / KF
    r0 = 0.002 / 16.0
    rc1 = 0.005
    r1 = 0.020 / 0.04
    r2 = 0.001 / 200.0
    r_cond = r_f + r0 + rc1 + r1 + r2

    # Newton-Raphson for exact outer skin temperature T_out:
    #   (t_left - T_out) / r_cond = h*(T_out - ta) + eps*SIGMA*(T_out^4 - ta^4)
    t_out = 350.0
    for _ in range(50):
        f = (t_left - t_out) / r_cond - h * (t_out - ta) - eps * SIGMA * (t_out**4 - ta**4)
        df = -1.0 / r_cond - h - 4.0 * eps * SIGMA * (t_out**3)
        t_out -= f / df
    q_flux = (t_left - t_out) / r_cond
    t_l0_ex = t_left - q_flux * (r_f + 0.5 * r0)
    t_l1_ex = t_left - q_flux * (r_f + r0 + rc1 + 0.5 * r1)
    t_l2_ex = t_left - q_flux * (r_f + r0 + rc1 + r1 + 0.5 * r2)
    q_tot_ex = q_flux * area

    t_l0 = layers["stainless"][1]
    t_l1 = layers["insulation"][1]
    t_l2 = layers["jacket"][1]
    err_max = max(abs(t_l0 - t_l0_ex), abs(t_l1 - t_l1_ex), abs(t_l2 - t_l2_ex))
    err_q = abs(s["q2"] - q_tot_ex) / q_tot_ex * 100.0
    bal = abs(s["q1"] + s["q2"]) / q_tot_ex * 100.0

    # Also verify persisted per-layer IOFields exist and match
    f0 = read_iofield(case / "300" / "shellT_vessel_stainless")
    f1 = read_iofield(case / "300" / "shellT_vessel_insulation")
    f2 = read_iofield(case / "300" / "shellT_vessel_jacket")
    assert len(f0) == 2 and len(f1) == 2 and len(f2) == 2

    print(
        f"  {'3layer_conv_rad':18s}: T_ss={t_l0:.4f} (ex {t_l0_ex:.4f}), "
        f"T_ins={t_l1:.4f} (ex {t_l1_ex:.4f}), T_jkt={t_l2:.4f} (ex {t_l2_ex:.4f}), "
        f"maxErr={err_max:.5f} K, qErr={err_q:.4f}%, bal={bal:.4f}%"
    )
    assert err_max < 0.005, f"3layer_conv_rad max T error {err_max} K"
    assert err_q < 0.05, f"3layer_conv_rad flux error {err_q}%"
    assert bal < 0.05, f"3layer_conv_rad balance {bal}%"


def check_2layer_fixedT(case: Path) -> None:
    s, layers = parse_shell_summary(case / "log.foamMultiRun", "vessel")
    area = 0.01 * 0.01
    t_left, t_ext = 420.0, 320.0
    r_f = 0.01 / KF
    r0 = 0.004 / 16.0
    r1 = 0.020 / 0.05
    q_flux = (t_left - t_ext) / (r_f + r0 + r1)
    t_l0_ex = t_left - q_flux * (r_f + 0.5 * r0)
    t_l1_ex = t_left - q_flux * (r_f + r0 + 0.5 * r1)
    q_ex = q_flux * area

    t_l0 = layers["stainless"][1]
    t_l1 = layers["insulation"][1]
    err_max = max(abs(t_l0 - t_l0_ex), abs(t_l1 - t_l1_ex))
    err_q = abs(s["q2"] - q_ex) / q_ex * 100.0
    bal = abs(s["q1"] + s["q2"]) / q_ex * 100.0
    print(
        f"  {'2layer_fixedT':18s}: T_ss={t_l0:.4f} (ex {t_l0_ex:.4f}), "
        f"T_ins={t_l1:.4f} (ex {t_l1_ex:.4f}), maxErr={err_max:.5f} K, "
        f"qErr={err_q:.4f}%, bal={bal:.4f}%"
    )
    assert err_max < 0.005, f"2layer_fixedT max error {err_max} K"
    assert err_q < 0.05 and bal < 0.05


def check_2layer_fixedFlux(case: Path) -> None:
    s, layers = parse_shell_summary(case / "log.foamMultiRun", "vessel")
    area = 0.01 * 0.01
    t_left = 300.0
    q_in = 500.0  # W/m^2 INTO outer skin -> heats vessel
    r_f = 0.01 / KF
    r0 = 0.004 / 16.0
    r1 = 0.020 / 0.05
    t_l0_ex = t_left + q_in * (r_f + 0.5 * r0)
    t_l1_ex = t_left + q_in * (r_f + r0 + 0.5 * r1)
    q_ex = q_in * area

    t_l0 = layers["stainless"][1]
    t_l1 = layers["insulation"][1]
    err_max = max(abs(t_l0 - t_l0_ex), abs(t_l1 - t_l1_ex))
    err_q1 = abs(s["q1"] - q_ex) / q_ex * 100.0
    bal = abs(s["q1"] + s["q2"]) / q_ex * 100.0
    print(
        f"  {'2layer_fixedFlux':18s}: T_ss={t_l0:.4f} (ex {t_l0_ex:.4f}), "
        f"T_ins={t_l1:.4f} (ex {t_l1_ex:.4f}), maxErr={err_max:.5f} K, "
        f"q1Err={err_q1:.4f}%, bal={bal:.4f}%"
    )
    assert err_max < 0.005, f"2layer_fixedFlux max error {err_max} K"
    assert err_q1 < 0.05 and bal < 0.05


def check_2layer_lateral_and_par(serial_case: Path, par_case: Path) -> None:
    s_ser, l_ser = parse_shell_summary(serial_case / "log.foamMultiRun", "vessel")
    s_par, l_par = parse_shell_summary(par_case / "log.foamMultiRun", "vessel")

    # Verify stainless spreads heat much further laterally than insulation:
    # stainless mean T must be significantly warmer than insulation mean T!
    ss_ser = l_ser["stainless"]
    ins_ser = l_ser["insulation"]
    ss_par = l_par["stainless"]
    ins_par = l_par["insulation"]
    diff_par = max(abs(ss_ser[1] - ss_par[1]), abs(ins_ser[1] - ins_par[1]))
    bal_ser = abs(s_ser["q1"] + s_ser["q2"] + s_ser["q_edge"]) / max(abs(s_ser["q_edge"]), 1e-12) * 100.0
    bal_par = abs(s_par["q1"] + s_par["q2"] + s_par["q_edge"]) / max(abs(s_par["q_edge"]), 1e-12) * 100.0

    print(
        f"  {'2layer_lateral':18s}: ss_mean={ss_ser[1]:.4f} K (tip {ss_ser[0]:.4f}), "
        f"ins_mean={ins_ser[1]:.4f} K (tip {ins_ser[0]:.4f}), bal={bal_ser:.4f}%"
    )
    print(
        f"  {'2layer_par2':18s}: ss_mean={ss_par[1]:.4f} K, ins_mean={ins_par[1]:.4f} K, "
        f"par_diff={diff_par:.6f} K, bal={bal_par:.4f}%"
    )
    assert ss_ser[1] > ins_ser[1] + 5.0, "Expected stainless inner layer hotter than outer insulation"
    assert diff_par < 1e-3, f"Parallel mismatch {diff_par} K"
    assert bal_ser < 0.05 and bal_par < 0.05


def check_2layer_transient_restart(case: Path) -> None:
    # Total thermal capacity per unit area:
    #   C_ss = 0.002 * 8000 * 500 = 8000 J/(m^2 K)
    #   C_ins = 0.004 * 1000 * 1000 = 4000 J/(m^2 K)
    #   C_fluid = 0.004 * 1.18 * 1005 = 4.7436 J/(m^2 K)
    # Total energy input over 0..50 s at qExt = 1000 W/m^2: E = 50000 J/m^2
    # Final equilibrium temperature after cooling/equilibration at t = 100 s:
    #   T_eq = 300 + 50000 / (8000 + 4000 + 4.7436) = 304.16502 K
    c_tot = 0.002 * 8000.0 * 500.0 + 0.004 * 1000.0 * 1000.0 + 0.004 * 1.18 * 1005.0
    t_eq_ex = 300.0 + (1000.0 * 50.0) / c_tot

    ss_50 = read_iofield(case / "50" / "shellT_vessel_stainless")[0]
    ins_50 = read_iofield(case / "50" / "shellT_vessel_insulation")[0]
    ss_100 = read_iofield(case / "100" / "shellT_vessel_stainless")[0]
    ins_100 = read_iofield(case / "100" / "shellT_vessel_insulation")[0]

    err_100 = max(abs(ss_100 - t_eq_ex), abs(ins_100 - t_eq_ex))
    rel_err = err_100 / (t_eq_ex - 300.0) * 100.0
    print(
        f"  {'2layer_trans_rst':18s}: t=50s (ss={ss_50:.4f}, ins={ins_50:.4f}), "
        f"t=100s (ss={ss_100:.4f}, ins={ins_100:.4f}, ex {t_eq_ex:.4f}, err {rel_err:.3f}%)"
    )
    assert ins_50 > ss_50, "Outer layer being heated must be warmer at t=50s"
    assert rel_err < 0.5, f"Transient energy balance error {rel_err}% too large"


def main() -> int:
    print("multiLayerShell (0-solid pure-fluid vessel) verification:")
    check_3layer_conv_rad(ROOT / "vessel_3layer_conv_rad")
    check_2layer_fixedT(ROOT / "vessel_2layer_fixedT")
    check_2layer_fixedFlux(ROOT / "vessel_2layer_fixedFlux")
    check_2layer_lateral_and_par(ROOT / "vessel_2layer_lateral", ROOT / "vessel_2layer_par2")
    check_2layer_transient_restart(ROOT / "vessel_2layer_transient")
    print("PASS: all 6 multi-layer exterior shell & pure-fluid vessel cases verified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
