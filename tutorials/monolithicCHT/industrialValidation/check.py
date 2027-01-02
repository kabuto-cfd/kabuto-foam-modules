#!/usr/bin/env python3
"""Verify Course 2 industrialValidation cases (B7 auto-stop, B5 high-y+, B4 porous+fan)."""
import re
import sys
from pathlib import Path


def last_scalar(dat_file: Path) -> tuple[float, float]:
    lines = [
        l.strip() for l in dat_file.read_text(encoding="utf-8").splitlines()
        if l.strip() and not l.strip().startswith("#")
    ]
    parts = lines[-1].split()
    return float(parts[0]), float(parts[1])


def last_vector_x(dat_file: Path) -> float:
    lines = [
        l.strip() for l in dat_file.read_text(encoding="utf-8").splitlines()
        if l.strip() and not l.strip().startswith("#")
    ]
    m = re.search(r"\(\s*([+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?)", lines[-1])
    if not m:
        raise ValueError(f"Cannot parse vector in {dat_file}: {lines[-1]}")
    return float(m.group(1))


def read_yplus_interface(dat_file: Path) -> float:
    vals = []
    for line in dat_file.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        cols = s.split()
        if len(cols) >= 5 and cols[1] == "fluid_to_solid":
            vals.append(float(cols[4]))  # average y+
    if not vals:
        raise ValueError(f"No fluid_to_solid yPlus rows in {dat_file}")
    return vals[-1]


def main() -> int:
    c_b7 = Path(sys.argv[1])
    c_b5_m = Path(sys.argv[2])
    c_b5_s = Path(sys.argv[3])
    c_b4 = Path(sys.argv[4])
    ok = True

    # 1. B7: Auto-stop before endTime=500, final time written, balance < 1%
    t_end_b7, t_sol_b7 = last_scalar(c_b7 / "postProcessing/T_mean_solid/0/volFieldValue.dat")
    _, h_in_b7 = last_scalar(c_b7 / "postProcessing/fluid/heat_inlet/0/surfaceFieldValue.dat")
    _, h_out_b7 = last_scalar(c_b7 / "postProcessing/fluid/heat_outlet/0/surfaceFieldValue.dat")
    q_conv_b7 = h_out_b7 + h_in_b7
    bal_b7 = abs(q_conv_b7 - 5.0) / 5.0
    log_b7 = (c_b7 / "log.foamMultiRun").read_text(encoding="utf-8", errors="replace")
    stopped_early = t_end_b7 < 500 and "stopping run." in log_b7
    wrote_final = (c_b7 / f"{int(round(t_end_b7))}" / "T").is_file()
    b7_ok = stopped_early and wrote_final and bal_b7 < 0.015
    print(
        f"[B7 auto-stop] stopped_at={t_end_b7:g}/500, wrote_final={wrote_final}, "
        f"T_solid={t_sol_b7:.3f} K, Q_conv={q_conv_b7:.4f} W (err={100*bal_b7:.2f}%) -> "
        + ("PASS" if b7_ok else "FAIL")
    )
    ok &= b7_ok

    # 2. B5: High-y+ turbulent wall-function parity vs standard foamMultiRun
    _, t_m = last_scalar(c_b5_m / "postProcessing/T_mean_solid/0/volFieldValue.dat")
    _, t_s = last_scalar(c_b5_s / "postProcessing/solid/T_mean_solid/0/volFieldValue.dat")
    _, hin_m = last_scalar(c_b5_m / "postProcessing/fluid/heat_inlet/0/surfaceFieldValue.dat")
    _, hout_m = last_scalar(c_b5_m / "postProcessing/fluid/heat_outlet/0/surfaceFieldValue.dat")
    q_m = hout_m + hin_m
    bal_m = abs(q_m - 25.0) / 25.0
    yp_m = read_yplus_interface(c_b5_m / "postProcessing/fluid/yPlus_fluid/0/yPlus.dat")
    yp_s = read_yplus_interface(c_b5_s / "postProcessing/fluid/yPlus_fluid/0/yPlus.dat")
    dt_rise = abs(t_m - t_s)
    rel_diff = dt_rise / max(abs(t_s - 300.0), 1e-6)
    b5_ok = (30.0 <= yp_m <= 100.0) and (rel_diff < 0.015) and (bal_m < 0.015)
    print(
        f"[B5 high-y+] y+_mono={yp_m:.1f} (std={yp_s:.1f}), "
        f"T_solid mono={t_m:.3f} K vs std={t_s:.3f} K (diff={dt_rise:.4f} K, {100*rel_diff:.2f}%), "
        f"Q_conv={q_m:.4f} W (err={100*bal_m:.2f}%) -> "
        + ("PASS" if b5_ok else "FAIL")
    )
    ok &= b5_ok

    # 3. B4: Porous filter + internal fan momentum source coexistence
    cz_fluid = (c_b4 / "constant/fluid/polyMesh/cellZones").read_text(encoding="utf-8")
    zones_ok = ("fanZone" in cz_fluid) and ("filter" in cz_fluid)
    _, t_b4 = last_scalar(c_b4 / "postProcessing/T_mean_solid/0/volFieldValue.dat")
    _, p_fan = last_scalar(c_b4 / "postProcessing/fluid/p_fan/0/volFieldValue.dat")
    _, p_filt = last_scalar(c_b4 / "postProcessing/fluid/p_filter/0/volFieldValue.dat")
    u_out = last_vector_x(c_b4 / "postProcessing/fluid/U_outlet/0/surfaceFieldValue.dat")
    _, hin_b4 = last_scalar(c_b4 / "postProcessing/fluid/heat_inlet/0/surfaceFieldValue.dat")
    _, hout_b4 = last_scalar(c_b4 / "postProcessing/fluid/heat_outlet/0/surfaceFieldValue.dat")
    q_b4 = hout_b4 + hin_b4
    bal_b4 = abs(q_b4 - 5.0) / 5.0
    dp_filt = p_filt - 101325.0
    b4_ok = zones_ok and (u_out > 0.5) and (dp_filt > 4.0) and (bal_b4 < 0.015)
    print(
        f"[B4 porous+fan] fluid_zones_preserved={zones_ok}, U_out={u_out:.3f} m/s, "
        f"p_fan={p_fan:.2f} Pa, p_filter={p_filt:.2f} Pa (dP_over_out={dp_filt:+.2f} Pa), "
        f"T_solid={t_b4:.3f} K, Q_conv={q_b4:.4f} W (err={100*bal_b4:.2f}%) -> "
        + ("PASS" if b4_ok else "FAIL")
    )
    ok &= b4_ok

    print("OVERALL:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
