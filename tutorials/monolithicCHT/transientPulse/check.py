#!/usr/bin/env python3
"""Verify analytical lumped-capacitance Q(t) pulse and semi-infinite effusivity."""
import math
import re
import sys
from pathlib import Path

from makeCase import CP, CV_S, H_EXT, MU, PR, Q_PULSE, RHO_S, TA


def exact_lumped(t_peak: float, t_end: float):
    area = 0.01 * 0.01
    vol_s = 0.01 * area
    kf = MU * CP / PR
    C_tot = RHO_S * CV_S * vol_s
    G_tot = (H_EXT + kf / 0.01) * area
    tau = C_tot / G_tot
    dT_ss = Q_PULSE / G_tot
    T_peak = TA + dT_ss * (1.0 - math.exp(-t_peak / tau))
    T_end = TA + (T_peak - TA) * math.exp(-(t_end - t_peak) / tau)
    return T_peak, T_end, tau


def read_series(case_dir: Path) -> dict[float, float]:
    out = {}
    root = case_dir / "postProcessing/T_mean_solid"
    for p in sorted(root.glob("*/volFieldValue.dat")):
        for line in p.read_text().splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            cols = s.split()
            out[float(cols[0])] = float(cols[-1])
    return out


def main() -> int:
    case_dir = Path(sys.argv[1])
    kind = sys.argv[2]

    if kind == "contact_effusivity":
        e_s = math.sqrt(10.0 * 1e6)
        e_f = math.sqrt(1.0 * 1e6)
        Ti_exact = (e_s * 400.0 + e_f * 300.0) / (e_s + e_f)
        txt = (case_dir / "4/fluid/T").read_text()
        m = re.search(r"fluid_to_solid\s*\{[^}]*value\s+uniform\s+([0-9eE.+-]+)", txt)
        if m:
            Ti = float(m.group(1))
        else:
            m2 = re.search(
                r"fluid_to_solid\s*\{[^}]*value\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(\n(.*?)\n\)",
                txt,
                re.S,
            )
            vs = [float(x) for x in m2.group(1).split()]
            Ti = sum(vs) / len(vs)
        err = abs(Ti - Ti_exact)
        print(f"{kind:20s}: Ti={Ti:.4f} K (exact {Ti_exact:.4f} K, err={err:.4f} K)")
        assert err < 0.25, f"effusivity Ti error too large: {err} K"
        return 0

    T_peak_ex, T_end_ex, tau = exact_lumped(200.0, 400.0)
    data = read_series(case_dir)
    T_peak = data[200.0]
    T_end = data[400.0]
    err_peak = abs(T_peak - T_peak_ex) / (T_peak_ex - TA) * 100.0
    err_end = abs(T_end - T_end_ex) / (T_end_ex - TA) * 100.0
    print(
        f"{kind:20s}: T(200)={T_peak:.4f} K (exact {T_peak_ex:.4f}, err {err_peak:.3f}%), "
        f"T(400)={T_end:.4f} K (exact {T_end_ex:.4f}, err {err_end:.3f}%), tau={tau:.1f}s"
    )
    tol_peak = 0.05 if kind == "pulse_backward" else 0.5
    tol_end = 1.0 if kind == "pulse_backward" else 0.5
    assert err_peak < tol_peak, f"{kind} peak error too large: {err_peak}%"
    assert err_end < tol_end, f"{kind} cooldown error too large: {err_end}%"
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
