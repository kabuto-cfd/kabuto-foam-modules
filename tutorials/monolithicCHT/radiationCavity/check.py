#!/usr/bin/env python3
"""Verify analytical Stefan-Boltzmann & energy conservation for radiationCavity."""
import math
import re
import sys
from pathlib import Path

from makeCase import CP, EPS, KS, MU, PR, TL, TR

SIGMA = 5.670374419e-8


def exact_parallel_plates():
    """Exact 1-D solid + transparent cavity (conduction + radiation in parallel)."""
    kf = MU * CP / PR
    ls = 0.01
    lf = 0.01
    eps_eff = 1.0 / (1.0 / EPS + 1.0 / EPS - 1.0)

    # Solve (ks/ls)*(TL - Ti) = (kf/lf)*(Ti - TR) + eps_eff*sigma*(Ti^4 - TR^4)
    lo, hi = TR, TL
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lhs = (KS / ls) * (TL - mid)
        rhs = (kf / lf) * (mid - TR) + eps_eff * SIGMA * (mid**4 - TR**4)
        if lhs > rhs:
            lo = mid
        else:
            hi = mid
    Ti = 0.5 * (lo + hi)
    q_cond = (kf / lf) * (Ti - TR)
    q_rad = eps_eff * SIGMA * (Ti**4 - TR**4)
    return Ti, q_cond + q_rad, q_rad, q_cond


def last_flux(dat: Path, patch: str) -> float:
    for line in reversed(dat.read_text().splitlines()):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        cols = s.split()
        if len(cols) >= 5 and cols[1] == patch:
            return float(cols[4])
    raise RuntimeError(f"Patch {patch} not found in {dat}")


def last_scalar(dat: Path) -> float:
    for line in reversed(dat.read_text().splitlines()):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        return float(s.split()[-1])
    raise RuntimeError(f"No data in {dat}")


def iface_temp(case_dir: Path, time_name: str) -> float:
    txt = (case_dir / time_name / "fluid/T").read_text()
    m = re.search(r"fluid_to_solid\s*\{[^}]*value\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(\n(.*?)\n\)", txt, re.S)
    if m:
        vals = [float(x) for x in m.group(1).split()]
        return sum(vals) / len(vals)
    m2 = re.search(r"fluid_to_solid\s*\{[^}]*value\s+uniform\s+([0-9eE.+-]+)", txt)
    if m2:
        return float(m2.group(1))
    raise RuntimeError("fluid_to_solid T not found")


def main() -> int:
    case_dir = Path(sys.argv[1])
    kind = sys.argv[2]

    wf = case_dir / "postProcessing/wallFlux/0/wallHeatFlux.dat"
    qr_if_dat = case_dir / "postProcessing/fluid/qrIfaceSum/0/surfaceFieldValue.dat"
    qr_r_dat = case_dir / "postProcessing/fluid/qrRightSum/0/surfaceFieldValue.dat"

    Q_left = last_flux(wf, "leftWall")
    Q_right = last_flux(wf, "rightWall")
    Q_rad_if = last_scalar(qr_if_dat)
    Q_rad_right = last_scalar(qr_r_dat)

    # OpenFOAM wallHeatFlux on region0 automatically includes mirrored qr,
    # so Q_left (>0 into domain) and Q_right (<0 out of domain) are total W.
    Q_out = -Q_right
    bal = abs(Q_left - Q_out) / max(abs(Q_left), 1e-12) * 100.0

    if kind in ("fvDOM", "fvDOM_par2"):
        area = 0.01 * 0.01
        Ti_exact, q_tot_exact, q_rad_exact, _ = exact_parallel_plates()
        q_tot = Q_left / area
        q_rad = -Q_rad_if / area
        Ti = iface_temp(case_dir, "40")
        err_q = abs(q_tot - q_tot_exact) / q_tot_exact * 100.0
        err_rad = abs(q_rad - q_rad_exact) / q_rad_exact * 100.0
        err_T = abs(Ti - Ti_exact)
        print(
            f"{kind:10s}: q_tot={q_tot:.2f} (exact {q_tot_exact:.2f}, err {err_q:.2f}%), "
            f"q_rad={q_rad:.2f} (exact {q_rad_exact:.2f}, err {err_rad:.2f}%), "
            f"Ti={Ti:.3f} K (exact {Ti_exact:.3f} K, err {err_T:.3f} K), bal={bal:.3f}%"
        )
        # fvDOM discrete quadrature has ~1-2% angular discretization error on 4x8 rays
        assert err_q < 2.5, f"q_tot error too large: {err_q}%"
        assert err_T < 0.25, f"Ti error too large: {err_T} K"
        assert bal < 0.2, f"energy balance error too large: {bal}%"
    elif kind == "viewFactor":
        # 3D closed box: solid hot floor + cold top + ambient-cooled side walls.
        Q_sides = last_flux(wf, "sides")
        Q_out_3d = -(Q_right + Q_sides)
        bal_3d = abs(Q_left - Q_out_3d) / max(abs(Q_left), 1e-12) * 100.0
        area = 0.10 * 0.10
        Ti = iface_temp(case_dir, "60")
        q_tot = Q_left / area
        q_rad = -Q_rad_if / area
        print(
            f"{kind:10s}: Q_left={Q_left:.4f} W, Q_out={Q_out_3d:.4f} W (bal={bal_3d:.3f}%), "
            f"q_rad={q_rad:.2f} W/m2, q_tot={q_tot:.2f} W/m2, Ti={Ti:.3f} K"
        )
        assert q_rad > 1000.0, f"expected strong S2S radiative flux, got {q_rad}"
        assert bal_3d < 2.0, f"viewFactor energy balance error too large: {bal_3d}%"
        assert 590.0 < Ti < 600.0, f"unexpected Ti={Ti}"
    elif kind == "P1":
        area = 0.01 * 0.01
        Ti = iface_temp(case_dir, "40")
        q_tot = Q_left / area
        q_rad = -Q_rad_if / area
        print(
            f"{kind:10s}: Q_left={Q_left:.5f} W, Q_out={Q_out:.5f} W (bal={bal:.3f}%), "
            f"q_rad={q_rad:.2f} W/m2, q_tot={q_tot:.2f} W/m2, Ti={Ti:.3f} K"
        )
        assert q_rad > 1000.0, f"expected strong P1 radiative flux, got {q_rad}"
        assert bal < 0.5, f"P1 energy balance error too large: {bal}%"
        assert 590.0 < Ti < 600.0, f"unexpected Ti={Ti}"
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
