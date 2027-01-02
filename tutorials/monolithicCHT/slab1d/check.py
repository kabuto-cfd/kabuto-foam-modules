#!/usr/bin/env python3
"""Verify 1-D composite slab monolithic CHT solutions against analytical values."""
import re
import sys
from pathlib import Path

from makeCase import (
    CASES,
    CP,
    MU,
    PR,
    TL,
    TR,
    TWO_KA,
    TWO_KB,
    TWO_KF,
    TWO_LA,
    TWO_LB,
    TWO_LF,
)


def read_last_val(path: Path) -> float:
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    return float(lines[-1].split()[-1])


def main() -> int:
    case_dir = Path(sys.argv[1])
    kind = sys.argv[2]
    label = sys.argv[3] if len(sys.argv) > 3 else kind
    cfg = CASES[kind]

    if cfg["mode"] == "two_solid":
        r_tot = TWO_LA / TWO_KA + TWO_LB / TWO_KB + TWO_LF / TWO_KF
        q_exact = (TL - TR) / r_tot
        Ti_exact = TR + q_exact * (TWO_LF / TWO_KF)
    else:
        kappa_s = cfg["kappa"]
        rc = cfg["Rc"]
        kappa_f = MU * CP / PR
        Ls, Lf = 0.01, 0.01
        q_exact = (TL - TR) / (Ls / kappa_s + Lf / kappa_f + rc)
        Ti_exact = TR + q_exact * (Lf / kappa_f)

    qL = read_last_val(case_dir / "postProcessing/qLeft/0/surfaceFieldValue.dat")
    qR = read_last_val(case_dir / "postProcessing/qRight/0/surfaceFieldValue.dat")

    t_text = (case_dir / "20/fluid/T").read_text(encoding="utf-8")
    m = re.search(r"fluid_to_solid\s*\{[^}]*value\s+uniform\s+([0-9.eE+-]+)", t_text, re.S)
    if not m:
        print(f"FAIL {label}: fluid_to_solid uniform value not found in 20/fluid/T")
        return 1
    Ti_num = float(m.group(1))

    q_err_pct = abs(qL - q_exact) / q_exact * 100.0
    bal_pct = abs(qL + qR) / q_exact * 100.0
    Ti_err = abs(Ti_num - Ti_exact)

    print(
        f"{label}: q={qL:.6f} (exact {q_exact:.6f}, err {q_err_pct:.5f}%), "
        f"bal={bal_pct:.5f}%, Ti={Ti_num:.6f} K (exact {Ti_exact:.6f} K, err {Ti_err:.6f} K)"
    )

    if q_err_pct > 0.01 or bal_pct > 0.01 or Ti_err > 1e-4:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
