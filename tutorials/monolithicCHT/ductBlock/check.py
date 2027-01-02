#!/usr/bin/env python3
"""Verify 3-D ductBlock serial, MPI parallel (interface-crossing), and restart results."""
import re
import sys
from pathlib import Path

from makeCase import Q_WATT, TIN


def read_last_val(path: Path) -> float:
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    return float(lines[-1].split()[-1])


def read_latest_fo(case_dir: Path, fo_name: str, region: str = "") -> float:
    base = case_dir / "postProcessing"
    if region:
        base = base / region
    base = base / fo_name
    times = sorted(
        (float(p.name), p) for p in base.iterdir() if p.is_dir()
    )
    dat = next(times[-1][1].glob("*.dat"))
    return read_last_val(dat)


def main() -> int:
    d_ser, d_par, d_rst = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])

    # Verify single-mesh T and U written at t=150 for both serial and reconstructed parallel
    for label, d in [("serial", d_ser), ("parallel", d_par), ("restart", d_rst)]:
        for fld in ("150/T", "150/U"):
            if not (d / fld).is_file():
                print(f"FAIL: missing {d / fld} in {label}")
                return 1

    # Verify processor-crossing solid-fluid faces were actually exercised in parallel
    par_log = (d_par / "log.foamMultiRun").read_text(encoding="utf-8")
    m = re.search(r"and\s+(\d+)\s+processor-crossing solid-fluid faces", par_log)
    n_proc_iface = int(m.group(1)) if m else 0
    if n_proc_iface <= 0:
        print(f"FAIL: expected processor-crossing solid-fluid faces > 0, got {n_proc_iface}")
        return 1

    T_ser = read_latest_fo(d_ser, "T_mean_solid")
    h_in = read_latest_fo(d_ser, "heat_inlet", "fluid")
    h_out = read_latest_fo(d_ser, "heat_outlet", "fluid")
    Q_carried = h_in + h_out
    bal_ser_pct = abs(Q_carried - Q_WATT) / Q_WATT * 100.0
    Rth_ser = (T_ser - TIN) / Q_WATT

    T_par = read_latest_fo(d_par, "T_mean_solid")
    Rth_par = (T_par - TIN) / Q_WATT
    par_diff_pct = abs(Rth_par - Rth_ser) / Rth_ser * 100.0

    T_rst = read_latest_fo(d_rst, "T_mean_solid")
    Rth_rst = (T_rst - TIN) / Q_WATT
    rst_diff_pct = abs(Rth_rst - Rth_ser) / Rth_ser * 100.0

    print(
        f"serial:   T_mean={T_ser:.4f} K, Rth={Rth_ser:.4f} K/W, "
        f"Q_carried={Q_carried:.4f} W (bal {bal_ser_pct:.3f}%)"
    )
    print(
        f"parallel: T_mean={T_par:.4f} K, Rth={Rth_par:.4f} K/W, "
        f"proc_iface_faces={n_proc_iface}, diff={par_diff_pct:.4f}%"
    )
    print(
        f"restart:  T_mean={T_rst:.4f} K, Rth={Rth_rst:.4f} K/W, "
        f"diff={rst_diff_pct:.5f}%"
    )

    if bal_ser_pct > 1.0 or par_diff_pct > 0.1 or rst_diff_pct > 0.05:
        print("FAIL: ductBlock verification threshold exceeded")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
