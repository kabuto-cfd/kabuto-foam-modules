#!/usr/bin/env python3
# Copyright (C) 2026 Kabuto CFD. GPL-3.0-or-later
"""compare_fields.py <time folder> <time folder>: the ascii cell fields of two runs of the same case. Prints the largest
difference of each field over its largest value; exit status 1 above TOLERANCE, or if the fields are not the same ones.
Two processors of different makes round differently, so equal files are said but not asked for."""
import re
import sys
from pathlib import Path

FIELDS = ("U", "p", "k", "epsilon", "nut")
TOLERANCE = 1e-5


def values(path):
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\((.*?)\n\)\s*;", path.read_text(), re.S)
    if not m:
        sys.exit(f"{path}: no ascii cell values")
    numbers = [float(x) for x in re.sub(r"[()]", " ", m[2]).split()]
    if not numbers or len(numbers) % int(m[1]):
        sys.exit(f"{path}: {len(numbers)} numbers for {m[1]} cells")
    return numbers


def main():
    a, b = Path(sys.argv[1]), Path(sys.argv[2])
    worst = 0.0
    for f in FIELDS:
        x, y = values(a / f), values(b / f)
        if len(x) != len(y):
            sys.exit(f"{f}: {len(x)} numbers against {len(y)}")
        largest = max(map(abs, x))
        off = max(abs(p - q) for p, q in zip(x, y)) / largest if largest else float("inf")
        if not off < float("inf"):   # nan too
            sys.exit(f"{f}: not finite")
        same = (a / f).read_bytes() == (b / f).read_bytes()
        print(f"{f:8s} {len(x):7d} numbers, largest difference {off:.1e} of the largest value" + (", the same file" if same else ""))
        worst = max(worst, off)
    if worst > TOLERANCE:
        sys.exit(f"the fields differ by {worst:.1e}, more than {TOLERANCE:.0e}")


if __name__ == "__main__":
    main()
