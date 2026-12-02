"""Particles on the walls (patch defaultFaces) at the end: the damped run must have fewer, and must have
reported its y+ field.   check.py <plain case> <damped case> <time>"""
import re, sys
def on_walls(c, t):
    s = open(f"{c}/{t}/Lagrangian/cloud/face").read()
    m = re.search(r"\n(\d+)\s*\n\(", s)
    if m: k = int(m.group(1)); f = [int(v) for v in s[m.end():].split(None, k)[:k]]
    else:
        m = re.search(r"\n(\d+)\{(-?\d+)\}", s); f = [int(m.group(2))] * int(m.group(1)) if m else []
    b = open(f"{c}/constant/polyMesh/boundary").read()
    m = re.search(r"defaultFaces\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);", b); n, s0 = int(m.group(1)), int(m.group(2))
    return sum(1 for v in f if s0 <= v < s0 + n), len(f)
p, d, t = sys.argv[1], sys.argv[2], sys.argv[3]
(wp, np_), (wd, nd) = on_walls(p, t), on_walls(d, t)
logged = "nearWallTurbulentDispersion: f_v < 0.5 in" in open(f"{d}/log.foamRun").read()
print(f"on the walls at {t} s: turbulentDispersion {wp} (of {np_} in the domain), nearWallTurbulentDispersion {wd} (of {nd})")
print("y+ field reported:", logged)
ok = logged and wd < wp
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
