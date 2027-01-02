#!/usr/bin/env python3
# Copyright (C) 2026 Kabuto CFD. GPL-3.0-or-later
"""build.py --openfoam /opt/openfoam14 --modules $FOAM_USER_LIBBIN --modules-commit <commit> --out dist [--version 14.20261008.0]

Makes a wheel of the part of OpenFOAM-14 that a Kabuto Meshing case runs: the programs of PROGRAMS, the libraries they
need and those a case loads at run time (LOADED), found by following NEEDED entries, and the libraries of this
repository, whose commit is written into the wheel (SOURCES.txt). Every file is the installed package's own, unchanged. MPI comes from the `openmpi` package on PyPI.
Standard library only (and `readelf`)."""
import argparse
import base64
import datetime
import hashlib
import re
import subprocess
import sys
import zipfile
from pathlib import Path

PROGRAMS = ["foamRun", "foamMultiRun", "decomposePar", "reconstructPar", "potentialFoam", "checkMesh", "foamDictionary",
            "foamPostProcess", "splitMeshRegions", "createZones", "faceAgglomerate", "viewFactorsGen"]
MODULE_PROGRAMS = ["prepMonolithicCHT"]
MODULE_LIB_PATTERNS = ("libkabuto*.so", "libmonolithic*Solver.so", "libdiffusionExchangeSolver.so")
# loaded by name when a case runs, so no NEEDED entry leads to them: solver modules, the models of their transport,
# radiation, function objects, constraints; and this repository's libraries
LOADED = ["libincompressibleFluidSolver.so", "libfluidSolver.so", "libsolidSolver.so",
          "libincompressibleMomentumTransportModels.so", "libcompressibleMomentumTransportModels.so",
          "libfluidThermoThermophysicalTransportModels.so", "libsolidThermophysicalTransportModels.so",
          "libcoupledThermophysicalTransportModels.so", "libfluidThermophysicalModels.so", "libsolidThermo.so",
          "libthermophysicalProperties.so", "libradiationModels.so", "libfvModels.so", "libfvConstraints.so",
          "libfieldFunctionObjects.so", "libforces.so", "libsampling.so", "libscotchDecomp.so",
          "libutilityFunctionObjects.so", "libsolverFunctionObjects.so"]  # (`residuals`, `time`; `age`, `scalarTransport`)
OUTSIDE = {"libc.so.6", "libm.so.6", "libgcc_s.so.1", "libstdc++.so.6", "libz.so.1", "ld-linux-x86-64.so.2",
           "libmpi.so.40"}  # the system's, and MPI's


def needed(path):
    out = subprocess.run(["readelf", "-d", str(path)], capture_output=True, text=True, check=True).stdout
    return re.findall(r"NEEDED.*\[(.*?)\]", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--openfoam", type=Path, default=Path("/opt/openfoam14"))
    ap.add_argument("--modules", type=Path, help="the folder of this repository's built libraries")
    ap.add_argument("--modules-bin", type=Path, help="the folder of this repository's built utilities (default: sibling bin/ of --modules)")
    ap.add_argument("--modules-commit", default="", help="the commit of this repository they were built from (40 characters)")
    ap.add_argument("--package", default="20261008", help="the version of the openfoam14 package that is installed")
    ap.add_argument("--out", type=Path, default=Path("dist"))
    ap.add_argument("--version", default="14.20261008.0.dev0")
    ap.add_argument("--name", default="kabuto-cfd-runtime")
    a = ap.parse_args()
    if a.modules and not re.fullmatch(r"[0-9a-f]{40}", a.modules_commit):
        sys.exit("--modules needs --modules-commit: the full commit its libraries were built from")
    here = Path(__file__).resolve().parent
    plat = a.openfoam / "platforms/linux64GccDPInt32Opt"
    third = a.openfoam / "thirdparty/platforms/linux64GccDPInt32/lib/openmpi-system"
    mine = []
    if a.modules:
        seen_mine = set()
        for pat in MODULE_LIB_PATTERNS:
            for p in sorted(a.modules.glob(pat)):
                if p.name not in seen_mine:
                    seen_mine.add(p.name)
                    mine.append(p)
        mine.sort(key=lambda p: p.name)
    modules_bin = a.modules_bin or (a.modules.parent / "bin" if a.modules else None)
    mine_bins = []
    if a.modules and modules_bin and modules_bin.is_dir():
        for name in MODULE_PROGRAMS:
            cand = modules_bin / name
            if cand.is_file():
                mine_bins.append(cand)
            elif a.modules_bin:
                sys.exit(f"missing add-on program: {cand}")
    folders = [(plat / "lib/openmpi-system", "openmpi-system"), (plat / "lib", ""), (third, ""),
               (plat / "lib/dummy", "dummy")]
    libs, missing = {}, set()

    def take(name):
        if name in libs or name in OUTSIDE:
            return
        for folder, sub in folders:
            if (folder / name).is_file():
                libs[name] = ((folder / name).resolve(), f"{sub}/{name}" if sub else name)
                for n in needed(libs[name][0]):
                    take(n)
                return
        missing.add(name)

    for p in PROGRAMS:
        for n in needed(plat / "bin" / p):
            take(n)
    for n in LOADED + ["libmetisDecomp.so"]:
        take(n)
    for p in mine:
        for n in needed(p):
            take(n)
        libs[p.name] = (p, p.name)
    for p in mine_bins:
        for n in needed(p):
            take(n)
    if missing:
        sys.exit(f"not found: {', '.join(sorted(missing))}")

    tag = "py3-none-manylinux_2_38_x86_64"
    dist = a.name.replace("-", "_")  # (the module inside is kabuto_runtime)
    info = f"{dist}-{a.version}.dist-info"
    a.out.mkdir(parents=True, exist_ok=True)
    wheel = a.out / f"{dist}-{a.version}-{tag}.whl"
    records = []
    all_programs = list(PROGRAMS) + [p.name for p in mine_bins]
    with zipfile.ZipFile(wheel, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        def add(name, data, mode=0o644):
            zi = zipfile.ZipInfo(name, (2026, 1, 1, 0, 0, 0))
            zi.external_attr = (0o100000 | mode) << 16
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, data)
            digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
            records.append(f"{name},sha256={digest},{len(data)}")

        add("kabuto_runtime/__init__.py", (here / "kabuto_runtime/__init__.py").read_bytes())
        for p in PROGRAMS:
            add(f"kabuto_runtime/openfoam/bin/{p}", (plat / "bin" / p).read_bytes(), 0o755)
        for p in mine_bins:
            add(f"kabuto_runtime/openfoam/bin/{p.name}", p.read_bytes(), 0o755)
        for name, (src, to) in sorted(libs.items()):
            add(f"kabuto_runtime/openfoam/lib/{to}", src.read_bytes(), 0o755)
        for f in ("configDict", "cellModels"):
            add(f"kabuto_runtime/openfoam/etc/{f}", (a.openfoam / "etc" / f).read_bytes())
        for f in sorted((a.openfoam / "etc" / "caseDicts").rglob("*")):  # what `#includeFunc` and the like read; 0.05 MB packed
            if f.is_file():
                add(f"kabuto_runtime/openfoam/etc/{f.relative_to(a.openfoam / 'etc').as_posix()}", f.read_bytes())
        add("kabuto_runtime/openfoam/COPYING", (a.openfoam / "COPYING").read_bytes())
        for f in ("LICENSE_en.txt", "doc/CeCILL-C_V1-en.txt"):  # the first only points to the second, the licence's text
            found = list(a.openfoam.glob(f"thirdparty/scotch_*/{f}"))
            if len(found) != 1:
                sys.exit(f"thirdparty/scotch_*/{f}: {len(found)} found, one is needed (Scotch's licence goes with it)")
            add(f"kabuto_runtime/openfoam/scotch-{Path(f).name}", found[0].read_bytes())
        home = "https://github.com/kabuto-cfd/kabuto-foam-modules"
        release = f"{home}/releases/tag/openfoam14-runtime-{a.package}"
        scotch = ", ".join(sorted(d.name.replace("scotch_", "Scotch ") for d in a.openfoam.glob("thirdparty/scotch_*")))
        sources = (f"A modified work: a part of OpenFOAM-14, chosen and packed again by Kabuto CFD on {datetime.date.today()}, with add-on libraries\n"
                   f"and wrappers. The files of OpenFOAM-14 are the OpenFOAM Foundation's package {a.package} for Ubuntu 24.04, unchanged.\n"
                   f"Its complete source (OpenFOAM-14-{a.package}-source.tar.gz):\n  {release}\n"
                   f"{scotch} ({', '.join(sorted(n for n in libs if n.startswith('libscotch') and n != 'libscotchDecomp.so'))}; CeCILL-C): its complete source is in the folder thirdparty of\n"
                   f"openfoam14-{a.package}-ubuntu24.04-amd64.tar.xz beside it.\n")
        if mine or mine_bins:
            built_names = [p.name for p in mine_bins] + [p.name for p in mine]
            sources += f"{', '.join(built_names)}: built from\n  {home}/tree/{a.modules_commit}\n"
        add("kabuto_runtime/openfoam/SOURCES.txt", sources.encode())
        readme = (here / "README.md").read_text()
        add(f"{info}/METADATA", (
            f"Metadata-Version: 2.1\nName: {a.name}\nVersion: {a.version}\n"
            "Summary: The flow solvers a Kabuto Meshing case runs, ready to install; from OpenFOAM-14, not approved or endorsed by its makers\n"
            "Author: Kabuto CFD\nLicense: GPL-3.0-or-later AND CECILL-C\n"
            "Classifier: License :: OSI Approved :: GNU General Public License v3 or later (GPLv3+)\n"
            "Classifier: Operating System :: POSIX :: Linux\nClassifier: Topic :: Scientific/Engineering :: Physics\n"
            "Project-URL: Source, https://github.com/kabuto-cfd/kabuto-foam-modules\n"
            "Requires-Python: >=3.9\nRequires-Dist: openmpi==5.0.11\nDescription-Content-Type: text/markdown\n\n" + readme).encode())
        add(f"{info}/WHEEL", f"Wheel-Version: 1.0\nGenerator: kabuto-foam-modules\nRoot-Is-Purelib: false\nTag: {tag}\n".encode())
        scripts = "".join(f"{p} = kabuto_runtime:_run\n" for p in all_programs)
        add(f"{info}/entry_points.txt", ("[console_scripts]\n" + scripts + "kabuto-runtime-env = kabuto_runtime:_print_environment\n").encode())
        records.append(f"{info}/RECORD,,")
        z.writestr(f"{info}/RECORD", "\n".join(records) + "\n")
    size = sum(s.stat().st_size for s, _ in libs.values())
    print(f"{wheel}: {wheel.stat().st_size / 1e6:.1f} MB; {len(all_programs)} programs, {len(libs)} libraries, {size / 1e6:.0f} MB installed")


if __name__ == "__main__":
    main()
