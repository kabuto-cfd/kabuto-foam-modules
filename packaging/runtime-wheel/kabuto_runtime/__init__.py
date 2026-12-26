# Copyright (C) 2026 Kabuto CFD. GPL-3.0-or-later
"""The programs of OpenFOAM-14 that a Kabuto Meshing case runs, as a Python package.

The programs are on the environment's PATH (foamRun, foamMultiRun, decomposePar, ...), each a small wrapper that sets
what OpenFOAM's etc/bashrc would and starts the program itself. `environment()` gives the same settings to another
program, and `kabuto-runtime-env` prints them for a shell:

    eval "$(kabuto-runtime-env)"
"""
import os
import re
import sys
import sysconfig
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "openfoam"
BIN = ROOT / "bin"
LIB = ROOT / "lib"


def _mpi_library_folders():
    """where the `openmpi` package put libmpi.so.40 (its data goes to the environment's own prefix)"""
    seen = []
    for prefix in (sysconfig.get_path("data"), sys.prefix, sysconfig.get_config_var("userbase")):
        folder = Path(prefix or "/nonexistent") / "lib"
        if (folder / "libmpi.so.40").exists() and str(folder) not in seen:
            seen.append(str(folder))
    return seen


def environment(base=None):
    """a copy of `base` (default: this process's environment) in which the programs of this package run"""
    env = dict(os.environ if base is None else base)
    env.setdefault("USER", "user")
    env.update(WM_PROJECT="OpenFOAM", WM_PROJECT_VERSION="14", WM_PROJECT_DIR=str(ROOT), WM_MPLIB="SYSTEMOPENMPI",
               FOAM_APPBIN=str(BIN), FOAM_LIBBIN=str(LIB), FOAM_MPI="openmpi-system")
    env.setdefault("MPI_BUFFER_SIZE", "20000000")   # etc/config.sh/mpi's; a parallel run stops without it
    env.setdefault("FOAM_SIGFPE", "")               # etc/bashrc's: stop at a division by zero instead of going on with nan
    # another OpenFOAM sourced in this shell is not mixed in: its libraries carry the same names
    before = [p for p in env.get("LD_LIBRARY_PATH", "").split(os.pathsep) if p and "openfoam" not in p.lower()]
    ours = [str(LIB / "openmpi-system"), str(LIB), str(LIB / "dummy")] + _mpi_library_folders()
    env["LD_LIBRARY_PATH"] = os.pathsep.join(ours + [p for p in before if p not in ours])
    return env


def solvers():
    """the solver modules `foamRun` and `foamMultiRun` find in this package"""
    return sorted(p.name[3:-len("Solver.so")] for p in LIB.glob("lib*Solver.so") if p.name != "libbasicFluidSolver.so")  # (a base class)


def _asked_solvers(name, args):
    """the solver modules a run asks for by its options or its system/controlDict (comments left out)"""
    if "-solver" in args[:-1]:
        return [args[args.index("-solver") + 1]]
    case = Path(args[args.index("-case") + 1]) if "-case" in args[:-1] else Path(".")
    try:
        text = (case / "system" / "controlDict").read_text(errors="replace")
    except OSError:
        return []
    text = re.sub(r"/\*.*?\*/|//[^\n]*", " ", text, flags=re.S)
    if name == "foamMultiRun":
        block = re.search(r"\bregionSolvers\s*\{([^{}]*)\}", text)
        return re.findall(r"\S+\s+(\w+)\s*;", block.group(1)) if block else []
    return re.findall(r"^\s*solver\s+(\w+)\s*;", text, re.M)[:1]


def _run():
    name, args = Path(sys.argv[0]).name, sys.argv[1:]
    program = BIN / name
    if not program.is_file():
        sys.exit(f"{name}: not in this package. It has: {', '.join(sorted(p.name for p in BIN.iterdir()))}")
    env = environment()
    if name in ("foamRun", "foamMultiRun"):
        for solver in _asked_solvers(name, args):
            library = f"lib{solver}Solver.so"
            if not any((Path(folder) / library).is_file() for folder in env["LD_LIBRARY_PATH"].split(os.pathsep) if folder):
                sys.exit(f"{name}: the solver '{solver}' is not in kabuto-cfd-runtime, which holds what a Kabuto Meshing case "
                         f"runs: {', '.join(solvers())}. For the others install the whole of OpenFOAM-14 from openfoam.org.")
    os.execve(program, [str(program)] + args, env)


def _print_environment():
    env, own = environment(), os.environ
    if hasattr(os, "geteuid") and os.geteuid() == 0:
        # root is all there is in many containers, and Open MPI's mpirun refuses it without these two
        env.setdefault("OMPI_ALLOW_RUN_AS_ROOT", "1")
        env.setdefault("OMPI_ALLOW_RUN_AS_ROOT_CONFIRM", "1")
    for key in sorted(env):
        if env[key] != own.get(key):
            value = env[key].replace("'", "'\\''")
            print(f"export {key}='{value}'")
    # the wrappers' own folder, where it is not on the PATH yet (an environment called by its full path)
    scripts = str(Path(sys.argv[0]).resolve().parent)
    if scripts not in own.get("PATH", "").split(os.pathsep):
        print(f"export PATH='{scripts}':\"$PATH\"")
