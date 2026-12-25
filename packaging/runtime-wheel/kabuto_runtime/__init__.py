# Copyright (C) 2026 Kabuto CFD. GPL-3.0-or-later
"""The programs of OpenFOAM-14 that a Kabuto Meshing case runs, as a Python package.

The programs are on the environment's PATH (foamRun, foamMultiRun, decomposePar, ...), each a small wrapper that sets
what OpenFOAM's etc/bashrc would and starts the program itself. `environment()` gives the same settings to another
program, and `kabuto-runtime-env` prints them for a shell:

    eval "$(kabuto-runtime-env)"
"""
import os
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


def _run():
    name = Path(sys.argv[0]).name
    program = BIN / name
    if not program.is_file():
        sys.exit(f"{name}: not in this package. It has: {', '.join(sorted(p.name for p in BIN.iterdir()))}")
    os.execve(program, [str(program)] + sys.argv[1:], environment())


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
    print(f"export PATH='{BIN}':\"$PATH\"")
