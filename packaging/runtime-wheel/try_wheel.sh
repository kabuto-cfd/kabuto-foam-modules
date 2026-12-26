#!/bin/bash
# Copyright (C) 2026 Kabuto CFD. GPL-3.0-or-later
# try_wheel.sh <wheel> <trial.tar.gz>: installs the wheel into a fresh environment, runs make_trial.sh's case with it on
# 2 processes and compares the fields with the whole of OpenFOAM-14's. Needs python3 with venv, and nothing of OpenFOAM or MPI.
set -euo pipefail
wheel="$(realpath "${1:?the wheel}")"; trial="$(realpath "${2:?the archive of make_trial.sh}")"
here="$(cd "$(dirname "$0")" && pwd)"
if [ -n "${WM_PROJECT_DIR:-}" ] || command -v foamRun mpirun; then
  echo "try_wheel.sh: OpenFOAM or MPI is here already, so this would not show that the wheel brings what it needs" >&2; exit 2
fi
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
python3 -m venv "$tmp/env"
"$tmp/env/bin/pip" install -q --disable-pip-version-check "$wheel"
"$tmp/env/bin/pip" check
export PATH="$tmp/env/bin:$PATH"
settings="$(kabuto-runtime-env)"; eval "$settings"
tar -C "$tmp" -xzf "$trial"; cd "$tmp/case"
run() { local log="log.$1"; shift; "$@" > "$log" 2>&1 || { tail -n 40 "$log"; echo "try_wheel.sh: failed: $*" >&2; exit 1; }; }
run decomposePar decomposePar
run foamRun mpirun --oversubscribe -np 2 foamRun -parallel
run reconstructPar reconstructPar -latestTime
run checkMesh checkMesh
python3 "$here/compare_fields.py" "$tmp/answer" 100
# a solver that was left out is said, not a missing library
if foamRun -solver incompressibleVoF > log.other 2>&1; then echo "try_wheel.sh: a solver left out started" >&2; exit 1; fi
grep -q "is not in kabuto-cfd-runtime" log.other || { cat log.other; exit 1; }
echo "try_wheel.sh: passed on $(. /etc/os-release; echo "$PRETTY_NAME"), $(python3 --version)"
