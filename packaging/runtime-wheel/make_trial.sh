#!/bin/bash
# Copyright (C) 2026 Kabuto CFD. GPL-3.0-or-later
# make_trial.sh <trial.tar.gz>: a small case and its answer from the whole of OpenFOAM-14, for try_wheel.sh.
# The backward-facing step of OpenFOAM-14's tutorials with an add-on wall treatment (tutorials/wallFunctions/pitzDailySteady):
# 100 iterations on 2 processes. Needs the environment of OpenFOAM-14 and this repository's libraries (Allwmake).
set -euo pipefail
out="$(realpath -m "${1:?the archive to write}")"
mkdir -p "$(dirname "$out")"
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
cp -r "$here/../../tutorials/wallFunctions/pitzDailySteady" "$tmp/step"
"$tmp/step/Allrun" nes2l                       # makes the mesh, runs to the end, and fails if the flow does not reattach
mkdir "$tmp/trial"; cp -r "$tmp/step/case" "$tmp/trial/case"; cd "$tmp/trial/case"
rm -rf log.* postProcessing [1-9]* system/functions   # its configured function objects are not in the wheel (etc/caseDicts)
foamDictionary system/controlDict -set "endTime=100,writeInterval=100,writePrecision=10" > /dev/null
cat > system/decomposeParDict <<'EOD'
FoamFile { format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method scotch;
EOD
cp -r "$tmp/trial/case" "$tmp/run"; cd "$tmp/run"
decomposePar > log.decomposePar
mpirun --oversubscribe -np 2 foamRun -parallel > log.foamRun
reconstructPar -latestTime > log.reconstructPar
cp -r 100 "$tmp/trial/answer"
tar -C "$tmp/trial" -czf "$out" case answer
echo "$out: $(du -h "$out" | cut -f1)"
