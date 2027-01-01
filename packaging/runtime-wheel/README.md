# kabuto-cfd-runtime

The flow solvers that a case written by Kabuto Meshing runs, as one Python package:

    pip install kabuto-cfd-runtime
    eval "$(kabuto-runtime-env)"
    ./run.sh 2

Not on PyPI yet: until this line is gone, a package of that name there is not ours.

It holds twelve programs of OPENFOAM® version 14 as the OpenFOAM Foundation publishes it (`foamRun`, `foamMultiRun`,
`decomposePar`, `reconstructPar`, `potentialFoam`, `checkMesh`, `foamDictionary`, `foamPostProcess`, `splitMeshRegions`,
`createZones`, `faceAgglomerate`, `viewFactorsGen`), the libraries they load, and Kabuto CFD's add-on libraries and
utilities (`kabuto-foam-modules`, including `prepMonolithicCHT` and the `monolithicFluid` / `monolithicEnergy` CHT solver
modules). Linux on x86-64 with glibc
2.38 or later (Ubuntu 24.04, Debian 13). MPI comes from the `openmpi` package (5.0.11, the one it was tried with). OpenFOAM's ready-made functions
(`#includeFunc residuals(p, U)`, `streamlinesLine`, `probes`, `Q`, `age` and the like) work too, but for those of chemistry, sprays and several phases. There is no compiler set-up (a `coded` function or condition needs one), no tutorial and
no other solver in it: for those install the whole of it from openfoam.org. A case that asks for a
solver left out stops with a sentence that says so.

`kabuto-runtime-env` prints what a shell needs, as `etc/bashrc` would set it; as root, as in many containers, also the two
variables without which Open MPI's `mpirun` refuses to start.

## Whose work this is

This is a modified work: a part of OpenFOAM-14, chosen and packed again by Kabuto CFD. The programs and libraries are the
OpenFOAM Foundation's, its package 20261008 for Ubuntu 24.04, every file unchanged; this package leaves files out, and adds
the wrappers that set the environment and Kabuto CFD's libraries. The date is in `openfoam/SOURCES.txt`.

This offering is not approved or endorsed by OpenCFD Limited, producer and distributor of the OpenFOAM software via
www.openfoam.com, and owner of the OPENFOAM® and OpenCFD® trade marks. Nor is it by the OpenFOAM Foundation.

## Licence and source

GNU General Public License, version 3 or later (`openfoam/COPYING` in the package). The complete corresponding source is
beside the release `openfoam14-runtime-20261008` of https://github.com/kabuto-cfd/kabuto-foam-modules
(`OpenFOAM-14-20261008-source.tar.gz`); that repository is the source of the add-on libraries, the wrappers and this package's
build script. `openfoam/SOURCES.txt` in the package names both, with the commit the add-on libraries were built from. Scotch, which divides a mesh among processes, is under the CeCILL-C licence
(`openfoam/scotch-CeCILL-C_V1-en.txt`); its source is in the folder `thirdparty` of `openfoam14-20261008-ubuntu24.04-amd64.tar.xz`
beside the same release.
