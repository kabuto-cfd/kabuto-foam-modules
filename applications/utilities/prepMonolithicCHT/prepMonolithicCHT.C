/*---------------------------------------------------------------------------*\
  Kabuto CFD modules for OpenFOAM-14
  Copyright (C) 2026-2027 Kabuto CFD
-------------------------------------------------------------------------------
License
    This file is part of kabuto-foam-modules, add-on libraries for OpenFOAM.

    It is free software: you can redistribute it and/or modify it under the
    terms of the GNU General Public License as published by the Free Software
    Foundation, either version 3 of the License, or (at your option) any later
    version.

    It is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
    details.

    You should have received a copy of the GNU General Public License along
    with it.  If not, see <http://www.gnu.org/licenses/>.

Application
    prepMonolithicCHT

Description
    Prepare a single-mesh CHT case for monolithic coupling with foamMultiRun
    (solvers::monolithicFluid + solvers::monolithicEnergy).

    Modes:
      default       : Extracts the fluid cell subset (complement of solidZones
                      listed in constant/solidProperties) into
                      constant/<fluidRegion>/polyMesh with the exposed
                      solid-fluid interface named <interfacePatch>
                      (wallPolyPatch), drops zero-size solid-only patches,
                      and writes cellRegionAddressing and faceRegionAddressing
                      while keeping constant/polyMesh (region0) intact.

      -decomposeMap : After running `decomposePar` on region0, reads
                      processorN/constant/polyMesh/cellProcAddressing and
                      writes constant/<fluidRegion>/cellDecomposition for
                      `method manual` so `decomposePar -region <fluidRegion>`
                      assigns every fluid cell to the exact same MPI rank as
                      region0.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "fvMesh.H"
#include "fvMeshSubset.H"
#include "wallPolyPatch.H"
#include "IOdictionary.H"
#include "labelIOList.H"
#include "OSspecific.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addOption
    (
        "fluidRegion",
        "name",
        "Fluid sub-mesh region name (default: solidProperties or 'fluid')"
    );
    argList::addOption
    (
        "interfacePatch",
        "name",
        "Exposed fluid wall patch name "
        "(default: solidProperties or 'fluid_to_solid')"
    );
    argList::addBoolOption
    (
        "decomposeMap",
        "Generate constant/<fluidRegion>/cellDecomposition from "
        "processorN/constant/polyMesh/cellProcAddressing"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    IOdictionary solidProps
    (
        IOobject
        (
            "solidProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    word fluidRegion
    (
        solidProps.lookupOrDefault<word>("fluidRegion", "fluid")
    );
    args.optionReadIfPresent("fluidRegion", fluidRegion);

    word interfacePatch
    (
        solidProps.lookupOrDefault<word>("interfacePatch", "fluid_to_solid")
    );
    args.optionReadIfPresent("interfacePatch", interfacePatch);

    // ------------------------------------------------------------------
    // Mode 2: -decomposeMap (build manual decomposition for fluid region)
    // ------------------------------------------------------------------
    if (args.optionFound("decomposeMap"))
    {
        label nProcs = 0;
        while (isDir(runTime.path()/(word("processor") + name(nProcs))))
        {
            nProcs++;
        }
        if (nProcs == 0)
        {
            FatalErrorInFunction
                << "No processor directories found in " << runTime.path()
                << ". Run `decomposePar` on region0 first." << exit(FatalError);
        }

        labelList fullCellRank(mesh.nCells(), -1);
        for (label proci = 0; proci < nProcs; ++proci)
        {
            const fileName procDir = word("processor") + name(proci);
            const labelIOList cellProcAddr
            (
                IOobject
                (
                    "cellProcAddressing",
                    procDir/runTime.constant(),
                    polyMesh::meshSubDir,
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                )
            );
            forAll(cellProcAddr, i)
            {
                const label gCell = cellProcAddr[i];
                if (gCell < 0 || gCell >= mesh.nCells())
                {
                    FatalErrorInFunction
                        << "Invalid global cell index " << gCell
                        << " in " << procDir << exit(FatalError);
                }
                fullCellRank[gCell] = proci;
            }
        }

        forAll(fullCellRank, c)
        {
            if (fullCellRank[c] < 0)
            {
                FatalErrorInFunction
                    << "Global cell " << c
                    << " was not assigned to any processor."
                    << exit(FatalError);
            }
        }

        const labelIOList cellRegAddr
        (
            IOobject
            (
                "cellRegionAddressing",
                runTime.constant(),
                fluidRegion/polyMesh::meshSubDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        labelList fluidDecomp(cellRegAddr.size(), -1);
        labelList fluidPerProc(nProcs, 0);
        forAll(cellRegAddr, fc)
        {
            const label r = fullCellRank[cellRegAddr[fc]];
            fluidDecomp[fc] = r;
            fluidPerProc[r]++;
        }

        labelIOList outDecomp
        (
            IOobject
            (
                "cellDecomposition",
                runTime.constant(),
                fluidRegion,
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            fluidDecomp
        );
        outDecomp.write();

        Info<< "prepMonolithicCHT -decomposeMap: wrote constant/" << fluidRegion
            << "/cellDecomposition for " << nProcs << " processors." << nl
            << "  Fluid cells per processor: " << fluidPerProc << endl;

        forAll(fluidPerProc, r)
        {
            if (fluidPerProc[r] == 0)
            {
                WarningInFunction
                    << "Processor " << r << " has 0 fluid cells! "
                    << "Consider weighting fluid cells in decomposeParDict."
                    << endl;
            }
        }
        return 0;
    }

    // ------------------------------------------------------------------
    // Mode 1: Extract fluid sub-mesh from region0
    // ------------------------------------------------------------------
    const wordList solidZones
    (
        solidProps.lookupOrDefault<wordList>("solidZones", wordList())
    );
    const bool hasShells =
        solidProps.found("shells")
     && !solidProps.subDict("shells").empty();

    labelList region(mesh.nCells(), 0);
    label nSolid = 0;
    forAll(solidZones, zi)
    {
        const word& zName = solidZones[zi];
        const label zoneID = mesh.cellZones().findIndex(zName);
        if (zoneID == -1)
        {
            FatalIOErrorInFunction(solidProps)
                << "cellZone '" << zName << "' listed in solidZones not found. "
                << "Available cellZones: " << mesh.cellZones().toc()
                << exit(FatalIOError);
        }
        const labelList& cells = mesh.cellZones()[zoneID];
        forAll(cells, i)
        {
            if (region[cells[i]] == 0)
            {
                region[cells[i]] = 1;
                nSolid++;
            }
        }
    }

    const label nFluid = mesh.nCells() - nSolid;
    Info<< "prepMonolithicCHT: total cells = " << mesh.nCells()
        << ", fluid = " << nFluid << ", solid = " << nSolid << endl;

    if (nFluid == 0 || (nSolid == 0 && !hasShells))
    {
        FatalErrorInFunction
            << "Need fluid cells and either solid cells or shells (fluid="
            << nFluid << ", solid=" << nSolid
            << ", hasShells=" << hasShells << ")" << exit(FatalError);
    }

    fvMeshSubset subsetter(mesh);
    subsetter.setLargeCellSubset(region, 0, -1, true);

    const fvMesh& sub = subsetter.subMesh();
    const polyBoundaryMesh& subBm = sub.poly().boundary();

    pointField newPts(sub.points());
    faceList newFaces(sub.faces());
    labelList newOwner(sub.faceOwner());
    labelList newNeighbour(sub.faceNeighbour());

    polyMesh fluidPoly
    (
        IOobject
        (
            fluidRegion,
            runTime.constant(),
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        move(newPts),
        move(newFaces),
        move(newOwner),
        move(newNeighbour),
        false
    );

    DynamicList<polyPatch*> patchList;
    forAll(subBm, pi)
    {
        const polyPatch& pp = subBm[pi];
        if (pp.size() == 0)
        {
            continue;
        }
        const label newPi = patchList.size();
        if (pp.name() == "oldInternalFaces")
        {
            patchList.append
            (
                new wallPolyPatch
                (
                    interfacePatch,
                    pp.size(),
                    pp.start(),
                    newPi,
                    fluidPoly.boundary()
                )
            );
        }
        else
        {
            patchList.append
            (
                pp.clone
                (
                    fluidPoly.boundary(),
                    newPi,
                    pp.size(),
                    pp.start()
                ).ptr()
            );
        }
    }
    List<polyPatch*> patches;
    patches.transfer(patchList);
    fluidPoly.addPatches(patches, false);

    fluidPoly.setInstance(runTime.constant());
    if (!fluidPoly.write())
    {
        FatalErrorInFunction
            << "Failed to write fluid sub-mesh to constant/" << fluidRegion
            << "/polyMesh" << exit(FatalError);
    }

    labelIOList cellRegionAddressing
    (
        IOobject
        (
            "cellRegionAddressing",
            runTime.constant(),
            fluidRegion/polyMesh::meshSubDir,
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        subsetter.cellMap()
    );
    cellRegionAddressing.write();

    labelIOList faceRegionAddressing
    (
        IOobject
        (
            "faceRegionAddressing",
            runTime.constant(),
            fluidRegion/polyMesh::meshSubDir,
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        subsetter.faceFlipMap()
    );
    faceRegionAddressing.write();

    Info<< "Wrote fluid sub-mesh (" << fluidPoly.nCells() << " cells, "
        << fluidPoly.nFaces() << " faces) and addressing to constant/"
        << fluidRegion << "/polyMesh" << nl << "End" << endl;

    return 0;
}


// ************************************************************************* //
