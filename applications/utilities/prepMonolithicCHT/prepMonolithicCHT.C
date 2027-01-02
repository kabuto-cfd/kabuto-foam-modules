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
      default       : Optionally generates contact/baffle faceZones listed in
                      solidProperties::contactFaceZones, extracts one or more
                      fluid cell subsets (single fluidRegion or multiple
                      fluidRegions) into constant/<region>/polyMesh with
                      exposed interface wall patches, writes addressing maps,
                      and optionally writes 0/cellWeights (-cellWeights) for
                      weighted parallel decomposition.

      -decomposeMap : After running `decomposePar` on region0, reads
                      processorN/constant/polyMesh/cellProcAddressing and
                      writes constant/<region>/cellDecomposition for every
                      fluid region so `decomposePar -region <region>` with
                      `method manual` assigns every fluid cell to the exact
                      same MPI rank as region0.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "fvMesh.H"
#include "fvMeshSubset.H"
#include "volFields.H"
#include "wallPolyPatch.H"
#include "IOdictionary.H"
#include "labelIOList.H"
#include "boundBox.H"
#include "OSspecific.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

void buildZoneCellMask
(
    const fvMesh& mesh,
    const word& name,
    const boolList& isSolid,
    const dictionary& dict,
    boolList& mask
)
{
    mask.setSize(mesh.nCells(), false);
    if (name == "fluid")
    {
        forAll(isSolid, c)
        {
            mask[c] = !isSolid[c];
        }
        return;
    }
    if (name == "solid")
    {
        mask = isSolid;
        return;
    }

    const label zoneID = mesh.cellZones().findIndex(name);
    if (zoneID == -1)
    {
        FatalIOErrorInFunction(dict)
            << "cellZone '" << name << "' in contactFaceZones not found. "
            << "Available cellZones: " << mesh.cellZones().toc()
            << exit(FatalIOError);
    }
    const labelList& cells = mesh.cellZones()[zoneID];
    forAll(cells, i)
    {
        mask[cells[i]] = true;
    }
}


void generateContactFaceZones
(
    fvMesh& mesh,
    const dictionary& solidProps,
    const boolList& isSolid
)
{
    if (!solidProps.found("contactFaceZones"))
    {
        return;
    }

    const dictionary& cfzDict = solidProps.subDict("contactFaceZones");
    if (cfzDict.empty())
    {
        return;
    }

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& Cf = mesh.faceCentres();
    const vectorField& Sf = mesh.faceAreas();

    bool modified = false;
    forAllConstIter(dictionary, cfzDict, iter)
    {
        if (!iter().isDict())
        {
            continue;
        }
        const word& zName = iter().keyword();
        const dictionary& zd = iter().dict();

        const bool hasZonePair = zd.found("zonePair");
        const bool hasPlane = zd.found("plane");
        const bool hasBox = zd.found("box");
        const bool includeBoundary =
            zd.lookupOrDefault<bool>("includeBoundary", false);

        if (!hasZonePair && !hasPlane && !hasBox)
        {
            FatalIOErrorInFunction(zd)
                << "contactFaceZones entry '" << zName
                << "' must specify zonePair, plane, and/or box."
                << exit(FatalIOError);
        }

        boolList maskA;
        boolList maskB;
        if (hasZonePair)
        {
            const wordList pair(zd.lookup<wordList>("zonePair"));
            if (pair.size() != 2)
            {
                FatalIOErrorInFunction(zd)
                    << "contactFaceZones::" << zName
                    << "::zonePair must list exactly 2 zone names."
                    << exit(FatalIOError);
            }
            buildZoneCellMask(mesh, pair[0], isSolid, zd, maskA);
            buildZoneCellMask(mesh, pair[1], isSolid, zd, maskB);
        }

        point basePt(Zero);
        vector nHat(Zero);
        scalar planeTol = 1e-6;
        scalar minCos = 0.9;
        if (hasPlane)
        {
            const dictionary& pd = zd.subDict("plane");
            basePt = pd.lookup<point>("basePoint");
            const vector nVec(pd.lookup<vector>("normal"));
            const scalar nMag = mag(nVec);
            if (nMag <= vSmall)
            {
                FatalIOErrorInFunction(pd)
                    << "contactFaceZones::" << zName
                    << "::plane normal must be non-zero."
                    << exit(FatalIOError);
            }
            nHat = nVec/nMag;
            planeTol = pd.lookupOrDefault<scalar>("tol", 1e-6);
            minCos = pd.lookupOrDefault<scalar>("minCos", 0.9);
        }

        boundBox filterBox;
        if (hasBox)
        {
            filterBox = boundBox(zd.lookup("box"));
        }

        const label nCheckFaces =
            includeBoundary ? mesh.nFaces() : mesh.nInternalFaces();

        DynamicList<label> addr;
        DynamicList<bool> flipMap;

        for (label fi = 0; fi < nCheckFaces; ++fi)
        {
            const bool isInternal = (fi < mesh.nInternalFaces());
            bool flip = false;

            if (hasZonePair)
            {
                if (!isInternal)
                {
                    continue;
                }
                const label o = own[fi];
                const label n = nei[fi];
                const bool ab = (maskA[o] && maskB[n]);
                const bool ba = (maskB[o] && maskA[n]);
                if (!ab && !ba)
                {
                    continue;
                }
                flip = ba;
            }

            if (hasBox && !filterBox.contains(Cf[fi]))
            {
                continue;
            }

            if (hasPlane)
            {
                const scalar dist = mag((Cf[fi] - basePt) & nHat);
                if (dist > planeTol)
                {
                    continue;
                }
                const scalar area = mag(Sf[fi]);
                if (area <= vSmall)
                {
                    continue;
                }
                const scalar cosA = (Sf[fi]/area) & nHat;
                if (mag(cosA) < minCos)
                {
                    continue;
                }
                if (!hasZonePair)
                {
                    flip = (cosA < 0);
                }
            }

            addr.append(fi);
            flipMap.append(flip);
        }

        labelList faceAddr;
        faceAddr.transfer(addr);
        boolList faceFlip;
        faceFlip.transfer(flipMap);

        const label nFound = faceAddr.size();
        const label existingID = mesh.faceZones().findIndex(zName);
        if (existingID != -1)
        {
            mesh.faceZones()[existingID].resetAddressing
            (
                move(faceAddr),
                move(faceFlip)
            );
        }
        else
        {
            mesh.faceZones().append
            (
                new faceZone
                (
                    zName,
                    move(faceAddr),
                    move(faceFlip),
                    mesh.faceZones()
                )
            );
        }
        modified = true;

        Info<< "prepMonolithicCHT: generated faceZone '" << zName
            << "' with " << nFound << " faces." << endl;
    }

    if (modified)
    {
        mesh.faceZones().instance() = mesh.facesInstance();
        if (!mesh.faceZones().write())
        {
            FatalErrorInFunction
                << "Failed to write updated faceZones to "
                << mesh.facesInstance() << exit(FatalError);
        }
    }
}


void extractFluidSubMesh
(
    const fvMesh& mesh,
    const Time& runTime,
    const labelList& cellRegionId,
    const label regionIdx,
    const word& regionName,
    const word& interfacePatchName
)
{
    fvMeshSubset subsetter(mesh);
    subsetter.setLargeCellSubset(cellRegionId, regionIdx, -1, true);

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
            regionName,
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
                    interfacePatchName,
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

    // Map any full-mesh cellZones (e.g. porous media, MRF, fan zones) whose
    // cells belong to this fluid sub-mesh into constant/<region>/polyMesh
    const labelList& subCellMap = subsetter.cellMap();
    labelList fullToSubCell(mesh.nCells(), -1);
    forAll(subCellMap, sc)
    {
        fullToSubCell[subCellMap[sc]] = sc;
    }

    DynamicList<cellZone*> czList;
    forAll(mesh.cellZones(), czi)
    {
        const cellZone& cz = mesh.cellZones()[czi];
        DynamicList<label> mapped;
        forAll(cz, ci)
        {
            const label sc = fullToSubCell[cz[ci]];
            if (sc >= 0)
            {
                mapped.append(sc);
            }
        }
        if (!mapped.empty())
        {
            labelList addr;
            addr.transfer(mapped);
            czList.append
            (
                new cellZone(cz.name(), move(addr), fluidPoly.cellZones())
            );
        }
    }
    if (!czList.empty())
    {
        List<pointZone*> emptyPz;
        List<faceZone*> emptyFz;
        List<cellZone*> czs;
        czs.transfer(czList);
        fluidPoly.addZones(emptyPz, emptyFz, czs);
    }

    fluidPoly.setInstance(runTime.constant());
    if (!fluidPoly.write())
    {
        FatalErrorInFunction
            << "Failed to write fluid sub-mesh to constant/" << regionName
            << "/polyMesh" << exit(FatalError);
    }

    labelIOList cellRegionAddressing
    (
        IOobject
        (
            "cellRegionAddressing",
            runTime.constant(),
            regionName/polyMesh::meshSubDir,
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
            regionName/polyMesh::meshSubDir,
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        subsetter.faceFlipMap()
    );
    faceRegionAddressing.write();

    Info<< "Wrote fluid sub-mesh '" << regionName << "' ("
        << fluidPoly.nCells() << " cells, " << fluidPoly.nFaces()
        << " faces, interface '" << interfacePatchName
        << "') to constant/" << regionName << "/polyMesh" << endl;
}


void writeDecompositionWeights
(
    const fvMesh& mesh,
    const Time& runTime,
    const labelList& cellRegionId,
    const wordList& fluidRegions,
    const labelList& fluidCounts,
    const bool hasUserFluidWeight,
    const scalar userFluidWeight,
    const scalar solidWeight
)
{
    label nProcs = 8;
    typeIOobject<IOdictionary> decompIO
    (
        "decomposeParDict",
        runTime.system(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
    if (decompIO.headerOk())
    {
        const IOdictionary decompDict(decompIO);
        nProcs =
            max
            (
                label(1),
                decompDict.lookupOrDefault<label>("numberOfSubdomains", 8)
            );
    }

    scalarList wFluid(fluidRegions.size(), solidWeight);
    forAll(fluidRegions, ri)
    {
        if (hasUserFluidWeight)
        {
            wFluid[ri] = userFluidWeight;
        }
        else
        {
            const scalar nTot = scalar(mesh.nCells());
            const scalar nF = scalar(max(fluidCounts[ri], label(1)));
            const scalar nOther = max(nTot - nF, scalar(1));
            const scalar rawW = scalar(2)*scalar(nProcs)*nOther/nF;
            const label floorW = label(rawW);
            const label ceilW = floorW + (rawW > scalar(floorW) ? 1 : 0);
            const scalar autoW = max(scalar(10), scalar(ceilW));
            wFluid[ri] = autoW*solidWeight;
        }
    }

    volScalarField cellWeights
    (
        IOobject
        (
            "cellWeights",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar(dimless, solidWeight)
    );

    scalarField& wInt = cellWeights.primitiveFieldRef();
    forAll(cellRegionId, c)
    {
        const label ri = cellRegionId[c];
        if (ri >= 0)
        {
            wInt[c] = wFluid[ri];
        }
    }
    cellWeights.correctBoundaryConditions();

    if (!cellWeights.write())
    {
        FatalErrorInFunction
            << "Failed to write cellWeights to " << runTime.name()
            << exit(FatalError);
    }

    Info<< "prepMonolithicCHT -cellWeights: wrote " << runTime.name()
        << "/cellWeights (solidWeight=" << solidWeight;
    forAll(fluidRegions, ri)
    {
        Info<< ", " << fluidRegions[ri] << "Weight=" << wFluid[ri];
    }
    Info<< ")." << nl
        << "  Add `weightField cellWeights;` to system/decomposeParDict "
        << "to avoid empty fluid ranks." << endl;
}

} // End anonymous namespace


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
    argList::addBoolOption
    (
        "cellWeights",
        "Write 0/cellWeights volScalarField for weighted decomposePar "
        "to prevent empty fluid MPI ranks"
    );
    argList::addOption
    (
        "fluidWeight",
        "scalar",
        "Override automatic fluid cell weight for -cellWeights"
    );
    argList::addOption
    (
        "solidWeight",
        "scalar",
        "Solid cell weight for -cellWeights (default: 1)"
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

    wordList fluidRegions;
    const bool multiFluidConfig = solidProps.found("fluidRegions");
    if (multiFluidConfig)
    {
        fluidRegions = solidProps.lookup<wordList>("fluidRegions");
        if (fluidRegions.empty())
        {
            FatalIOErrorInFunction(solidProps)
                << "solidProperties::fluidRegions must not be empty."
                << exit(FatalIOError);
        }
    }
    else
    {
        word singleFluid
        (
            solidProps.lookupOrDefault<word>("fluidRegion", "fluid")
        );
        args.optionReadIfPresent("fluidRegion", singleFluid);
        fluidRegions.setSize(1);
        fluidRegions[0] = singleFluid;
    }

    word defaultInterfacePatch
    (
        solidProps.lookupOrDefault<word>("interfacePatch", "fluid_to_solid")
    );
    args.optionReadIfPresent("interfacePatch", defaultInterfacePatch);

    // ------------------------------------------------------------------
    // Mode 2: -decomposeMap (build manual decomposition for fluid regions)
    // ------------------------------------------------------------------
    if (args.optionFound("decomposeMap"))
    {
        label nProcs = 0;
        typeIOobject<IOdictionary> decompIO
        (
            "decomposeParDict",
            runTime.system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        );
        if (decompIO.headerOk())
        {
            const IOdictionary decompDict(decompIO);
            nProcs = decompDict.lookup<label>("numberOfSubdomains");
            for (label p = 0; p < nProcs; ++p)
            {
                if (!isDir(runTime.path()/(word("processor") + name(p))))
                {
                    FatalErrorInFunction
                        << "Missing processor" << p << " directory for "
                        << "numberOfSubdomains=" << nProcs
                        << ". Run `decomposePar` on region0 first."
                        << exit(FatalError);
                }
            }
        }
        else
        {
            while (isDir(runTime.path()/(word("processor") + name(nProcs))))
            {
                nProcs++;
            }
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

        forAll(fluidRegions, ri)
        {
            const word& rName = fluidRegions[ri];
            const labelIOList cellRegAddr
            (
                IOobject
                (
                    "cellRegionAddressing",
                    runTime.constant(),
                    rName/polyMesh::meshSubDir,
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
                    rName,
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                fluidDecomp
            );
            outDecomp.write();

            Info<< "prepMonolithicCHT -decomposeMap: wrote constant/" << rName
                << "/cellDecomposition for " << nProcs << " processors." << nl
                << "  Fluid cells per processor (" << rName << "): "
                << fluidPerProc << endl;

            forAll(fluidPerProc, r)
            {
                if (fluidPerProc[r] == 0)
                {
                    WarningInFunction
                        << "Processor " << r << " has 0 cells in fluid region '"
                        << rName << "'! Run `prepMonolithicCHT -cellWeights` "
                        << "and set `weightField cellWeights;` in "
                        << "system/decomposeParDict." << endl;
                }
            }
        }
        return 0;
    }

    // ------------------------------------------------------------------
    // Mode 1: Generate contactFaceZones, extract fluid sub-meshes,
    //         and optionally write 0/cellWeights
    // ------------------------------------------------------------------
    const wordList solidZones
    (
        solidProps.lookupOrDefault<wordList>("solidZones", wordList())
    );
    const bool hasShells =
        solidProps.found("shells")
     && !solidProps.subDict("shells").empty();

    boolList isSolid(mesh.nCells(), false);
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
            if (!isSolid[cells[i]])
            {
                isSolid[cells[i]] = true;
                nSolid++;
            }
        }
    }

    // Step A: Generate automatic contact/baffle faceZones if requested
    generateContactFaceZones(mesh, solidProps, isSolid);

    // Step B: Classify every cell as solid (-1) or fluid region (0..N-1)
    labelList cellRegionId(mesh.nCells(), -1);
    labelList fluidCounts(fluidRegions.size(), 0);

    if (fluidRegions.size() == 1 && !solidProps.found("fluidRegionZones"))
    {
        forAll(isSolid, c)
        {
            if (!isSolid[c])
            {
                cellRegionId[c] = 0;
                fluidCounts[0]++;
            }
        }
    }
    else
    {
        const bool hasZoneMap = solidProps.found("fluidRegionZones");
        const dictionary emptyDict;
        const dictionary& zoneMap =
            hasZoneMap
          ? solidProps.subDict("fluidRegionZones")
          : emptyDict;

        forAll(fluidRegions, ri)
        {
            const word& rName = fluidRegions[ri];
            const word zName
            (
                zoneMap.lookupOrDefault<word>(rName, rName)
            );
            const label zoneID = mesh.cellZones().findIndex(zName);
            if (zoneID == -1)
            {
                FatalIOErrorInFunction(solidProps)
                    << "cellZone '" << zName << "' for fluid region '"
                    << rName << "' not found. Available cellZones: "
                    << mesh.cellZones().toc() << exit(FatalIOError);
            }
            const labelList& cells = mesh.cellZones()[zoneID];
            forAll(cells, i)
            {
                const label c = cells[i];
                if (isSolid[c])
                {
                    FatalIOErrorInFunction(solidProps)
                        << "Cell " << c << " belongs to both solidZones and "
                        << "fluid region '" << rName << "'."
                        << exit(FatalIOError);
                }
                if (cellRegionId[c] != -1 && cellRegionId[c] != ri)
                {
                    FatalIOErrorInFunction(solidProps)
                        << "Cell " << c << " belongs to both fluid regions '"
                        << fluidRegions[cellRegionId[c]] << "' and '"
                        << rName << "'." << exit(FatalIOError);
                }
                if (cellRegionId[c] == -1)
                {
                    cellRegionId[c] = ri;
                    fluidCounts[ri]++;
                }
            }
        }

        label nUnassigned = 0;
        forAll(cellRegionId, c)
        {
            if (!isSolid[c] && cellRegionId[c] == -1)
            {
                nUnassigned++;
            }
        }
        if (nUnassigned > 0)
        {
            FatalIOErrorInFunction(solidProps)
                << nUnassigned << " cells belong to neither solidZones nor "
                << "any fluidRegion in " << fluidRegions << "."
                << exit(FatalIOError);
        }
    }

    label nFluidTot = 0;
    forAll(fluidCounts, ri)
    {
        if (fluidCounts[ri] == 0)
        {
            FatalErrorInFunction
                << "Fluid region '" << fluidRegions[ri]
                << "' has 0 cells." << exit(FatalError);
        }
        nFluidTot += fluidCounts[ri];
    }

    Info<< "prepMonolithicCHT: total cells = " << mesh.nCells()
        << ", fluid = " << nFluidTot << " (" << fluidRegions.size()
        << " region(s)), solid = " << nSolid << endl;

    if (nFluidTot == 0 || (nSolid == 0 && !hasShells))
    {
        FatalErrorInFunction
            << "Need fluid cells and either solid cells or shells (fluid="
            << nFluidTot << ", solid=" << nSolid
            << ", hasShells=" << hasShells << ")" << exit(FatalError);
    }

    // Step C: Extract every fluid region sub-mesh
    forAll(fluidRegions, ri)
    {
        const word& rName = fluidRegions[ri];
        const word ifPatch =
            (fluidRegions.size() == 1)
          ? defaultInterfacePatch
          : word(rName + "_to_solid");

        extractFluidSubMesh
        (
            mesh,
            runTime,
            cellRegionId,
            ri,
            rName,
            ifPatch
        );
    }

    // Step D: Write 0/cellWeights if requested
    if (args.optionFound("cellWeights"))
    {
        scalar userFluidWeight = 10;
        const bool hasUserFluidWeight =
            args.optionReadIfPresent("fluidWeight", userFluidWeight);
        scalar solidWeight = 1;
        args.optionReadIfPresent("solidWeight", solidWeight);
        if (solidWeight <= 0 || (hasUserFluidWeight && userFluidWeight <= 0))
        {
            FatalErrorInFunction
                << "fluidWeight and solidWeight must be strictly positive."
                << exit(FatalError);
        }

        writeDecompositionWeights
        (
            mesh,
            runTime,
            cellRegionId,
            fluidRegions,
            fluidCounts,
            hasUserFluidWeight,
            userFluidWeight,
            solidWeight
        );
    }

    Info<< "End" << endl;
    return 0;
}


// ************************************************************************* //
