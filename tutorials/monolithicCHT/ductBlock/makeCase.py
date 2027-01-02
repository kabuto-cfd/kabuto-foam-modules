#!/usr/bin/env python3
"""Generate 3-D duct heated aluminium block cases for monolithic CHT tutorial."""
import re
import shutil
import sys
from pathlib import Path

KAPPA_S = 200.0
Q_WATT = 5.0
MU = 1.8e-5
CP = 1005.0
PR = 0.71
TIN = 300.0
UIN = 1.0
P0 = 101325.0


def header(cls: str, obj: str) -> str:
    return (
        "FoamFile\n"
        "{\n"
        "    format      ascii;\n"
        f"    class       {cls};\n"
        f"    object      {obj};\n"
        "}\n"
    )


def duct_block_mesh_dict() -> str:
    xs = [0.0, 0.03, 0.06, 0.12]
    ys = [0.0, 0.015, 0.03]
    zs = [0.0, 0.0075, 0.0225, 0.03]
    nx = [10, 10, 18]
    ny = [8, 10]
    nz = [6, 8, 6]
    gx = [0.25, 1.0, 4.0]
    gy = [1.0, 4.0]
    gz = [0.3, 1.0, 3.3333]

    def vid(ix: int, iy: int, iz: int) -> int:
        return ix + 4 * (iy + 3 * iz)

    verts = []
    for z in zs:
        for y in ys:
            for x in xs:
                verts.append(f"    ({x:g} {y:g} {z:g})")

    blocks = []
    inlet_f, outlet_f, bottom_f, other_f = [], [], [], []
    for iz in range(3):
        for iy in range(2):
            for ix in range(3):
                v0 = vid(ix, iy, iz)
                v1 = vid(ix + 1, iy, iz)
                v2 = vid(ix + 1, iy + 1, iz)
                v3 = vid(ix, iy + 1, iz)
                v4 = vid(ix, iy, iz + 1)
                v5 = vid(ix + 1, iy, iz + 1)
                v6 = vid(ix + 1, iy + 1, iz + 1)
                v7 = vid(ix, iy + 1, iz + 1)
                zone = "solid" if (ix == 1 and iy == 0 and iz == 1) else "fluid"
                blocks.append(
                    f"    hex ({v0} {v1} {v2} {v3} {v4} {v5} {v6} {v7}) {zone} "
                    f"({nx[ix]} {ny[iy]} {nz[iz]}) simpleGrading ({gx[ix]:g} {gy[iy]:g} {gz[iz]:g})"
                )
                if ix == 0:
                    inlet_f.append(f"({v0} {v4} {v7} {v3})")
                if ix == 2:
                    outlet_f.append(f"({v1} {v2} {v6} {v5})")
                if iy == 0:
                    bottom_f.append(f"({v0} {v1} {v5} {v4})")
                if iy == 1:
                    other_f.append(f"({v3} {v7} {v6} {v2})")
                if iz == 0:
                    other_f.append(f"({v0} {v3} {v2} {v1})")
                if iz == 2:
                    other_f.append(f"({v4} {v5} {v6} {v7})")

    return header("dictionary", "blockMeshDict") + (
        "scale 1;\nvertices\n(\n"
        + "\n".join(verts)
        + "\n);\nblocks\n(\n"
        + "\n".join(blocks)
        + "\n);\nboundary\n(\n"
        + "    inlet { type patch; faces (\n        " + "\n        ".join(inlet_f) + "\n    ); }\n"
        + "    outlet { type patch; faces (\n        " + "\n        ".join(outlet_f) + "\n    ); }\n"
        + "    walls { type wall; faces (\n        " + "\n        ".join(bottom_f + other_f) + "\n    ); }\n"
        + ");\n"
    )


def control_dict(end_time: int, start_from: str = "startTime", write_interval: int = 150) -> str:
    return header("dictionary", "controlDict") + f"""
application     foamMultiRun;
regionSolvers
{{
    fluid       monolithicFluid;
    region0     monolithicEnergy;
}}
startFrom       {start_from};
startTime       0;
stopAt          endTime;
endTime         {end_time};
deltaT          1;
writeControl    timeStep;
writeInterval   {write_interval};
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
functions
{{
    T_mean_solid
    {{
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        cellZone        solid;
        fields          (T);
        operation       volAverage;
        writeFields     false;
        log             false;
    }}
    heat_inlet
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        patch           inlet;
        fields          (h);
        weightField     phi;
        operation       sum;
        writeFields     false;
        log             false;
    }}
    heat_outlet
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        patch           outlet;
        fields          (h);
        weightField     phi;
        operation       sum;
        writeFields     false;
        log             false;
    }}
}}
"""


def make_case(case_dir: Path, mode: str, end_time: int) -> None:
    if mode == "restart_cont":
        (case_dir / "system/controlDict").write_text(
            control_dict(end_time, start_from="latestTime", write_interval=50),
            encoding="utf-8",
        )
        return

    if mode == "parallel_decomp":
        # Put all solid cells + second half of fluid on rank 0, first half of
        # fluid on rank 1 so hundreds of solid-fluid interface faces cross processor0to1.
        cz_text = (case_dir / "constant/polyMesh/cellZones").read_text(encoding="utf-8")
        m_sol = re.search(r"\bsolid\s*\{[^}]*cellLabels\s+List<label>\s+\d+\s*\(([^)]*)\)", cz_text, re.S)
        m_flu = re.search(r"\bfluid\s*\{[^}]*cellLabels\s+List<label>\s+\d+\s*\(([^)]*)\)", cz_text, re.S)
        if not m_sol or not m_flu:
            raise SystemExit("Could not parse solid/fluid cellZones for parallel_decomp")
        solid_ids = {int(x) for x in m_sol.group(1).split()}
        fluid_ids = [int(x) for x in m_flu.group(1).split()]
        n_total = len(solid_ids) + len(fluid_ids)
        ranks = [0] * n_total
        for cid in fluid_ids[: len(fluid_ids) // 2]:
            ranks[cid] = 1
        (case_dir / "constant/cellDecomposition").write_text(
            header("labelList", "cellDecomposition")
            + f"{n_total}\n(\n"
            + "\n".join(str(r) for r in ranks)
            + "\n)\n",
            encoding="utf-8",
        )
        return

    if case_dir.exists():
        shutil.rmtree(case_dir)

    write_int = 50 if mode == "restart" else end_time
    files = {
        "system/blockMeshDict": duct_block_mesh_dict(),
        "system/controlDict": control_dict(end_time, "startTime", write_int),
        "system/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default leastSquares; }
divSchemes
{
    default          none;
    div(phiCp,T)     bounded Gauss limitedLinear 1;
}
laplacianSchemes
{
    default                  Gauss linear uncorrected;
    laplacian(kappaFace,T)   Gauss linear uncorrected;
}
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
        "system/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    T
    {
        solver          PBiCGStab;
        preconditioner
        {
            preconditioner  GAMG;
            smoother        DILUGaussSeidel;
        }
        tolerance       1e-8;
        relTol          0.01;
    }
}
SIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; } }
""",
        "system/fluid/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default leastSquares; }
divSchemes
{
    default          none;
    div(phi,U)       bounded Gauss linearUpwind grad(U);
    div(phi,h)       bounded Gauss limitedLinear 1;
    div(phi,K)       bounded Gauss linearUpwind grad(U);
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default corrected; }
""",
        "system/fluid/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0.01; }
}
SIMPLE { nNonOrthogonalCorrectors 0; }
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors
{
    fields    { p 0.3; rho 0.5; }
    equations { U 0.7; }
}
""",
        "constant/solidProperties": header("dictionary", "solidProperties") + f"""
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (solid);
includeKineticEnergy    true;
includeBuoyancyWork     true;
interfaceNonOrthoMask   true;
default
{{
    rho     2700;
    Cv      900;
    kappa   {KAPPA_S};
}}
zones
{{
    solid   {{ kappa {KAPPA_S}; Q {Q_WATT}; }}
}}
""",
        "constant/fluid/physicalProperties": header("dictionary", "physicalProperties") + f"""
thermoType
{{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleEnthalpy;
}}
mixture
{{
    specie          {{ molWeight 28.96; }}
    thermodynamics  {{ Cp {CP}; hf 0; }}
    transport       {{ mu {MU}; Pr {PR}; }}
}}
""",
        "constant/fluid/momentumTransport": header("dictionary", "momentumTransport") + "simulationType laminar;\n",
        "constant/fluid/thermophysicalTransport": header("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
        "0/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN};
boundaryField
{{
    inlet  {{ type fixedValue; value uniform {TIN}; }}
    outlet {{ type inletOutlet; inletValue uniform {TIN}; value uniform {TIN}; }}
    walls  {{ type zeroGradient; }}
}}
""",
        "0/fluid/U": header("volVectorField", "U") + f"""
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform ({UIN} 0 0);
boundaryField
{{
    inlet          {{ type fixedValue; value uniform ({UIN} 0 0); }}
    outlet         {{ type inletOutlet; inletValue uniform (0 0 0); value uniform ({UIN} 0 0); }}
    walls          {{ type noSlip; }}
    fluid_to_solid {{ type noSlip; }}
}}
""",
        "0/fluid/p": header("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P0};
boundaryField
{{
    inlet          {{ type zeroGradient; }}
    outlet         {{ type fixedValue; value uniform {P0}; }}
    walls          {{ type zeroGradient; }}
    fluid_to_solid {{ type zeroGradient; }}
}}
""",
        "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN};
boundaryField
{{
    inlet          {{ type fixedValue; value uniform {TIN}; }}
    outlet         {{ type zeroGradient; }}
    walls          {{ type zeroGradient; }}
    fluid_to_solid {{ type fixedValue; value uniform {TIN}; }}
}}
""",
    }

    if mode == "parallel":
        # Manual 2-rank split placing solid-fluid interface faces directly on processor0to1
        files["system/decomposeParDict"] = header("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          manual;
manualCoeffs
{
    dataFile    "cellDecomposition";
}
"""
        files["system/fluid/decomposeParDict"] = header("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          manual;
manualCoeffs
{
    dataFile    "cellDecomposition";
}
"""

    for rel, text in files.items():
        p = case_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    make_case(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
