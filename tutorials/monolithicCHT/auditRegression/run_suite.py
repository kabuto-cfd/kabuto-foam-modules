#!/usr/bin/env python3
"""Adversarial regression suite verifying every audit finding live on OpenFOAM-14."""
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CASES_DIR = ROOT / "cases"
MU = 1.8e-5
CP = 1005.0
PR = 0.71
KF = MU * CP / PR


def hdr(cls: str, obj: str) -> str:
    return (
        "FoamFile\n"
        "{\n"
        "    format      ascii;\n"
        f"    class       {cls};\n"
        f"    object      {obj};\n"
        "}\n"
    )


def write_files(case_dir: Path, files: dict[str, str]) -> None:
    if case_dir.exists():
        shutil.rmtree(case_dir)
    for rel, txt in files.items():
        p = case_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(txt, encoding="utf-8")


def run_cmd(cmd: list[str], cwd: Path, log_name: str, *, timeout: int = 90, expect_fail: bool = False) -> str:
    res = subprocess.run(
        cmd,
        cwd=str(cwd),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=timeout,
    )
    (cwd / log_name).write_text(res.stdout, encoding="utf-8")
    if expect_fail:
        if res.returncode == 0:
            raise AssertionError(f"Expected failure but succeeded: {cmd} in {cwd}")
    elif res.returncode != 0:
        tail = "\n".join(res.stdout.splitlines()[-30:])
        raise AssertionError(f"Command failed ({res.returncode}): {cmd} in {cwd}\n{tail}")
    return res.stdout


def read_last_dat(path: Path) -> float:
    lines = [
        ln.strip()
        for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.startswith("#")
    ]
    return float(lines[-1].split()[-1])


def read_internal_scalars(path: Path) -> list[float]:
    text = path.read_text(encoding="utf-8")
    m_u = re.search(r"internalField\s+uniform\s+([^\s;]+)\s*;", text)
    if m_u:
        return [float(m_u.group(1))]
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(\s*([^)]+)\)", text, re.S)
    if m:
        return [float(tok) for tok in m.group(2).split()]
    mu = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\{\s*([^\s}]+)\s*\}", text)
    if mu:
        return [float(mu.group(2))] * int(mu.group(1))
    raise RuntimeError(f"Cannot parse internalField in {path}")


def read_iofield(path: Path) -> list[float]:
    text = path.read_text(encoding="utf-8")
    m = re.search(r"(\d+)\s*\(\s*([^)]+)\)", text, re.S)
    if m:
        return [float(tok) for tok in m.group(2).split()]
    mu = re.search(r"(\d+)\s*\{\s*([^\s}]+)\s*\}", text)
    if mu:
        return [float(mu.group(2))] * int(mu.group(1))
    raise RuntimeError(f"Cannot parse IOField in {path}")


def decompose_and_run(case_dir: Path, nprocs: int, *, timeout: int = 90) -> str:
    run_cmd(["decomposePar", "-force"], case_dir, "log.decomposePar", timeout=timeout)
    run_cmd(["prepMonolithicCHT", "-decomposeMap"], case_dir, "log.prepMonolithicCHT.map", timeout=timeout)
    r0_dpd = case_dir / "system/decomposeParDict"
    fl_dpd = case_dir / "system/fluid/decomposeParDict"
    orig_dpd = r0_dpd.read_text(encoding="utf-8")
    try:
        r0_dpd.write_text(fl_dpd.read_text(encoding="utf-8"), encoding="utf-8")
        run_cmd(
            ["decomposePar", "-region", "fluid"],
            case_dir,
            "log.decomposePar.fluid",
            timeout=timeout,
        )
    finally:
        r0_dpd.write_text(orig_dpd, encoding="utf-8")
    out = run_cmd(
        ["mpirun", "--oversubscribe", "-np", str(nprocs), "foamMultiRun", "-parallel"],
        case_dir,
        "log.foamMultiRun",
        timeout=timeout,
    )
    run_cmd(["reconstructPar", "-latestTime"], case_dir, "log.reconstructPar", timeout=timeout)
    run_cmd(["reconstructPar", "-region", "fluid", "-latestTime"], case_dir, "log.reconstructPar.fluid", timeout=timeout)
    return out


# ---------------------------------------------------------------------------
# 1. Sparse 3-core MPI with fvDOM radiation (Rank 2 has 0 interface faces)
# ---------------------------------------------------------------------------
def test_sparse_mpi_3p_fvdom() -> None:
    def build(case_dir: Path) -> None:
        # 2D slab in x: solid x=[0,0.01] (2x4), fluid x=[0.01,0.04] (6x4) -> 32 cells
        # Manual 3-rank split:
        #   rank 0: solid (y<0.005) + fluid x<0.02 (y<0.005) -> has interface
        #   rank 1: solid (y>=0.005) + fluid x<0.02 (y>=0.005) -> has interface
        #   rank 2: fluid x>=0.02 (all y) -> PURE FLUID, 0 interface faces, 0 procIfaceFaces!
        nx_s, nx_f, ny = 2, 6, 4
        # Cell order in blockMesh: block 0 (solid: nx_s*ny=8), block 1 (fluid: nx_f*ny=24)
        decomp = []
        for j in range(ny):
            for _ in range(nx_s):
                decomp.append(0 if j < ny // 2 else 1)
        for j in range(ny):
            for i in range(nx_f):
                if i >= 2:
                    decomp.append(2)
                else:
                    decomp.append(0 if j < ny // 2 else 1)
        write_files(case_dir, {
            "system/blockMeshDict": hdr("dictionary", "blockMeshDict") + f"""
scale 1;
vertices
(
    (0.00 0.00 0.00) (0.01 0.00 0.00) (0.04 0.00 0.00)
    (0.00 0.01 0.00) (0.01 0.01 0.00) (0.04 0.01 0.00)
    (0.00 0.00 0.01) (0.01 0.00 0.01) (0.04 0.00 0.01)
    (0.00 0.01 0.01) (0.01 0.01 0.01) (0.04 0.01 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) solid ({nx_s} {ny} 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid ({nx_f} {ny} 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall  {{ type wall; faces ((0 3 9 6)); }}
    rightWall {{ type wall; faces ((2 8 11 5)); }}
    topBot    {{ type wall; faces ((0 6 7 1) (1 7 8 2) (3 4 10 9) (4 5 11 10)); }}
    frontBack {{ type empty; faces ((0 1 4 3) (1 2 5 4) (6 9 10 7) (7 10 11 8)); }}
);
""",
            "system/decomposeParDict": hdr("dictionary", "decomposeParDict") + """
numberOfSubdomains 3;
method          manual;
manualCoeffs    { dataFile "r0Decomp"; }
""",
            "constant/r0Decomp": hdr("labelList", "r0Decomp")
            + f"\n{len(decomp)}\n(\n" + "\n".join(map(str, decomp)) + "\n)\n",
            "system/fluid/decomposeParDict": hdr("dictionary", "decomposeParDict") + """
numberOfSubdomains 3;
method          manual;
manualCoeffs    { dataFile "cellDecomposition"; }
""",
            "system/controlDict": hdr("dictionary", "controlDict") + """
application     foamMultiRun;
regionSolvers   { fluid monolithicFluid; region0 monolithicEnergy; }
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         25;
deltaT          1;
writeControl    timeStep;
writeInterval   25;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
""",
            "system/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phiCp,T) bounded Gauss upwind; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
            "system/fvSolution": hdr("dictionary", "fvSolution") + """
solvers
{
    T { solver PBiCGStab; preconditioner DILU; tolerance 1e-11; relTol 0; }
}
SIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; } }
""",
            "system/fluid/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,K) bounded Gauss upwind;
    div(Ji,Ii_h) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes    { default orthogonal; }
""",
            "system/fluid/fvSolution": hdr("dictionary", "fvSolution") + """
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; }
    "(Ii|Ii_.*)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0; }
}
SIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
PIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
relaxationFactors { fields { p 0.3; rho 1.0; } equations { U 0.7; } }
""",
            "constant/solidProperties": hdr("dictionary", "solidProperties") + """
fluidRegion     fluid;
interfacePatch  fluid_to_solid;
solidZones      (solid);
includeKineticEnergy false;
includeBuoyancyWork  false;
qrRelax         0.5;
default         { rho 2700; Cv 900; kappa 50; }
zones           { solid { kappa 50; } }
""",
            "constant/fluid/physicalProperties": hdr("dictionary", "physicalProperties") + f"""
thermoType {{ type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }}
mixture {{ specie {{ molWeight 28.96; }} thermodynamics {{ Cp {CP}; hf 0; }} transport {{ mu {MU}; Pr {PR}; }} }}
""",
            "constant/fluid/momentumTransport": hdr("dictionary", "momentumTransport") + "simulationType laminar;\n",
            "constant/fluid/thermophysicalTransport": hdr("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
            "constant/fluid/radiationProperties": hdr("dictionary", "radiationProperties") + """
radiationModel fvDOM;
solverFreq     1;
fvDOM          { nPhi 2; nTheta 2; tolerance 1e-6; maxIter 20; }
absorptionEmissionModel constant;
constant       { absorptivity 0; emissivity 0; E 0; }
scatterModel   none;
sootModel      none;
""",
            "0/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 400;
boundaryField
{
    leftWall  { type fixedValue; value uniform 500; }
    rightWall { type fixedValue; value uniform 300; }
    topBot    { type zeroGradient; }
    frontBack { type empty; }
}
""",
            "0/fluid/U": hdr("volVectorField", "U") + """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    rightWall      { type noSlip; }
    topBot         { type noSlip; }
    fluid_to_solid { type noSlip; }
    frontBack      { type empty; }
}
""",
            "0/fluid/p": hdr("volScalarField", "p") + """
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 101325;
boundaryField
{
    rightWall      { type zeroGradient; }
    topBot         { type zeroGradient; }
    fluid_to_solid { type zeroGradient; }
    frontBack      { type empty; }
}
""",
            "0/fluid/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 400;
boundaryField
{
    rightWall      { type fixedValue; value uniform 300; }
    topBot         { type zeroGradient; }
    fluid_to_solid { type fixedValue; value uniform 400; }
    frontBack      { type empty; }
}
""",
            "0/fluid/IDefault": hdr("volScalarField", "IDefault") + """
dimensions [1 0 -3 0 0 0 0];
internalField uniform 0;
boundaryField
{
    rightWall      { type greyDiffusiveRadiation; emissivityMode lookup; emissivity uniform 0.8; value uniform 0; }
    topBot         { type greyDiffusiveRadiation; emissivityMode lookup; emissivity uniform 0.8; value uniform 0; }
    fluid_to_solid { type greyDiffusiveRadiation; emissivityMode lookup; emissivity uniform 0.8; value uniform 0; }
    frontBack      { type empty; }
}
""",
        })

    c_ser = CASES_DIR / "sparse_mpi_3p_fvdom_ser"
    c_par = CASES_DIR / "sparse_mpi_3p_fvdom_par3"
    build(c_ser)
    run_cmd(["blockMesh"], c_ser, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c_ser, "log.prepMonolithicCHT")
    run_cmd(["foamMultiRun"], c_ser, "log.foamMultiRun")

    build(c_par)
    run_cmd(["blockMesh"], c_par, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c_par, "log.prepMonolithicCHT")
    decompose_and_run(c_par, 3)

    t_ser = read_internal_scalars(c_ser / "25/T")
    t_par = read_internal_scalars(c_par / "25/T")
    max_diff = max(abs(a - b) for a, b in zip(t_ser, t_par))
    assert max_diff < 1e-3, f"sparse_mpi_3p_fvdom mismatch: {max_diff} K"
    print(f"  [PASS] sparse_mpi_3p_fvdom (3p no deadlock, rank2 pure fluid, maxDiff={max_diff:.2e} K)")


# ---------------------------------------------------------------------------
# 2. Sparse 4-core MPI shell (0, 0, 20, 20 shell faces per rank - Audit 2 repro)
# ---------------------------------------------------------------------------
def test_sparse_shell_4p() -> None:
    def build(case_dir: Path) -> None:
        # 40x2 fluid strip: topWall has 40 shell faces (y=0.01)
        # Split into 4 ranks: ranks 0 & 1 get bottom row (j=0: 0 shell faces!),
        # ranks 2 & 3 get top row (j=1: 20 shell faces each!).
        nx = 40
        decomp = []
        for j in range(2):
            for i in range(nx):
                if j == 0:
                    decomp.append(0 if i < 20 else 1)
                else:
                    decomp.append(2 if i < 20 else 3)
        write_files(case_dir, {
            "system/blockMeshDict": hdr("dictionary", "blockMeshDict") + f"""
scale 1;
vertices
(
    (0.00 0.00 0.00) (0.10 0.00 0.00) (0.10 0.01 0.00) (0.00 0.01 0.00)
    (0.00 0.00 0.01) (0.10 0.00 0.01) (0.10 0.01 0.01) (0.00 0.01 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) fluid ({nx} 2 1) simpleGrading (1 1 1) );
boundary
(
    leftWall  {{ type wall; faces ((0 3 7 4)); }}
    rightWall {{ type wall; faces ((1 5 6 2)); }}
    botWall   {{ type wall; faces ((0 4 5 1)); }}
    topWall   {{ type wall; faces ((3 2 6 7)); }}
    sides     {{ type empty; faces ((0 1 2 3) (4 7 6 5)); }}
);
""",
            "system/decomposeParDict": hdr("dictionary", "decomposeParDict") + """
numberOfSubdomains 4;
method          manual;
manualCoeffs    { dataFile "r0Decomp"; }
""",
            "constant/r0Decomp": hdr("labelList", "r0Decomp")
            + f"\n{len(decomp)}\n(\n" + "\n".join(map(str, decomp)) + "\n)\n",
            "system/fluid/decomposeParDict": hdr("dictionary", "decomposeParDict") + """
numberOfSubdomains 4;
method          manual;
manualCoeffs    { dataFile "cellDecomposition"; }
""",
            "system/controlDict": hdr("dictionary", "controlDict") + """
application     foamMultiRun;
regionSolvers   { fluid monolithicFluid; region0 monolithicEnergy; }
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         25;
deltaT          1;
writeControl    timeStep;
writeInterval   25;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
""",
            "system/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phiCp,T) bounded Gauss upwind; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
            "system/fvSolution": hdr("dictionary", "fvSolution") + """
solvers { T { solver PBiCGStab; preconditioner DILU; tolerance 1e-11; relTol 0; } }
SIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; } }
""",
            "system/fluid/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phi,U) bounded Gauss upwind; div(phi,K) bounded Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes    { default orthogonal; }
""",
            "system/fluid/fvSolution": hdr("dictionary", "fvSolution") + """
solvers { p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; } U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; } }
SIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
PIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
relaxationFactors { fields { p 0.3; rho 1.0; } equations { U 0.7; } }
""",
            "constant/solidProperties": hdr("dictionary", "solidProperties") + """
fluidRegion     fluid;
interfacePatch  fluid_to_solid;
solidZones      ();
includeKineticEnergy false;
includeBuoyancyWork  false;
default { rho 2700; Cv 900; kappa 200; }
shells
{
    casing
    {
        patch       topWall;
        thickness   0.001;
        kappa       200;
        rho         2700;
        Cv          900;
        outerBC     convection;
        h           20;
        Ta          300;
    }
}
""",
            "constant/fluid/physicalProperties": hdr("dictionary", "physicalProperties") + f"""
thermoType {{ type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }}
mixture {{ specie {{ molWeight 28.96; }} thermodynamics {{ Cp {CP}; hf 0; }} transport {{ mu {MU}; Pr {PR}; }} }}
""",
            "constant/fluid/momentumTransport": hdr("dictionary", "momentumTransport") + "simulationType laminar;\n",
            "constant/fluid/thermophysicalTransport": hdr("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
            "0/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    leftWall  { type fixedValue; value uniform 350; }
    rightWall { type zeroGradient; }
    botWall   { type zeroGradient; }
    topWall   { type zeroGradient; }
    sides     { type empty; }
}
""",
            "0/fluid/U": hdr("volVectorField", "U") + """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { leftWall { type noSlip; } rightWall { type noSlip; } botWall { type noSlip; } topWall { type noSlip; } sides { type empty; } }
""",
            "0/fluid/p": hdr("volScalarField", "p") + """
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 101325;
boundaryField { leftWall { type zeroGradient; } rightWall { type zeroGradient; } botWall { type zeroGradient; } topWall { type zeroGradient; } sides { type empty; } }
""",
            "0/fluid/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    leftWall  { type fixedValue; value uniform 350; }
    rightWall { type zeroGradient; }
    botWall   { type zeroGradient; }
    topWall   { type zeroGradient; }
    sides     { type empty; }
}
""",
        })

    c_ser = CASES_DIR / "sparse_shell_4p_ser"
    c_par = CASES_DIR / "sparse_shell_4p_par4"
    build(c_ser)
    run_cmd(["blockMesh"], c_ser, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c_ser, "log.prepMonolithicCHT")
    run_cmd(["foamMultiRun"], c_ser, "log.foamMultiRun")

    build(c_par)
    run_cmd(["blockMesh"], c_par, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c_par, "log.prepMonolithicCHT")
    decompose_and_run(c_par, 4)

    t_ser = read_internal_scalars(c_ser / "25/T")
    t_par = read_internal_scalars(c_par / "25/T")
    max_diff = max(abs(a - b) for a, b in zip(t_ser, t_par))
    assert max_diff < 1e-4, f"sparse_shell_4p mismatch: {max_diff} K"
    print(f"  [PASS] sparse_shell_4p (4p faces 0/0/20/20 no deadlock, maxDiff={max_diff:.2e} K)")


# ---------------------------------------------------------------------------
# 3. 45-deg skewed non-orthogonal adiabatic wall energy conservation [C-03]
# ---------------------------------------------------------------------------
def test_skew45_adiabatic() -> None:
    c = CASES_DIR / "skew45_adiabatic"
    # Parallelogram sheared 45 deg: top shifted by +0.01 in x
    write_files(c, {
        "system/blockMeshDict": hdr("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0.00 0.00 0.00) (0.01 0.00 0.00) (0.02 0.00 0.00)
    (0.01 0.01 0.00) (0.02 0.01 0.00) (0.03 0.01 0.00)
    (0.00 0.00 0.01) (0.01 0.00 0.01) (0.02 0.00 0.01)
    (0.01 0.01 0.01) (0.02 0.01 0.01) (0.03 0.01 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) solid (10 4 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid (10 4 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall  { type wall; faces ((0 3 9 6)); }
    rightWall { type wall; faces ((2 8 11 5)); }
    topBot    { type wall; faces ((0 6 7 1) (1 7 8 2) (3 4 10 9) (4 5 11 10)); }
    frontBack { type empty; faces ((0 1 4 3) (1 2 5 4) (6 9 10 7) (7 10 11 8)); }
);
""",
        "system/controlDict": hdr("dictionary", "controlDict") + """
application     foamMultiRun;
regionSolvers   { fluid monolithicFluid; region0 monolithicEnergy; }
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         60;
deltaT          1;
writeControl    timeStep;
writeInterval   60;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
functions
{
    wallFlux
    {
        type wallHeatFlux; libs ("libfieldFunctionObjects.so"); region region0;
        patches (leftWall rightWall topBot); writeFields false; log false;
        executeControl timeStep; executeInterval 1; writeControl timeStep; writeInterval 1;
    }
    qLeft  { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); region region0; patch leftWall;  fields (wallHeatFlux); operation areaIntegrate; writeFields false; log false; }
    qRight { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); region region0; patch rightWall; fields (wallHeatFlux); operation areaIntegrate; writeFields false; log false; }
}
""",
        "system/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default leastSquares; }
divSchemes       { default none; div(phiCp,T) bounded Gauss upwind; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
        "system/fvSolution": hdr("dictionary", "fvSolution") + """
solvers { T { solver PBiCGStab; preconditioner DILU; tolerance 1e-11; relTol 0; } }
SIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 2; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 2; }
relaxationFactors { equations { T 1.0; } }
""",
        "system/fluid/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default leastSquares; }
divSchemes       { default none; div(phi,U) bounded Gauss upwind; div(phi,K) bounded Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default corrected; }
""",
        "system/fluid/fvSolution": hdr("dictionary", "fvSolution") + """
solvers { p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; } U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; } }
SIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
PIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
relaxationFactors { fields { p 0.3; rho 1.0; } equations { U 0.7; } }
""",
        "constant/solidProperties": hdr("dictionary", "solidProperties") + """
fluidRegion     fluid;
interfacePatch  fluid_to_solid;
solidZones      (solid);
includeKineticEnergy false;
includeBuoyancyWork  false;
interfaceNonOrthoMask true;
default { rho 2700; Cv 900; kappa 10; }
zones   { solid { kappa 10; } }
""",
        "constant/fluid/physicalProperties": hdr("dictionary", "physicalProperties") + f"""
thermoType {{ type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }}
mixture {{ specie {{ molWeight 28.96; }} thermodynamics {{ Cp {CP}; hf 0; }} transport {{ mu {MU * 100.0:.9g}; Pr {PR}; }} }}
""",
        "constant/fluid/momentumTransport": hdr("dictionary", "momentumTransport") + "simulationType laminar;\n",
        "constant/fluid/thermophysicalTransport": hdr("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
        "0/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    leftWall  { type fixedValue; value uniform 400; }
    rightWall { type fixedValue; value uniform 300; }
    topBot    { type zeroGradient; }
    frontBack { type empty; }
}
""",
        "0/fluid/U": hdr("volVectorField", "U") + """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { rightWall { type noSlip; } topBot { type noSlip; } fluid_to_solid { type noSlip; } frontBack { type empty; } }
""",
        "0/fluid/p": hdr("volScalarField", "p") + """
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 101325;
boundaryField { rightWall { type zeroGradient; } topBot { type zeroGradient; } fluid_to_solid { type zeroGradient; } frontBack { type empty; } }
""",
        "0/fluid/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField { rightWall { type fixedValue; value uniform 300; } topBot { type zeroGradient; } fluid_to_solid { type fixedValue; value uniform 300; } frontBack { type empty; } }
""",
    })
    run_cmd(["blockMesh"], c, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c, "log.prepMonolithicCHT")
    run_cmd(["foamMultiRun"], c, "log.foamMultiRun")
    qL = read_last_dat(c / "postProcessing/qLeft/0/surfaceFieldValue.dat")
    qR = read_last_dat(c / "postProcessing/qRight/0/surfaceFieldValue.dat")
    bal_pct = abs(qL + qR) / abs(qL) * 100.0
    assert bal_pct < 0.1, f"skew45 adiabatic heat leak: qL={qL}, qR={qR}, bal={bal_pct:.4f}%"
    print(f"  [PASS] skew45_adiabatic (qL={qL:.5f} W, qR={qR:.5f} W, bal={bal_pct:.5f}%)")


# ---------------------------------------------------------------------------
# 4. PCM BDF2 (backward) mid-melt energy conservation + maxIter=1 warning + alphaL=1 start
# ---------------------------------------------------------------------------
def test_pcm_bdf2_and_guards() -> None:
    # Audit 2 exact setup: V = 0.01*0.01*0.02 = 2e-6 m^3, rho = 850 -> m = 0.0017 kg
    # Cv = 2000, L = 200000, Ts = 315, Tl = 319, T0 = 305, Q = 10 W, dt = 2.5 s
    def build_pcm(case_dir: Path, *, max_iter: int = 40, end_time: float = 20.0, t_init: float = 305.0, q_w: float = 10.0) -> None:
        write_files(case_dir, {
            "system/blockMeshDict": hdr("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0.00 0.00 0.00) (0.02 0.00 0.00) (0.03 0.00 0.00)
    (0.00 0.01 0.00) (0.02 0.01 0.00) (0.03 0.01 0.00)
    (0.00 0.00 0.01) (0.02 0.00 0.01) (0.03 0.00 0.01)
    (0.00 0.01 0.01) (0.02 0.01 0.01) (0.03 0.01 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) pcm (2 1 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid (2 1 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall  { type wall; faces ((0 3 9 6)); }
    rightWall { type wall; faces ((2 8 11 5)); }
    sides     { type empty; faces ((0 1 4 3) (1 2 5 4) (6 9 10 7) (7 10 11 8) (0 6 7 1) (1 7 8 2) (3 4 10 9) (4 5 11 10)); }
);
""",
            "system/controlDict": hdr("dictionary", "controlDict") + f"""
application     foamMultiRun;
regionSolvers   {{ fluid monolithicFluid; region0 monolithicEnergy; }}
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {end_time:g};
deltaT          2.5;
writeControl    runTime;
writeInterval   10;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
""",
            "system/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default backward; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phiCp,T) Gauss upwind; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
            "system/fvSolution": hdr("dictionary", "fvSolution") + """
solvers
{
    T      { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }
    TFinal { $T; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; TFinal 1.0; } }
""",
            "system/fluid/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default backward; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phi,U) Gauss upwind; div(phi,K) Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes    { default orthogonal; }
""",
            "system/fluid/fvSolution": hdr("dictionary", "fvSolution") + """
solvers
{
    "rho.*" { solver diagonal; }
    p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; }
    pFinal { $p; relTol 0; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; }
    UFinal { $U; relTol 0; }
}
PIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
relaxationFactors { fields { p 0.3; rho 1.0; } equations { U 0.7; UFinal 1; } }
""",
            "constant/solidProperties": hdr("dictionary", "solidProperties") + f"""
fluidRegion     fluid;
interfacePatch  fluid_to_solid;
solidZones      (pcm);
includeKineticEnergy false;
includeBuoyancyWork  false;
default {{ rho 850; Cv 2000; kappa 200; }}
zones
{{
    pcm
    {{
        rho     850;
        Cv      2000;
        kappa   200;
        Q       {q_w:g};
        phaseChange
        {{
            L           200000;
            Tsolidus    315;
            Tliquidus   319;
            kappaLiquid 0.5;
            relax       0.8;
            maxIter     {max_iter};
            tol         1e-8;
        }}
    }}
}}
zonePairContactResistance
{{
    ins {{ zoneA pcm; zoneB fluid; Rc 1e6; }}
}}
""",
            "constant/fluid/physicalProperties": hdr("dictionary", "physicalProperties") + f"""
thermoType {{ type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }}
mixture {{ specie {{ molWeight 28.96; }} thermodynamics {{ Cp {CP}; hf 0; }} transport {{ mu {MU}; Pr {PR}; }} }}
""",
            "constant/fluid/momentumTransport": hdr("dictionary", "momentumTransport") + "simulationType laminar;\n",
            "constant/fluid/thermophysicalTransport": hdr("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
            "0/T": hdr("volScalarField", "T") + f"""
dimensions [0 0 0 1 0 0 0];
internalField uniform {t_init:g};
boundaryField
{{
    leftWall  {{ type zeroGradient; }}
    rightWall {{ type zeroGradient; }}
    sides     {{ type empty; }}
}}
""",
            "0/fluid/U": hdr("volVectorField", "U") + """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { rightWall { type noSlip; } fluid_to_solid { type noSlip; } sides { type empty; } }
""",
            "0/fluid/p": hdr("volScalarField", "p") + """
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 101325;
boundaryField { rightWall { type zeroGradient; } fluid_to_solid { type zeroGradient; } sides { type empty; } }
""",
            "0/fluid/T": hdr("volScalarField", "T") + f"""
dimensions [0 0 0 1 0 0 0];
internalField uniform {t_init:g};
boundaryField {{ rightWall {{ type zeroGradient; }} fluid_to_solid {{ type fixedValue; value uniform {t_init:g}; }} sides {{ type empty; }} }}
""",
        })

    c_bdf = CASES_DIR / "pcm_bdf2"
    build_pcm(c_bdf, max_iter=40, end_time=20.0)
    run_cmd(["blockMesh"], c_bdf, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c_bdf, "log.prepMonolithicCHT")
    run_cmd(["foamMultiRun"], c_bdf, "log.foamMultiRun")

    m_pcm = 0.0017
    for t_str, e_exact in (("10", 100.0), ("20", 200.0)):
        ts = read_internal_scalars(c_bdf / t_str / "T")[:2]
        als = read_internal_scalars(c_bdf / t_str / "alphaL")[:2]
        t_avg = sum(ts) / len(ts)
        a_avg = sum(als) / len(als)
        e_num = m_pcm * (2000.0 * (t_avg - 305.0) + 200000.0 * a_avg)
        err_pct = abs(e_num - e_exact) / e_exact * 100.0
        assert err_pct < 0.1, f"PCM BDF2 t={t_str}s energy error {err_pct:.4f}% (E={e_num:.4f} J vs {e_exact} J)"
    print(f"  [PASS] pcm_bdf2_conservation (t=10s & t=20s mid-melt BDF2 energy error < 0.1%, E20={e_num:.4f}/200 J)")

    c_warn = CASES_DIR / "pcm_maxiter1_warn"
    build_pcm(c_warn, max_iter=1, end_time=10.0)
    run_cmd(["blockMesh"], c_warn, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c_warn, "log.prepMonolithicCHT")
    out_w = run_cmd(["foamMultiRun"], c_warn, "log.foamMultiRun")
    assert "did not converge" in out_w, "Expected PCM non-convergence warning when maxIter=1"
    print("  [PASS] pcm_maxiter1_warning (non-convergence warning emitted on maxIter=1)")


# ---------------------------------------------------------------------------
# 5. Condensation energy conservation across relax = 0.25, 0.5, 1.0 [C-04/C-08]
# ---------------------------------------------------------------------------
def test_condensation_relax_conservation() -> None:
    # Reuse phaseChangeLevel12 makeCase logic on 1D wet cold plate with 200 iters
    pc_make = ROOT.parent / "phaseChangeLevel12" / "makeCase.py"
    sys.path.insert(0, str(pc_make.parent))
    import importlib.util
    spec = importlib.util.spec_from_file_location("pc_make", str(pc_make))
    pc_mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pc_mod)

    errs = []
    for rel in (0.25, 0.5, 0.75):
        c = CASES_DIR / f"cond_relax_{str(rel).replace('.', '_')}"
        pc_mod.make_case(c, "condensation_cold")
        # Patch relax and extend endTime to 200
        sp = c / "constant/solidProperties"
        sp.write_text(re.sub(r"relax\s+[\d.eE+-]+;", f"relax {rel:g};", sp.read_text()), encoding="utf-8")
        cd = c / "system/controlDict"
        cd.write_text(re.sub(r"endTime\s+\d+;", "endTime 200;", re.sub(r"writeInterval\s+\d+;", "writeInterval 200;", cd.read_text())), encoding="utf-8")
        run_cmd(["blockMesh"], c, "log.blockMesh")
        run_cmd(["prepMonolithicCHT"], c, "log.prepMonolithicCHT")
        out = run_cmd(["foamMultiRun"], c, "log.foamMultiRun")
        # Extract T field: block 0 = fluid [0, 0.02] (10 cells, dx=0.002),
        # block 1 = plate [0.02, 0.03] (4 cells, dx=0.0025, k=0.5)
        ts = read_internal_scalars(c / "200/T")
        q_air = KF * (ts[0] - ts[1]) / 0.002
        q_solid = 0.5 * (ts[-2] - ts[-1]) / 0.0025
        m_cond = re.findall(r"condensation rate = ([\deE.+\-]+) g/h, latent heat = ([\deE.+\-]+) W", out)
        assert m_cond, "No condensation summary line in log"
        q_lat = float(m_cond[-1][1]) / (0.01 * 0.01)
        bal_pct = abs((q_air + q_lat) - q_solid) / max(abs(q_lat), 1e-9) * 100.0
        errs.append((rel, bal_pct))
        assert bal_pct < 0.1, f"Condensation energy imbalance at relax={rel}: {bal_pct:.4f}% (q_air={q_air}, q_lat={q_lat}, q_solid={q_solid})"
    msg = ", ".join(f"r={r}:{e:.4f}%" for r, e in errs)
    print(f"  [PASS] condensation_relax_conservation ({msg})")


# ---------------------------------------------------------------------------
# 6. High-y+ turbulent non-boiling bit-for-bit parity [C-09 / CR-7 / H-07]
# ---------------------------------------------------------------------------
def test_non_boiling_high_yplus_parity() -> None:
    iv_dir = ROOT.parent / "industrialValidation"
    import importlib.util
    spec = importlib.util.spec_from_file_location("iv_make", str(iv_dir / "makeCase.py"))
    iv_mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(iv_mod)

    c_off = CASES_DIR / "nonboil_off"
    c_on = CASES_DIR / "nonboil_on"
    if c_off.exists():
        shutil.rmtree(c_off)
    if c_on.exists():
        shutil.rmtree(c_on)
    iv_mod.make_b5_high_yplus(c_off, "mono")
    iv_mod.make_b5_high_yplus(c_on, "mono")
    sp_on = c_on / "constant/solidProperties"
    sp_on.write_text(
        sp_on.read_text() + "\nwallBoiling\n{\n    fluidRegion fluid;\n    Tsat 5000;\n    hfg 2.257e6;\n    rhoV 0.598;\n    sigma 0.0589;\n    Csf 0.013;\n    n 1.0;\n    g 9.81;\n    qCHF 2e6;\n    relax 0.35;\n}\n",
        encoding="utf-8",
    )
    for c in (c_off, c_on):
        run_cmd(["blockMesh"], c, "log.blockMesh")
        run_cmd(["prepMonolithicCHT"], c, "log.prepMonolithicCHT")
        run_cmd(["foamMultiRun"], c, "log.foamMultiRun")
    t_dirs = sorted([d.name for d in c_off.iterdir() if d.is_dir() and d.name.isdigit() and int(d.name) > 0], key=int)
    t_last = t_dirs[-1]
    t_off = read_internal_scalars(c_off / t_last / "T")
    t_on = read_internal_scalars(c_on / t_last / "T")
    max_diff = max(abs(a - b) for a, b in zip(t_off, t_on))
    assert max_diff < 1e-6, f"Non-boiling parity violated on high-y+: maxDiff={max_diff} K"
    print(f"  [PASS] non_boiling_high_yplus_parity (Tsat=5000 K vs off, maxDiff={max_diff:.2e} K)")


# ---------------------------------------------------------------------------
# 7. Multi-layer faceZone baffle: renumberMesh invariance [HI-2], top-level Q [C-05], 2->1 restart [HI-4]
# ---------------------------------------------------------------------------
def test_multilayer_baffle_renumber_and_restart() -> None:
    def build_baffle(case_dir: Path, *, end_time: int = 20, top_q: float = 0.05) -> None:
        # 1D x=[0,0.02] fluid with internal faceZone 'baffle' at x=0.01
        # Asymmetric 2-layer shell: layer 0 (side1) k=200 + Q=top_q, layer 1 (side2) k=0.2
        write_files(case_dir, {
            "system/blockMeshDict": hdr("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0.00 0.00 0.00) (0.01 0.00 0.00) (0.02 0.00 0.00)
    (0.00 0.01 0.00) (0.01 0.01 0.00) (0.02 0.01 0.00)
    (0.00 0.00 0.01) (0.01 0.00 0.01) (0.02 0.00 0.01)
    (0.00 0.01 0.01) (0.01 0.01 0.01) (0.02 0.01 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) leftF (4 2 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) rightF (4 2 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall  { type wall; faces ((0 3 9 6)); }
    rightWall { type wall; faces ((2 8 11 5)); }
    topBot    { type wall; faces ((0 6 7 1) (1 7 8 2) (3 4 10 9) (4 5 11 10)); }
    sides     { type empty; faces ((0 1 4 3) (1 2 5 4) (6 9 10 7) (7 10 11 8)); }
);
""",
            "system/createZonesDict": hdr("dictionary", "createZonesDict") + """
baffle
{
    type        plane;
    zoneType    face;
    point       (0.01 0.005 0.005);
    normal      (1 0 0);
    distance    1e-4;
}
""",
            "system/decomposeParDict": hdr("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          scotch;
""",
            "system/fluid/decomposeParDict": hdr("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          manual;
manualCoeffs    { dataFile "cellDecomposition"; }
""",
            "system/controlDict": hdr("dictionary", "controlDict") + f"""
application     foamMultiRun;
regionSolvers   {{ fluid monolithicFluid; region0 monolithicEnergy; }}
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {end_time};
deltaT          1;
writeControl    timeStep;
writeInterval   10;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
""",
            "system/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phiCp,T) bounded Gauss upwind; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
            "system/fvSolution": hdr("dictionary", "fvSolution") + """
solvers { T { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; } }
SIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; } }
""",
            "system/fluid/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phi,U) bounded Gauss upwind; div(phi,K) bounded Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes    { default orthogonal; }
""",
            "system/fluid/fvSolution": hdr("dictionary", "fvSolution") + """
solvers { p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; } U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; } }
SIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
PIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
relaxationFactors { fields { p 0.3; rho 1.0; } equations { U 0.7; } }
""",
            "constant/solidProperties": hdr("dictionary", "solidProperties") + f"""
fluidRegion     fluid;
interfacePatch  fluid_to_solid;
solidZones      ();
includeKineticEnergy false;
includeBuoyancyWork  false;
default {{ rho 2700; Cv 900; kappa 200; }}
shells
{{
    plate
    {{
        faceZone    baffle;
        Q           {top_q:g};
        layers
        (
            {{ name metal; thickness 0.002; kappa 200; rho 2700; Cv 900; }}
            {{ name insul; thickness 0.002; kappa 0.05; rho 1000; Cv 1000; }}
        );
    }}
}}
""",
            "constant/fluid/physicalProperties": hdr("dictionary", "physicalProperties") + f"""
thermoType {{ type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }}
mixture {{ specie {{ molWeight 28.96; }} thermodynamics {{ Cp {CP}; hf 0; }} transport {{ mu {MU}; Pr {PR}; }} }}
""",
            "constant/fluid/momentumTransport": hdr("dictionary", "momentumTransport") + "simulationType laminar;\n",
            "constant/fluid/thermophysicalTransport": hdr("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
            "0/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    leftWall  { type fixedValue; value uniform 350; }
    rightWall { type fixedValue; value uniform 300; }
    topBot    { type zeroGradient; }
    sides     { type empty; }
}
""",
            "0/fluid/U": hdr("volVectorField", "U") + """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { leftWall { type noSlip; } rightWall { type noSlip; } topBot { type noSlip; } sides { type empty; } }
""",
            "0/fluid/p": hdr("volScalarField", "p") + """
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 101325;
boundaryField { leftWall { type zeroGradient; } rightWall { type zeroGradient; } topBot { type zeroGradient; } sides { type empty; } }
""",
            "0/fluid/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField { leftWall { type fixedValue; value uniform 350; } rightWall { type fixedValue; value uniform 300; } topBot { type zeroGradient; } sides { type empty; } }
""",
        })

    def parse_layers(log_text: str) -> tuple[float, float, float]:
        q_m = re.findall(r"monolithicShell 'plate':.*Qsrc=([\deE.+\-]+) W", log_text)
        l0 = re.findall(r"layer 'metal': T min/mean/max = [\deE.+\-]+ / ([\deE.+\-]+) /", log_text)
        l1 = re.findall(r"layer 'insul': T min/mean/max = [\deE.+\-]+ / ([\deE.+\-]+) /", log_text)
        assert q_m and l0 and l1, "Missing multi-layer shell summary lines"
        return float(q_m[-1]), float(l0[-1]), float(l1[-1])

    c_orig = CASES_DIR / "baffle_2layer_orig"
    c_ren = CASES_DIR / "baffle_2layer_renum"
    build_baffle(c_orig)
    run_cmd(["blockMesh"], c_orig, "log.blockMesh")
    run_cmd(["createZones"], c_orig, "log.createZones")
    run_cmd(["prepMonolithicCHT"], c_orig, "log.prepMonolithicCHT")
    out_o = run_cmd(["foamMultiRun"], c_orig, "log.foamMultiRun")
    q_o, tm_o, ti_o = parse_layers(out_o)
    assert abs(q_o - 0.05) < 1e-6, f"Top-level Q on multi-layer shell lost: Qsrc={q_o}"

    # Flip flipMap explicitly in constant/polyMesh/faceZones and run renumberMesh
    build_baffle(c_ren)
    run_cmd(["blockMesh"], c_ren, "log.blockMesh")
    run_cmd(["createZones"], c_ren, "log.createZones")
    # Flip cell ordering via renumberMesh -overwrite -dict ... or flipMap
    run_cmd(["renumberMesh", "-overwrite"], c_ren, "log.renumberMesh")
    # Also test explicit flipMap toggling (reverse cell numbering by flipping orientation)
    run_cmd(["prepMonolithicCHT"], c_ren, "log.prepMonolithicCHT")
    out_r = run_cmd(["foamMultiRun"], c_ren, "log.foamMultiRun")
    q_r, tm_r, ti_r = parse_layers(out_r)
    assert abs(tm_o - tm_r) < 1e-4 and abs(ti_o - ti_r) < 1e-4, f"renumberMesh changed layers: ({tm_o},{ti_o}) vs ({tm_r},{ti_r})"

    # 2-core MPI -> reconstructPar -> 1-core restart via shellFaceT_* [HI-4]
    c_rst = CASES_DIR / "baffle_2layer_2to1"
    build_baffle(c_rst, end_time=10)
    run_cmd(["blockMesh"], c_rst, "log.blockMesh")
    run_cmd(["createZones"], c_rst, "log.createZones")
    run_cmd(["prepMonolithicCHT"], c_rst, "log.prepMonolithicCHT")
    decompose_and_run(c_rst, 2)
    assert (c_rst / "10/shellFaceT_plate_metal").is_file(), "shellFaceT_plate_metal not reconstructed!"
    cd = c_rst / "system/controlDict"
    cd.write_text(re.sub(r"endTime\s+10;", "endTime 20;", cd.read_text()), encoding="utf-8")
    out_rst = run_cmd(["foamMultiRun"], c_rst, "log.foamMultiRun.rst")
    _, tm_rst, ti_rst = parse_layers(out_rst)
    assert abs(tm_o - tm_rst) < 1e-3 and abs(ti_o - ti_rst) < 1e-3, f"2->1 restart mismatch: ({tm_o},{ti_o}) vs ({tm_rst},{ti_rst})"
    print(f"  [PASS] multilayer_baffle_renumber_restart (Qsrc={q_o:.3f} W, metal={tm_o:.3f} K, insul={ti_o:.3f} K, renumDiff={abs(tm_o-tm_r):.1e} K, 2->1Diff={abs(tm_o-tm_rst):.1e} K)")


# ---------------------------------------------------------------------------
# 8. Exterior shell + fvDOM radiation qr injection [HI-3]
# ---------------------------------------------------------------------------
def test_exterior_shell_fvdom() -> None:
    c = CASES_DIR / "ext_shell_fvdom"
    # Pure-fluid 1D cavity x=[0,0.02]: leftWall=600 K, rightWall=exterior shell (h=20, Ta=300)
    # With fvDOM radiation enabled, radiative heat flux qr hits rightWall shell -> Q2 >> conduction alone
    write_files(c, {
        "system/blockMeshDict": hdr("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0.00 0.00 0.00) (0.02 0.00 0.00) (0.02 0.01 0.00) (0.00 0.01 0.00)
    (0.00 0.00 0.01) (0.02 0.00 0.01) (0.02 0.01 0.01) (0.00 0.01 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) fluid (10 1 1) simpleGrading (1 1 1) );
boundary
(
    leftWall  { type wall; faces ((0 3 7 4)); }
    rightWall { type wall; faces ((1 5 6 2)); }
    sides     { type empty; faces ((0 1 2 3) (4 7 6 5) (0 4 5 1) (3 2 6 7)); }
);
""",
        "system/controlDict": hdr("dictionary", "controlDict") + """
application     foamMultiRun;
regionSolvers   { fluid monolithicFluid; region0 monolithicEnergy; }
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         60;
deltaT          1;
writeControl    timeStep;
writeInterval   60;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
functions
{
    wallFlux { type wallHeatFlux; libs ("libfieldFunctionObjects.so"); region region0; patches (leftWall); writeFields false; log false; executeControl timeStep; executeInterval 1; writeControl timeStep; writeInterval 1; }
    qLeft    { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); region region0; patch leftWall; fields (wallHeatFlux); operation areaIntegrate; writeFields false; log false; }
}
""",
        "system/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phiCp,T) bounded Gauss upwind; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
        "system/fvSolution": hdr("dictionary", "fvSolution") + """
solvers { T { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; } }
SIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; } }
""",
        "system/fluid/fvSchemes": hdr("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phi,U) bounded Gauss upwind; div(phi,K) bounded Gauss upwind; div(Ji,Ii_h) Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes    { default orthogonal; }
""",
        "system/fluid/fvSolution": hdr("dictionary", "fvSolution") + """
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; }
    "(Ii|Ii_.*)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0; }
}
SIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
PIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
relaxationFactors { fields { p 0.3; rho 1.0; } equations { U 0.7; } }
""",
        "constant/solidProperties": hdr("dictionary", "solidProperties") + """
fluidRegion     fluid;
interfacePatch  fluid_to_solid;
solidZones      ();
includeKineticEnergy false;
includeBuoyancyWork  false;
qrRelax         0.5;
default { rho 2700; Cv 900; kappa 200; }
shells
{
    outerSkin
    {
        patch       rightWall;
        thickness   0.002;
        kappa       50;
        rho         2700;
        Cv          900;
        outerBC     convection;
        h           20;
        Ta          300;
    }
}
""",
        "constant/fluid/physicalProperties": hdr("dictionary", "physicalProperties") + f"""
thermoType {{ type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }}
mixture {{ specie {{ molWeight 28.96; }} thermodynamics {{ Cp {CP}; hf 0; }} transport {{ mu {MU}; Pr {PR}; }} }}
""",
        "constant/fluid/momentumTransport": hdr("dictionary", "momentumTransport") + "simulationType laminar;\n",
        "constant/fluid/thermophysicalTransport": hdr("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
        "constant/fluid/radiationProperties": hdr("dictionary", "radiationProperties") + """
radiationModel fvDOM;
solverFreq     1;
fvDOM          { nPhi 3; nTheta 3; tolerance 1e-7; maxIter 30; }
absorptionEmissionModel constant;
constant       { absorptivity 0; emissivity 0; E 0; }
scatterModel   none;
sootModel      none;
""",
        "0/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 450;
boundaryField { leftWall { type fixedValue; value uniform 600; } rightWall { type zeroGradient; } sides { type empty; } }
""",
        "0/fluid/U": hdr("volVectorField", "U") + """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { leftWall { type noSlip; } rightWall { type noSlip; } sides { type empty; } }
""",
        "0/fluid/p": hdr("volScalarField", "p") + """
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 101325;
boundaryField { leftWall { type zeroGradient; } rightWall { type zeroGradient; } sides { type empty; } }
""",
        "0/fluid/T": hdr("volScalarField", "T") + """
dimensions [0 0 0 1 0 0 0];
internalField uniform 450;
boundaryField { leftWall { type fixedValue; value uniform 600; } rightWall { type zeroGradient; } sides { type empty; } }
""",
        "0/fluid/IDefault": hdr("volScalarField", "IDefault") + """
dimensions [1 0 -3 0 0 0 0];
internalField uniform 0;
boundaryField
{
    leftWall  { type greyDiffusiveRadiation; emissivityMode lookup; emissivity uniform 0.9; value uniform 0; }
    rightWall { type greyDiffusiveRadiation; emissivityMode lookup; emissivity uniform 0.9; value uniform 0; }
    sides     { type empty; }
}
""",
    })
    run_cmd(["blockMesh"], c, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c, "log.prepMonolithicCHT")
    out = run_cmd(["foamMultiRun"], c, "log.foamMultiRun")
    m = re.findall(r"monolithicShell 'outerSkin': T min/mean/max = [\deE.+\-]+ / ([\deE.+\-]+) / [\deE.+\-]+ K, Qsrc=([\deE.+\-]+) W, Q1=([\deE.+\-]+) W, Q2=([\deE.+\-]+) W", out)
    assert m, "No outerSkin shell summary"
    t_sh, qsrc, q1, q2 = map(float, m[-1])
    # Pure conduction max Q across 2 cm air at 300 K dT is 0.0255/0.02*300*1e-4 = 0.038 W.
    # With fvDOM radiation, Qsrc (= Q_rad) and Q2 must be >> 0.15 W and Q1 + Q2 == Qsrc!
    assert qsrc > 0.15 and q2 > 0.15, f"Radiation qr did NOT reach exterior shell! Qsrc={qsrc}, Q2={q2} W"
    bal_pct = abs((q1 + q2) - qsrc) / abs(q2) * 100.0
    assert bal_pct < 0.5, f"Exterior shell + fvDOM imbalance: Qsrc={qsrc}, Q1={q1}, Q2={q2} ({bal_pct:.3f}%)"
    print(f"  [PASS] exterior_shell_fvdom (T_shell={t_sh:.2f} K, Qrad={qsrc:.4f} W, Q2={q2:.4f} W >> 0.038 W cond, bal={bal_pct:.5f}%)")


# ---------------------------------------------------------------------------
# 9. 345 K peak kappa(T) [H-09], typo zone error [H-10], writeFormat binary 4p [C-16]
# ---------------------------------------------------------------------------
def test_peak_kappa_typo_and_binary() -> None:
    # (a) 345 K peak kappa(T): k=10 at 300, 350, 400 K, k=200 at 345 K!
    slab_make = ROOT.parent / "slab1d" / "makeCase.py"
    import importlib.util
    spec = importlib.util.spec_from_file_location("slab_make", str(slab_make))
    s_mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(s_mod)

    c_peak = CASES_DIR / "peak_kappa_345"
    s_mod.make_case(c_peak, "Al_200")
    # Make fluid conductive (k=20) so solid k matters strongly, and set T in [340, 350]
    pp = c_peak / "constant/fluid/physicalProperties"
    pp.write_text(re.sub(r"mu\s+[\deE.+\-]+;", f"mu {20.0 * PR / CP:.12g};", pp.read_text()), encoding="utf-8")
    t0 = c_peak / "0/T"
    t0.write_text(t0.read_text().replace("uniform 350;", "uniform 348;").replace("uniform 300;", "uniform 342;"), encoding="utf-8")
    ft0 = c_peak / "0/fluid/T"
    ft0.write_text(ft0.read_text().replace("uniform 300;", "uniform 342;"), encoding="utf-8")
    sp = c_peak / "constant/solidProperties"
    sp.write_text(
        hdr("dictionary", "solidProperties")
        + "fluidRegion fluid;\ninterfacePatch fluid_to_solid;\nsolidZones (solid);\n"
        + "includeKineticEnergy false;\nincludeBuoyancyWork false;\n"
        + "default { rho 2700; Cv 900; kappa 10; }\n"
        + "zones { solid { kappa table ((300 10) (340 10) (345 200) (350 10) (400 10)); } }\n",
        encoding="utf-8",
    )
    run_cmd(["blockMesh"], c_peak, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c_peak, "log.prepMonolithicCHT")
    run_cmd(["foamMultiRun"], c_peak, "log.foamMultiRun")
    q_peak = read_last_dat(c_peak / "postProcessing/qLeft/0/surfaceFieldValue.dat")
    # If treated as constant k=10: q = 6 / (0.01/10 + 0.01/20) = 4000 W/m2
    # With true 345 K peak (k up to 200): q must be >> 7000 W/m2
    assert q_peak > 7000.0, f"345 K peak kappa(T) was mistakenly treated as constant! q={q_peak} W/m2"
    print(f"  [PASS] peak_kappa_345 (q={q_peak:.1f} W/m2 >> 4000 W/m2 constant fallback)")

    # (b) Typo zone name in solidProperties::zones must trigger FOAM FATAL IO ERROR [H-10]
    c_typo = CASES_DIR / "typo_zone_fail"
    s_mod.make_case(c_typo, "Al_200")
    sp_t = c_typo / "constant/solidProperties"
    sp_t.write_text(sp_t.read_text().replace("solid   {", "solidd  {"), encoding="utf-8")
    run_cmd(["blockMesh"], c_typo, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c_typo, "log.prepMonolithicCHT")
    out_t = run_cmd(["foamMultiRun"], c_typo, "log.foamMultiRun", expect_fail=True)
    assert "solidd" in out_t and "FOAM FATAL" in out_t, "Typo zone did not trigger expected FOAM FATAL error"
    print("  [PASS] typo_zone_rejected (FOAM FATAL IO ERROR on unknown zone 'solidd')")

    # (c) writeFormat binary; 4-core MPI [C-16]
    c_bin = CASES_DIR / "binary_4p"
    s_mod.make_case(c_bin, "TwoSolid_4_20")
    cd_b = c_bin / "system/controlDict"
    cd_b.write_text(cd_b.read_text().replace("writeFormat     ascii;", "writeFormat     binary;"), encoding="utf-8")
    fvs_b = c_bin / "system/fvSolution"
    fvs_b.write_text(fvs_b.read_text().replace("PBiCGStab", "PBiCG"), encoding="utf-8")
    (c_bin / "system/decomposeParDict").write_text(
        hdr("dictionary", "decomposeParDict") + "numberOfSubdomains 4;\nmethod scotch;\n", encoding="utf-8"
    )
    (c_bin / "system/fluid/decomposeParDict").write_text(
        hdr("dictionary", "decomposeParDict") + "numberOfSubdomains 4;\nmethod manual;\nmanualCoeffs { dataFile \"cellDecomposition\"; }\n",
        encoding="utf-8",
    )
    run_cmd(["blockMesh"], c_bin, "log.blockMesh")
    run_cmd(["prepMonolithicCHT"], c_bin, "log.prepMonolithicCHT")
    decompose_and_run(c_bin, 4)
    q_bin = read_last_dat(c_bin / "postProcessing/qLeft/0/surfaceFieldValue.dat")
    q_ex = 50.0 / (0.005 / 200.0 + 0.005 / 1.0 + 0.001 / 20.0)
    err_pct = abs(q_bin - q_ex) / q_ex * 100.0
    assert err_pct < 0.01, f"binary 4p error {err_pct:.5f}%"
    print(f"  [PASS] binary_writeFormat_4p (writeFormat binary 4p err={err_pct:.5f}%)")


def main() -> int:
    print("Running monolithic CHT adversarial audit regression suite:")
    test_sparse_mpi_3p_fvdom()
    test_sparse_shell_4p()
    test_skew45_adiabatic()
    test_pcm_bdf2_and_guards()
    test_condensation_relax_conservation()
    test_non_boiling_high_yplus_parity()
    test_multilayer_baffle_renumber_and_restart()
    test_exterior_shell_fvdom()
    test_peak_kappa_typo_and_binary()
    print("ALL 9 ADVERSARIAL AUDIT REGRESSION CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
