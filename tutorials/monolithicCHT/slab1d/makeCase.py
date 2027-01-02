#!/usr/bin/env python3
"""Generate 1-D composite slab cases for monolithic CHT verification."""
import shutil
import sys
from pathlib import Path

CASES = {
    "Al_200": {"mode": "single", "kappa": 200.0, "aniso": None, "Rc": 0.0},
    "Cu_400": {"mode": "single", "kappa": 400.0, "aniso": None, "Rc": 0.0},
    "Aniso_PCB_Rc": {"mode": "single", "kappa": 0.4, "aniso": (0.4, 20.0, 20.0), "Rc": 5.0e-3},
    # Audit 4: two solids (k=200 and k=1, 5 mm each) with unequal cell counts
    # 4/20, 2/40, 20/4; thin conductive fluid layer so solid-solid resistance
    # dominates (~99%) and any harmonic weight inversion shows up immediately.
    "TwoSolid_4_20": {"mode": "two_solid", "nxA": 4, "nxB": 20},
    "TwoSolid_2_40": {"mode": "two_solid", "nxA": 2, "nxB": 40},
    "TwoSolid_20_4": {"mode": "two_solid", "nxA": 20, "nxB": 4},
}

MU = 1.8e-5
CP = 1005.0
PR = 0.71
TL = 350.0
TR = 300.0

# Two-solid case parameters (Audit 4)
TWO_LA = 0.005
TWO_LB = 0.005
TWO_LF = 0.001
TWO_KA = 200.0
TWO_KB = 1.0
TWO_KF = 20.0
TWO_MU = TWO_KF * PR / CP


def header(cls: str, obj: str) -> str:
    return (
        "FoamFile\n"
        "{\n"
        "    format      ascii;\n"
        f"    class       {cls};\n"
        f"    object      {obj};\n"
        "}\n"
    )


def _make_two_solid_case(case_dir: Path, nxA: int, nxB: int) -> None:
    x1 = TWO_LA
    x2 = TWO_LA + TWO_LB
    x3 = x2 + TWO_LF
    files = {
        "system/blockMeshDict": header("dictionary", "blockMeshDict") + f"""
scale 1;

vertices
(
    (0.000 0.00 0.00)
    ({x1:.6f} 0.00 0.00)
    ({x2:.6f} 0.00 0.00)
    ({x3:.6f} 0.00 0.00)
    (0.000 0.01 0.00)
    ({x1:.6f} 0.01 0.00)
    ({x2:.6f} 0.01 0.00)
    ({x3:.6f} 0.01 0.00)
    (0.000 0.00 0.01)
    ({x1:.6f} 0.00 0.01)
    ({x2:.6f} 0.00 0.01)
    ({x3:.6f} 0.00 0.01)
    (0.000 0.01 0.01)
    ({x1:.6f} 0.01 0.01)
    ({x2:.6f} 0.01 0.01)
    ({x3:.6f} 0.01 0.01)
);

blocks
(
    hex (0 1 5 4 8 9 13 12) solidA ({nxA} 1 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) solidB ({nxB} 1 1) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) fluid (4 1 1) simpleGrading (1 1 1)
);

boundary
(
    leftWall  {{ type wall;  faces ((0 4 12 8)); }}
    rightWall {{ type wall;  faces ((3 11 15 7)); }}
    sides
    {{
        type empty;
        faces
        (
            (0 1 5 4) (1 2 6 5) (2 3 7 6)
            (8 12 13 9) (9 13 14 10) (10 14 15 11)
            (0 8 9 1) (1 9 10 2) (2 10 11 3)
            (4 5 13 12) (5 6 14 13) (6 7 15 14)
        );
    }}
);
""",
        "system/decomposeParDict": header("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          manual;
manualCoeffs    { dataFile "region0Decomposition"; }
""",
        "constant/region0Decomposition": header("labelList", "region0Decomposition") + (
            f"\n{nxA + nxB + 4}\n(\n"
            + "0\n" * nxA
            + "1\n" * (nxB + 4)
            + ")\n"
        ),
        "system/fluid/decomposeParDict": header("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          manual;
manualCoeffs    { dataFile "cellDecomposition"; }
""",
        "system/controlDict": header("dictionary", "controlDict") + """
application     foamMultiRun;
regionSolvers
{
    fluid       monolithicFluid;
    region0     monolithicEnergy;
}
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         20;
deltaT          1;
writeControl    timeStep;
writeInterval   20;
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
        type            wallHeatFlux;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        patches         (leftWall rightWall);
        writeFields     false;
        log             false;
        executeControl  timeStep;
        executeInterval 1;
        writeControl    timeStep;
        writeInterval   1;
    }
    qLeft
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        patch           leftWall;
        fields          (wallHeatFlux);
        operation       areaAverage;
        writeFields     false;
        log             false;
    }
    qRight
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        patch           rightWall;
        fields          (wallHeatFlux);
        operation       areaAverage;
        writeFields     false;
        log             false;
    }
}
""",
        "system/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes
{
    default          none;
    div(phiCp,T)     bounded Gauss upwind;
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
        preconditioner  DILU;
        tolerance       1e-12;
        relTol          0.0;
    }
}
SIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; } }
""",
        "system/fluid/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes
{
    default          none;
    div(phi,U)       bounded Gauss upwind;
    div(phi,K)       bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes    { default orthogonal; }
""",
        "system/fluid/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; }
}
SIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
PIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
relaxationFactors { fields { p 0.3; rho 1.0; } equations { U 0.7; } }
""",
        "constant/solidProperties": header("dictionary", "solidProperties") + f"""
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (solidA solidB);
includeKineticEnergy    false;
includeBuoyancyWork     false;
interfaceNonOrthoMask   true;
default
{{
    rho     2700;
    Cv      900;
    kappa   10;
}}
zones
{{
    solidA  {{ kappa {TWO_KA:g}; }}
    solidB  {{ kappa {TWO_KB:g}; }}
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
    transport       {{ mu {TWO_MU:.12g}; Pr {PR}; }}
}}
""",
        "constant/fluid/momentumTransport": header("dictionary", "momentumTransport") + "simulationType laminar;\n",
        "constant/fluid/thermophysicalTransport": header("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
        "0/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TR};
boundaryField
{{
    leftWall  {{ type fixedValue; value uniform {TL}; }}
    rightWall {{ type fixedValue; value uniform {TR}; }}
    sides     {{ type empty; }}
}}
""",
        "0/fluid/U": header("volVectorField", "U") + """
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    rightWall      { type noSlip; }
    fluid_to_solid { type noSlip; }
    sides          { type empty; }
}
""",
        "0/fluid/p": header("volScalarField", "p") + """
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 101325;
boundaryField
{
    rightWall      { type zeroGradient; }
    fluid_to_solid { type zeroGradient; }
    sides          { type empty; }
}
""",
        "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TR};
boundaryField
{{
    rightWall      {{ type fixedValue; value uniform {TR}; }}
    fluid_to_solid {{ type fixedValue; value uniform {TR}; }}
    sides          {{ type empty; }}
}}
""",
    }
    for rel, text in files.items():
        p = case_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")


def make_case(case_dir: Path, kind: str) -> None:
    if kind not in CASES:
        raise SystemExit(f"Unknown kind: {kind}")
    cfg = CASES[kind]
    if case_dir.exists():
        shutil.rmtree(case_dir)
    if cfg["mode"] == "two_solid":
        _make_two_solid_case(case_dir, cfg["nxA"], cfg["nxB"])
        return

    kappa_s = cfg["kappa"]
    aniso = cfg["aniso"]
    rc = cfg["Rc"]
    k_entry = f"Kappa   ({aniso[0]:g} {aniso[1]:g} {aniso[2]:g});" if aniso else f"kappa   {kappa_s:g};"
    rc_block = (
        f"zonePairContactResistance\n{{\n    solid_fluid {{ zoneA solid; zoneB fluid; Rc {rc:g}; }}\n}}\n"
        if rc > 0.0
        else ""
    )

    files = {
        "system/blockMeshDict": header("dictionary", "blockMeshDict") + """
scale 1;

vertices
(
    (0.00 0.00 0.00)
    (0.01 0.00 0.00)
    (0.02 0.00 0.00)
    (0.00 0.01 0.00)
    (0.01 0.01 0.00)
    (0.02 0.01 0.00)
    (0.00 0.00 0.01)
    (0.01 0.00 0.01)
    (0.02 0.00 0.01)
    (0.00 0.01 0.01)
    (0.01 0.01 0.01)
    (0.02 0.01 0.01)
);

blocks
(
    hex (0 1 4 3 6 7 10 9) solid (10 1 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid (20 1 1) simpleGrading (5 1 1)
);

boundary
(
    leftWall  { type wall;  faces ((0 3 9 6)); }
    rightWall { type wall;  faces ((2 8 11 5)); }
    sides
    {
        type empty;
        faces
        (
            (0 1 4 3) (1 2 5 4)
            (6 9 10 7) (7 10 11 8)
            (0 6 7 1) (1 7 8 2)
            (3 4 10 9) (4 5 11 10)
        );
    }
);
""",
        "system/controlDict": header("dictionary", "controlDict") + """
application     foamMultiRun;
regionSolvers
{
    fluid       monolithicFluid;
    region0     monolithicEnergy;
}
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         20;
deltaT          1;
writeControl    timeStep;
writeInterval   20;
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
        type            wallHeatFlux;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        patches         (leftWall rightWall);
        writeFields     false;
        log             false;
        executeControl  timeStep;
        executeInterval 1;
        writeControl    timeStep;
        writeInterval   1;
    }
    qLeft
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        patch           leftWall;
        fields          (wallHeatFlux);
        operation       areaAverage;
        writeFields     false;
        log             false;
    }
    qRight
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        patch           rightWall;
        fields          (wallHeatFlux);
        operation       areaAverage;
        writeFields     false;
        log             false;
    }
}
""",
        "system/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes
{
    default          none;
    div(phiCp,T)     bounded Gauss upwind;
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
        tolerance       1e-12;
        relTol          0.0;
    }
}
SIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; } }
""",
        "system/fluid/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes
{
    default          none;
    div(phi,U)       bounded Gauss upwind;
    div(phi,K)       bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes    { default orthogonal; }
""",
        "system/fluid/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; }
}
SIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
PIMPLE { flow false; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }
relaxationFactors { fields { p 0.3; rho 1.0; } equations { U 0.7; } }
""",
        "constant/solidProperties": header("dictionary", "solidProperties") + f"""
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (solid);
includeKineticEnergy    false;
includeBuoyancyWork     false;
interfaceNonOrthoMask   true;
default
{{
    rho     2700;
    Cv      900;
    {k_entry}
}}
zones
{{
    solid   {{ {k_entry} }}
}}
{rc_block}""",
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
internalField   uniform {TR};
boundaryField
{{
    leftWall  {{ type fixedValue; value uniform {TL}; }}
    rightWall {{ type fixedValue; value uniform {TR}; }}
    sides     {{ type empty; }}
}}
""",
        "0/fluid/U": header("volVectorField", "U") + """
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    rightWall      { type noSlip; }
    fluid_to_solid { type noSlip; }
    sides          { type empty; }
}
""",
        "0/fluid/p": header("volScalarField", "p") + """
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 101325;
boundaryField
{
    rightWall      { type zeroGradient; }
    fluid_to_solid { type zeroGradient; }
    sides          { type empty; }
}
""",
        "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TR};
boundaryField
{{
    rightWall      {{ type fixedValue; value uniform {TR}; }}
    fluid_to_solid {{ type fixedValue; value uniform {TR}; }}
    sides          {{ type empty; }}
}}
""",
    }

    for rel, text in files.items():
        p = case_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    make_case(Path(sys.argv[1]), sys.argv[2])
