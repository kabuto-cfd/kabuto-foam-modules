#!/usr/bin/env python3
"""Generate 1D/3D monolithic CHT + radiation verification cases.

Models verified:
  - fvDOM      : 1-D parallel-plate solid + transparent air cavity (exact Stefan-Boltzmann)
  - fvDOM_par2 : 2-core MPI parallel fvDOM (processor-crossing solid-fluid interface)
  - viewFactor : 3-D closed box S2S radiation (hot solid floor + cold ceiling + adiabatic walls)
  - P1         : 1-D solid + optically participating cavity (volumetric Ru/Rp + interface qr)
"""
import shutil
import sys
from pathlib import Path

MU = 1.8e-5
CP = 1005.0
PR = 0.71
TL = 600.0
TR = 300.0
EPS = 0.8
KS = 10.0


def header(cls: str, obj: str) -> str:
    return (
        "FoamFile\n"
        "{\n"
        "    format      ascii;\n"
        f"    class       {cls};\n"
        f"    object      {obj};\n"
        "}\n"
    )


def make_case(case_dir: Path, kind: str) -> None:
    if case_dir.exists():
        shutil.rmtree(case_dir)

    is_vf = kind == "viewFactor"
    is_p1 = kind == "P1"
    is_par = kind == "fvDOM_par2"

    # For 1D fvDOM / P1: solid x in [0, 0.01], fluid x in [0.01, 0.02], y/z = symmetryPlane
    # For 3D viewFactor: solid x in [0, 0.01], fluid x in [0.01, 0.11], y,z in [0, 0.10] (closed box)
    if is_vf:
        block_mesh = """
scale 1;
vertices
(
    (0.00 0.00 0.00)
    (0.01 0.00 0.00)
    (0.11 0.00 0.00)
    (0.00 0.10 0.00)
    (0.01 0.10 0.00)
    (0.11 0.10 0.00)
    (0.00 0.00 0.10)
    (0.01 0.00 0.10)
    (0.11 0.00 0.10)
    (0.00 0.10 0.10)
    (0.01 0.10 0.10)
    (0.11 0.10 0.10)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) solid (4 4 4) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid (6 4 4) simpleGrading (1 1 1)
);
boundary
(
    leftWall  { type wall; faces ((0 3 9 6)); }
    rightWall { type wall; faces ((2 8 11 5)); }
    sides
    {
        type wall;
        faces
        (
            (0 1 4 3) (1 2 5 4)
            (6 9 10 7) (7 10 11 8)
            (0 6 7 1) (1 7 8 2)
            (3 4 10 9) (4 5 11 10)
        );
    }
);
"""
    else:
        nyz = 2 if is_par else 1
        block_mesh = f"""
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
    hex (0 1 4 3 6 7 10 9) solid (10 {nyz} {nyz}) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid (10 {nyz} {nyz}) simpleGrading (1 1 1)
);
boundary
(
    leftWall  {{ type wall; faces ((0 3 9 6)); }}
    rightWall {{ type wall; faces ((2 8 11 5)); }}
    sides
    {{
        type symmetry;
        faces
        (
            (0 1 4 3) (1 2 5 4)
            (6 9 10 7) (7 10 11 8)
            (0 6 7 1) (1 7 8 2)
            (3 4 10 9) (4 5 11 10)
        );
    }}
);
"""

    if is_vf:
        sides_T_reg0 = (
            "    sides\n    {\n"
            "        type            externalTemperature;\n"
            "        h               uniform 10;\n"
            "        Ta              uniform 300;\n"
            "        qr              qr;\n"
            "        qrRelax         0.3;\n"
            "        value           uniform 400;\n"
            "    }\n"
        )
        sides_T_fluid = "    sides           { type fixedValue; value uniform 400; }\n"
        sides_U = "    sides           { type noSlip; }\n"
        sides_p = "    sides           { type zeroGradient; }\n"
    else:
        sides_T_reg0 = "    sides           { type symmetry; }\n"
        sides_T_fluid = "    sides           { type symmetry; }\n"
        sides_U = "    sides           { type symmetry; }\n"
        sides_p = "    sides           { type symmetry; }\n"

    end_time = 60 if is_vf else 40
    flux_patches = "leftWall rightWall sides" if is_vf else "leftWall rightWall"

    files = {
        "system/blockMeshDict": header("dictionary", "blockMeshDict") + block_mesh,
        "system/controlDict": header("dictionary", "controlDict") + f"""
application     foamMultiRun;
regionSolvers
{{
    fluid       monolithicFluid;
    region0     monolithicEnergy;
}}
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {end_time};
deltaT          1;
writeControl    timeStep;
writeInterval   {end_time};
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
functions
{{
    wallFlux
    {{
        type            wallHeatFlux;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        patches         ({flux_patches});
        writeFields     false;
        log             false;
        executeControl  timeStep;
        executeInterval 1;
        writeControl    timeStep;
        writeInterval   {end_time};
    }}
    qrIfaceSum
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        patch           fluid_to_solid;
        fields          (qr);
        operation       areaIntegrate;
        writeFields     false;
        log             false;
        writeControl    timeStep;
        writeInterval   {end_time};
    }}
    qrRightSum
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        patch           rightWall;
        fields          (qr);
        operation       areaIntegrate;
        writeFields     false;
        log             false;
        writeControl    timeStep;
        writeInterval   {end_time};
    }}
}}
""",
        "system/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes       { default none; div(phiCp,T) bounded Gauss upwind; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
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
        relTol          0;
    }
}
SIMPLE { nNonOrthogonalCorrectors 0; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; } }
""",
        "system/fluid/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss upwind;
    div(phi,K)      Gauss linear;
    div(Ji,Ii_h)    Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default corrected; }
""",
        "system/fluid/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol 0; }
    "Ii.*"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-9;
        relTol          0;
    }
    G
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-10;
        relTol          0;
    }
}
PIMPLE
{
    flow            off;
    nOuterCorrectors 1;
    nCorrectors     1;
    nNonOrthogonalCorrectors 0;
    pRefCell        0;
    pRefValue       101325;
}
relaxationFactors { fields { p 0.3; qr 0.8; } equations { U 0.7; } }
""",
        "constant/solidProperties": header("dictionary", "solidProperties") + f"""
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (solid);
includeKineticEnergy    false;
includeBuoyancyWork     false;
interfaceNonOrthoMask   true;
qrName                  qr;
qrRelax                 0.8;
radLinearizationEmissivity {EPS:g};
default
{{
    rho     2000;
    Cv      1000;
    kappa   {KS:g};
}}
zones
{{
    solid   {{ kappa {KS:g}; }}
}}
""",
        "constant/fluid/physicalProperties": header("dictionary", "physicalProperties") + f"""
thermoType
{{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}}
mixture
{{
    specie          {{ molWeight 28.96; }}
    equationOfState {{ rho 1.18; }}
    thermodynamics  {{ Cp {CP:g}; Hf 0; }}
    transport       {{ mu {MU:g}; Pr {PR:g}; }}
}}
""",
        "constant/fluid/momentumTransport": header("dictionary", "momentumTransport") + """
simulationType  laminar;
""",
        "constant/fluid/thermophysicalTransport": header("dictionary", "thermophysicalTransport") + """
laminar
{
    model           Fourier;
}
""",
        "0/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform 450;
boundaryField
{{
    leftWall        {{ type fixedValue; value uniform {TL:g}; }}
    rightWall       {{ type fixedValue; value uniform {TR:g}; }}
{sides_T_reg0}}}
""",
        "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform 450;
boundaryField
{{
    rightWall       {{ type fixedValue; value uniform {TR:g}; }}
    fluid_to_solid  {{ type fixedValue; value uniform {TL:g}; }}
{sides_T_fluid}}}
""",
        "0/fluid/U": header("volVectorField", "U") + f"""
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{{
    rightWall       {{ type noSlip; }}
    fluid_to_solid  {{ type noSlip; }}
{sides_U}}}
""",
        "0/fluid/p": header("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 101325;
boundaryField
{{
    rightWall       {{ type zeroGradient; }}
    fluid_to_solid  {{ type zeroGradient; }}
{sides_p}}}
""",
    }

    if is_vf:
        files["constant/fluid/radiationProperties"] = header("dictionary", "radiationProperties") + """
radiationModel  viewFactor;
solverFreq      1;
viewFactor
{
    smoothing           true;
    constantEmissivity  true;
}
absorptionEmissionModel none;
scatterModel            none;
sootModel               none;
"""
        files["0/fluid/qr"] = header("volScalarField", "qr") + f"""
dimensions      [1 0 -3 0 0 0 0];
internalField   uniform 0;
boundaryField
{{
    fluid_to_solid
    {{
        type            greyDiffusiveRadiationViewFactor;
        qro             uniform 0;
        emissivityMode  lookup;
        emissivity      uniform {EPS:g};
        value           uniform 0;
    }}
    rightWall
    {{
        type            greyDiffusiveRadiationViewFactor;
        qro             uniform 0;
        emissivityMode  lookup;
        emissivity      uniform {EPS:g};
        value           uniform 0;
    }}
    sides
    {{
        type            greyDiffusiveRadiationViewFactor;
        qro             uniform 0;
        emissivityMode  lookup;
        emissivity      uniform {EPS:g};
        value           uniform 0;
    }}
}}
"""
        files["system/fluid/viewFactorsDict"] = header("dictionary", "viewFactorsDict") + """
writeViewFactorMatrix   false;
dumpRays                false;
writeFacesAgglomeration true;
fluid_to_solid { agglomerationMethod faceAreaPair; nFacesInCoarsestLevel 16; featureAngle 45; }
rightWall      { agglomerationMethod faceAreaPair; nFacesInCoarsestLevel 16; featureAngle 45; }
sides          { agglomerationMethod faceAreaPair; nFacesInCoarsestLevel 96; featureAngle 45; }
"""
    elif is_p1:
        files["constant/fluid/radiationProperties"] = header("dictionary", "radiationProperties") + """
radiationModel  P1;
solverFreq      1;
absorptionEmissionModel constant;
constant
{
    absorptivity    10;
    emissivity      10;
    E               0;
}
scatterModel    none;
sootModel       none;
"""
        files["0/fluid/G"] = header("volScalarField", "G") + f"""
dimensions      [1 0 -3 0 0 0 0];
internalField   uniform 0;
boundaryField
{{
    fluid_to_solid
    {{
        type            MarshakRadiation;
        emissivityMode  lookup;
        emissivity      uniform {EPS:g};
        value           uniform 0;
    }}
    rightWall
    {{
        type            MarshakRadiation;
        emissivityMode  lookup;
        emissivity      uniform {EPS:g};
        value           uniform 0;
    }}
    sides           {{ type symmetry; }}
}}
"""
    else:
        files["constant/fluid/radiationProperties"] = header("dictionary", "radiationProperties") + """
radiationModel  fvDOM;
solverFreq      1;
fvDOM
{
    nPhi        4;
    nTheta      8;
    tolerance   1e-6;
    maxIter     20;
}
absorptionEmissionModel constant;
constant
{
    absorptivity    0;
    emissivity      0;
    E               0;
}
scatterModel    none;
sootModel       none;
"""
        files["0/fluid/IDefault"] = header("volScalarField", "IDefault") + f"""
dimensions      [1 0 -3 0 0 0 0];
internalField   uniform 0;
boundaryField
{{
    fluid_to_solid
    {{
        type            greyDiffusiveRadiation;
        emissivityMode  lookup;
        emissivity      uniform {EPS:g};
        value           uniform 0;
    }}
    rightWall
    {{
        type            greyDiffusiveRadiation;
        emissivityMode  lookup;
        emissivity      uniform {EPS:g};
        value           uniform 0;
    }}
    sides           {{ type symmetry; }}
}}
"""

    if is_par:
        files["system/decomposeParDict"] = header("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          simple;
simpleCoeffs    { n (1 2 1); }
"""
        files["system/fluid/decomposeParDict"] = header("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          manual;
manualCoeffs    { dataFile "cellDecomposition"; }
"""

    for rel, content in files.items():
        p = case_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)


if __name__ == "__main__":
    make_case(Path(sys.argv[1]), sys.argv[2])
