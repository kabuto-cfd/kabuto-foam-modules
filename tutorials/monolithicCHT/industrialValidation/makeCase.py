#!/usr/bin/env python3
"""Generate Course 2 industrial validation cases for monolithic CHT:
  1. b7_autostop     : steady CHT with convergenceControl auto-stop (endTime 500)
  2. b5_high_yplus_mono / b5_high_yplus_std : turbulent high-y+ (y+ ~ 50)
     kOmegaSST + alphatJayatillekeWallFunction comparison vs standard foamMultiRun
  3. b4_porous_fan   : monolithic CHT with Darcy-Forchheimer porous filter
     (porosityForce) + internal fan momentum source (semiImplicitSource)
"""
import shutil
import sys
from pathlib import Path

MU = 1.8e-5
CP = 1005.0
PR = 0.71
TIN = 300.0
P0 = 101325.0
KAPPA_AL = 200.0


def header(cls: str, obj: str) -> str:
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
    for rel, content in files.items():
        p = case_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content, encoding="utf-8")


# ------------------------------------------------------------------ B7: Auto-stop
def make_b7_autostop(case_dir: Path) -> None:
    xs = [0.0, 0.03, 0.06, 0.12]
    ys = [0.0, 0.015, 0.03]
    zs = [0.0, 0.0075, 0.0225, 0.03]
    nx, ny, nz = [8, 8, 12], [6, 8], [5, 6, 5]

    def vid(ix, iy, iz):
        return ix + 4 * (iy + 3 * iz)

    verts = [f"    ({x:g} {y:g} {z:g})" for z in zs for y in ys for x in xs]
    blocks, inlet_f, outlet_f, walls_f = [], [], [], []
    for iz in range(3):
        for iy in range(2):
            for ix in range(3):
                v0, v1 = vid(ix, iy, iz), vid(ix + 1, iy, iz)
                v2, v3 = vid(ix + 1, iy + 1, iz), vid(ix, iy + 1, iz)
                v4, v5 = vid(ix, iy, iz + 1), vid(ix + 1, iy, iz + 1)
                v6, v7 = vid(ix + 1, iy + 1, iz + 1), vid(ix, iy + 1, iz + 1)
                zone = "solid" if (ix == 1 and iy == 0 and iz == 1) else "fluid"
                blocks.append(
                    f"    hex ({v0} {v1} {v2} {v3} {v4} {v5} {v6} {v7}) {zone} "
                    f"({nx[ix]} {ny[iy]} {nz[iz]}) simpleGrading (1 1 1)"
                )
                if ix == 0:
                    inlet_f.append(f"({v0} {v4} {v7} {v3})")
                if ix == 2:
                    outlet_f.append(f"({v1} {v2} {v6} {v5})")
                if iy == 0:
                    walls_f.append(f"({v0} {v1} {v5} {v4})")
                if iy == 1:
                    walls_f.append(f"({v3} {v7} {v6} {v2})")
                if iz == 0:
                    walls_f.append(f"({v0} {v3} {v2} {v1})")
                if iz == 2:
                    walls_f.append(f"({v4} {v5} {v6} {v7})")

    bmd = header("dictionary", "blockMeshDict") + (
        "scale 1;\nvertices (\n" + "\n".join(verts) + "\n);\nblocks (\n"
        + "\n".join(blocks) + "\n);\nboundary (\n"
        "    inlet { type patch; faces (\n        " + "\n        ".join(inlet_f) + "\n    ); }\n"
        "    outlet { type patch; faces (\n        " + "\n        ".join(outlet_f) + "\n    ); }\n"
        "    walls { type wall; faces (\n        " + "\n        ".join(walls_f) + "\n    ); }\n"
        ");\n"
    )
    files = {
        "system/blockMeshDict": bmd,
        "system/controlDict": header("dictionary", "controlDict") + """
application     foamMultiRun;
regionSolvers   { fluid monolithicFluid; region0 monolithicEnergy; }
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         500;
deltaT          1;
writeControl    timeStep;
writeInterval   500;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
functions
{
    T_mean_solid
    {
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        cellZone        solid;
        fields          (T);
        operation       volAverage;
        writeFields     false;
        log             false;
    }
    heat_inlet
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        patch           inlet;
        fields          (h);
        weightField     phi;
        operation       sum;
        writeFields     false;
        log             false;
    }
    heat_outlet
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        patch           outlet;
        fields          (h);
        weightField     phi;
        operation       sum;
        writeFields     false;
        log             false;
    }
}
""",
        "system/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default leastSquares; }
divSchemes       { default none; div(phiCp,T) bounded Gauss limitedLinear 1; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
        "system/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    T { solver PBiCGStab; preconditioner { preconditioner GAMG; smoother DILUGaussSeidel; } tolerance 1e-8; relTol 0.01; }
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
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
""",
        "constant/solidProperties": header("dictionary", "solidProperties") + f"""
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (solid);
includeKineticEnergy    true;
includeBuoyancyWork     false;
interfaceNonOrthoMask   true;
default
{{
    rho     2700;
    Cv      900;
    kappa   {KAPPA_AL:g};
}}
zones
{{
    solid {{ kappa {KAPPA_AL:g}; Q 5.0; }}
}}
convergenceControl
{{
    enabled         true;
    minIter         20;
    window          10;
    tempTol         0.02;
    balanceTol      0.01;
    writeFinal      true;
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
    thermodynamics  {{ Cp {CP:g}; Hf 0; }}
    transport       {{ mu {MU:g}; Pr {PR:g}; }}
}}
""",
        "constant/fluid/momentumTransport": header("dictionary", "momentumTransport") + "simulationType laminar;\n",
        "constant/fluid/thermophysicalTransport": header("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
        "0/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN:g};
boundaryField
{{
    inlet   {{ type fixedValue; value uniform {TIN:g}; }}
    outlet  {{ type inletOutlet; inletValue uniform {TIN:g}; value uniform {TIN:g}; }}
    walls   {{ type zeroGradient; }}
}}
""",
        "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN:g};
boundaryField
{{
    inlet          {{ type fixedValue; value uniform {TIN:g}; }}
    outlet         {{ type inletOutlet; inletValue uniform {TIN:g}; value uniform {TIN:g}; }}
    walls          {{ type zeroGradient; }}
    fluid_to_solid {{ type fixedValue; value uniform {TIN:g}; }}
}}
""",
        "0/fluid/U": header("volVectorField", "U") + """
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (1 0 0);
boundaryField
{
    inlet          { type fixedValue; value uniform (1 0 0); }
    outlet         { type inletOutlet; inletValue uniform (0 0 0); value uniform (1 0 0); }
    walls          { type noSlip; }
    fluid_to_solid { type noSlip; }
}
""",
        "0/fluid/p": header("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P0:g};
boundaryField
{{
    inlet          {{ type zeroGradient; }}
    outlet         {{ type fixedValue; value uniform {P0:g}; }}
    walls          {{ type zeroGradient; }}
    fluid_to_solid {{ type zeroGradient; }}
}}
""",
    }
    write_files(case_dir, files)


# ------------------------------------------------------------------ B5: High-y+ turbulent wall function
def make_b5_high_yplus(case_dir: Path, mode: str) -> None:
    """mode: 'mono' (monolithicFluid + monolithicEnergy) or 'std' (standard fluid + solid)."""
    # Channel: L=0.24 m, solid y=[0, 0.01], fluid y=[0.01, 0.05], W=0.04 m (front/back symmetry)
    # 20 uniform cells in fluid y -> dy = 0.002 m -> yP = 0.001 m -> at U=18 m/s, y+ ~ 55!
    xs = [0.0, 0.24]
    ys = [0.0, 0.01, 0.05]
    zs = [0.0, 0.04]

    def vid(ix, iy, iz):
        return ix + 2 * (iy + 3 * iz)

    verts = [f"    ({x:g} {y:g} {z:g})" for z in zs for y in ys for x in xs]
    blocks = [
        f"    hex ({vid(0,0,0)} {vid(1,0,0)} {vid(1,1,0)} {vid(0,1,0)} "
        f"{vid(0,0,1)} {vid(1,0,1)} {vid(1,1,1)} {vid(0,1,1)}) solid (30 4 1) simpleGrading (1 1 1)",
        f"    hex ({vid(0,1,0)} {vid(1,1,0)} {vid(1,2,0)} {vid(0,2,0)} "
        f"{vid(0,1,1)} {vid(1,1,1)} {vid(1,2,1)} {vid(0,2,1)}) fluid (30 20 1) simpleGrading (1 1 1)",
    ]
    bmd = header("dictionary", "blockMeshDict") + (
        "scale 1;\nvertices (\n" + "\n".join(verts) + "\n);\nblocks (\n"
        + "\n".join(blocks) + "\n);\nboundary (\n"
        f"    inlet  {{ type patch; faces (({vid(0,1,0)} {vid(0,1,1)} {vid(0,2,1)} {vid(0,2,0)})); }}\n"
        f"    outlet {{ type patch; faces (({vid(1,1,0)} {vid(1,2,0)} {vid(1,2,1)} {vid(1,1,1)})); }}\n"
        f"    topWall {{ type wall; faces (({vid(0,2,0)} {vid(0,2,1)} {vid(1,2,1)} {vid(1,2,0)})); }}\n"
        "    solidWalls { type wall; faces (\n"
        f"        ({vid(0,0,0)} {vid(1,0,0)} {vid(1,0,1)} {vid(0,0,1)})\n"
        f"        ({vid(0,0,0)} {vid(0,0,1)} {vid(0,1,1)} {vid(0,1,0)})\n"
        f"        ({vid(1,0,0)} {vid(1,1,0)} {vid(1,1,1)} {vid(1,0,1)})\n"
        "    ); }\n"
        "    frontAndBack { type empty; faces (\n"
        f"        ({vid(0,0,0)} {vid(0,1,0)} {vid(1,1,0)} {vid(1,0,0)})\n"
        f"        ({vid(0,1,0)} {vid(0,2,0)} {vid(1,2,0)} {vid(1,1,0)})\n"
        f"        ({vid(0,0,1)} {vid(1,0,1)} {vid(1,1,1)} {vid(0,1,1)})\n"
        f"        ({vid(0,1,1)} {vid(1,1,1)} {vid(1,2,1)} {vid(0,2,1)})\n"
        "    ); }\n"
        ");\n"
    )

    Uin = 18.0
    kIn = 1.5 * (0.05 * Uin) ** 2
    omegaIn = (kIn ** 0.5) / (0.09 ** 0.25 * 0.004)
    q_w = 25.0
    vol_solid = 0.24 * 0.01 * 0.04
    q_vol = q_w / vol_solid

    rs = "fluid monolithicFluid; region0 monolithicEnergy;" if mode == "mono" else "fluid fluid; solid solid;"
    t_region = "region0" if mode == "mono" else "solid"
    t_sel = "cellZone solid;" if mode == "mono" else "cellZone all;"
    n_iter = 300 if mode == "mono" else 2500

    files = {
        "system/blockMeshDict": bmd,
        "system/controlDict": header("dictionary", "controlDict") + f"""
application     foamMultiRun;
regionSolvers   {{ {rs} }}
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {n_iter};
deltaT          1;
writeControl    timeStep;
writeInterval   {n_iter};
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
        region          {t_region};
        {t_sel}
        fields          (T);
        operation       volAverage;
        writeFields     false;
        log             false;
    }}
    yPlus_fluid
    {{
        type            yPlus;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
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
    div(phi,k)       bounded Gauss upwind;
    div(phi,omega)   bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default corrected; }
wallDist         { method meshWave; }
""",
        "system/fluid/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0.01; }
    "(h|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0.01; }
}
SIMPLE { nNonOrthogonalCorrectors 0; }
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; h 0.8; k 0.7; omega 0.7; } }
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
    thermodynamics  {{ Cp {CP:g}; Hf 0; }}
    transport       {{ mu {MU:g}; Pr {PR:g}; }}
}}
""",
        "constant/fluid/momentumTransport": header("dictionary", "momentumTransport") + """
simulationType  RAS;
RAS
{
    model           kOmegaSST;
    turbulence      on;
    printCoeffs     off;
}
""",
        "constant/fluid/thermophysicalTransport": header("dictionary", "thermophysicalTransport") + """
RAS
{
    model           unityLewisEddyDiffusivity;
    Prt             0.85;
}
""",
        "0/fluid/U": header("volVectorField", "U") + f"""
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform ({Uin:g} 0 0);
boundaryField
{{
    inlet          {{ type fixedValue; value uniform ({Uin:g} 0 0); }}
    outlet         {{ type inletOutlet; inletValue uniform (0 0 0); value uniform ({Uin:g} 0 0); }}
    topWall        {{ type noSlip; }}
    fluid_to_solid {{ type noSlip; }}
    frontAndBack   {{ type empty; }}
}}
""",
        "0/fluid/p": header("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P0:g};
boundaryField
{{
    inlet          {{ type zeroGradient; }}
    outlet         {{ type fixedValue; value uniform {P0:g}; }}
    topWall        {{ type zeroGradient; }}
    fluid_to_solid {{ type zeroGradient; }}
    frontAndBack   {{ type empty; }}
}}
""",
        "0/fluid/k": header("volScalarField", "k") + f"""
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform {kIn:.6g};
boundaryField
{{
    inlet          {{ type fixedValue; value uniform {kIn:.6g}; }}
    outlet         {{ type inletOutlet; inletValue uniform {kIn:.6g}; value uniform {kIn:.6g}; }}
    topWall        {{ type kqRWallFunction; value uniform {kIn:.6g}; }}
    fluid_to_solid {{ type kqRWallFunction; value uniform {kIn:.6g}; }}
    frontAndBack   {{ type empty; }}
}}
""",
        "0/fluid/omega": header("volScalarField", "omega") + f"""
dimensions      [0 0 -1 0 0 0 0];
internalField   uniform {omegaIn:.6g};
boundaryField
{{
    inlet          {{ type fixedValue; value uniform {omegaIn:.6g}; }}
    outlet         {{ type inletOutlet; inletValue uniform {omegaIn:.6g}; value uniform {omegaIn:.6g}; }}
    topWall        {{ type omegaWallFunction; value uniform {omegaIn:.6g}; }}
    fluid_to_solid {{ type omegaWallFunction; value uniform {omegaIn:.6g}; }}
    frontAndBack   {{ type empty; }}
}}
""",
        "0/fluid/nut": header("volScalarField", "nut") + """
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet          { type calculated; value uniform 0; }
    outlet         { type calculated; value uniform 0; }
    topWall        { type nutkWallFunction; value uniform 0; }
    fluid_to_solid { type nutkWallFunction; value uniform 0; }
    frontAndBack   { type empty; }
}
""",
        "0/fluid/alphat": header("volScalarField", "alphat") + """
dimensions      [1 -1 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet          { type calculated; value uniform 0; }
    outlet         { type calculated; value uniform 0; }
    topWall        { type compressible::alphatJayatillekeWallFunction; Prt 0.85; value uniform 0; }
    fluid_to_solid { type compressible::alphatJayatillekeWallFunction; Prt 0.85; value uniform 0; }
    frontAndBack   { type empty; }
}
""",
    }

    if mode == "mono":
        files.update({
            "system/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default leastSquares; }
divSchemes       { default none; div(phiCp,T) bounded Gauss limitedLinear 1; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
            "system/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    T { solver PBiCGStab; preconditioner { preconditioner GAMG; smoother DILUGaussSeidel; } tolerance 1e-8; relTol 0.01; }
}
SIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { T 1.0; } }
""",
            "constant/solidProperties": header("dictionary", "solidProperties") + f"""
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (solid);
includeKineticEnergy    true;
includeBuoyancyWork     false;
interfaceNonOrthoMask   true;
default
{{
    rho     2700;
    Cv      900;
    kappa   {KAPPA_AL:g};
}}
zones
{{
    solid {{ kappa {KAPPA_AL:g}; Q {q_w:g}; }}
}}
""",
            "0/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN:g};
boundaryField
{{
    inlet        {{ type fixedValue; value uniform {TIN:g}; }}
    outlet       {{ type inletOutlet; inletValue uniform {TIN:g}; value uniform {TIN:g}; }}
    topWall      {{ type zeroGradient; }}
    solidWalls   {{ type zeroGradient; }}
    frontAndBack {{ type empty; }}
}}
""",
            "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN:g};
boundaryField
{{
    inlet          {{ type fixedValue; value uniform {TIN:g}; }}
    outlet         {{ type inletOutlet; inletValue uniform {TIN:g}; value uniform {TIN:g}; }}
    topWall        {{ type zeroGradient; }}
    fluid_to_solid {{ type fixedValue; value uniform {TIN:g}; }}
    frontAndBack   {{ type empty; }}
}}
""",
        })
    else:
        files.update({
            "system/fvSolution": header("dictionary", "fvSolution") + "SIMPLE { nOuterCorrectors 1; }\nPIMPLE { nOuterCorrectors 1; }\n",
            "system/solid/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default leastSquares; }
divSchemes       { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default corrected; }
""",
            "system/solid/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    "(h|e)" { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0.01; }
}
SIMPLE { nNonOrthogonalCorrectors 0; }
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { "(h|e)" 0.99; } }
""",
            "constant/solid/physicalProperties": header("dictionary", "physicalProperties") + f"""
thermoType
{{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIsoSolid;
    thermo          eConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleInternalEnergy;
}}
mixture
{{
    specie          {{ molWeight 27; }}
    equationOfState {{ rho 2700; }}
    thermodynamics  {{ Cv 900; Hf 0; }}
    transport       {{ kappa {KAPPA_AL:g}; }}
}}
""",
            "constant/solid/fvModels": header("dictionary", "fvModels") + f"""
heatSource
{{
    type            semiImplicitSource;
    cellZone        all;
    volumeMode      specific;
    sources
    {{
        e
        {{
            explicit    {q_vol:.9g};
            implicit    0;
        }}
    }}
}}
""",
            "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN:g};
boundaryField
{{
    inlet          {{ type fixedValue; value uniform {TIN:g}; }}
    outlet         {{ type inletOutlet; inletValue uniform {TIN:g}; value uniform {TIN:g}; }}
    topWall        {{ type zeroGradient; }}
    fluid_to_solid {{ type coupledTemperature; value uniform {TIN:g}; }}
    frontAndBack   {{ type empty; }}
}}
""",
            "0/solid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN:g};
boundaryField
{{
    solidWalls     {{ type zeroGradient; }}
    solid_to_fluid {{ type coupledTemperature; value uniform {TIN:g}; }}
    frontAndBack   {{ type empty; }}
}}
""",
        })

    write_files(case_dir, files)


# ------------------------------------------------------------------ B4: Porous filter + internal fan fvModels
def make_b4_porous_fan(case_dir: Path) -> None:
    # Duct x=[0, 0.16]:
    #   [0.00, 0.02] inlet plenum
    #   [0.02, 0.04] fanZone (internal momentum source driving flow from 0 Pa inlet to 0 Pa outlet!)
    #   [0.04, 0.06] filter (Darcy-Forchheimer porous dust filter!)
    #   [0.06, 0.10] heated solid block on bottom half y=[0, 0.015] (Q = 5 W, k = 200)
    #   [0.10, 0.16] outlet duct
    xs = [0.0, 0.02, 0.04, 0.06, 0.10, 0.16]
    ys = [0.0, 0.015, 0.03]
    zs = [0.0, 0.03]
    nx = [4, 4, 4, 8, 10]
    ny = [5, 6]

    def vid(ix, iy, iz):
        return ix + 6 * (iy + 3 * iz)

    verts = [f"    ({x:g} {y:g} {z:g})" for z in zs for y in ys for x in xs]
    blocks, inlet_f, outlet_f, walls_f, fb_f = [], [], [], [], []
    for iy in range(2):
        for ix in range(5):
            v0, v1 = vid(ix, iy, 0), vid(ix + 1, iy, 0)
            v2, v3 = vid(ix + 1, iy + 1, 0), vid(ix, iy + 1, 0)
            v4, v5 = vid(ix, iy, 1), vid(ix + 1, iy, 1)
            v6, v7 = vid(ix + 1, iy + 1, 1), vid(ix, iy + 1, 1)
            if ix == 3 and iy == 0:
                zone = "solid"
            elif ix == 1:
                zone = "fanZone"
            elif ix == 2:
                zone = "filter"
            else:
                zone = "fluid"
            blocks.append(
                f"    hex ({v0} {v1} {v2} {v3} {v4} {v5} {v6} {v7}) {zone} "
                f"({nx[ix]} {ny[iy]} 1) simpleGrading (1 1 1)"
            )
            if ix == 0:
                inlet_f.append(f"({v0} {v4} {v7} {v3})")
            if ix == 4:
                outlet_f.append(f"({v1} {v2} {v6} {v5})")
            if iy == 0:
                walls_f.append(f"({v0} {v1} {v5} {v4})")
            if iy == 1:
                walls_f.append(f"({v3} {v7} {v6} {v2})")
            fb_f.append(f"({v0} {v3} {v2} {v1})")
            fb_f.append(f"({v4} {v5} {v6} {v7})")

    bmd = header("dictionary", "blockMeshDict") + (
        "scale 1;\nvertices (\n" + "\n".join(verts) + "\n);\nblocks (\n"
        + "\n".join(blocks) + "\n);\nboundary (\n"
        "    inlet { type patch; faces (\n        " + "\n        ".join(inlet_f) + "\n    ); }\n"
        "    outlet { type patch; faces (\n        " + "\n        ".join(outlet_f) + "\n    ); }\n"
        "    walls { type wall; faces (\n        " + "\n        ".join(walls_f) + "\n    ); }\n"
        "    frontAndBack { type empty; faces (\n        " + "\n        ".join(fb_f) + "\n    ); }\n"
        ");\n"
    )
    files = {
        "system/blockMeshDict": bmd,
        "system/controlDict": header("dictionary", "controlDict") + """
application     foamMultiRun;
regionSolvers   { fluid monolithicFluid; region0 monolithicEnergy; }
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         250;
deltaT          1;
writeControl    timeStep;
writeInterval   250;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
functions
{
    T_mean_solid
    {
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          region0;
        cellZone        solid;
        fields          (T);
        operation       volAverage;
        writeFields     false;
        log             false;
    }
    p_fan
    {
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        cellZone        fanZone;
        fields          (p);
        operation       volAverage;
        writeFields     false;
        log             false;
    }
    p_filter
    {
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        cellZone        filter;
        fields          (p);
        operation       volAverage;
        writeFields     false;
        log             false;
    }
    U_outlet
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        patch           outlet;
        fields          (U);
        operation       areaAverage;
        writeFields     false;
        log             false;
    }
    heat_inlet
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        patch           inlet;
        fields          (h);
        weightField     phi;
        operation       sum;
        writeFields     false;
        log             false;
    }
    heat_outlet
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        patch           outlet;
        fields          (h);
        weightField     phi;
        operation       sum;
        writeFields     false;
        log             false;
    }
}
""",
        "system/fvSchemes": header("dictionary", "fvSchemes") + """
ddtSchemes       { default steadyState; }
gradSchemes      { default leastSquares; }
divSchemes       { default none; div(phiCp,T) bounded Gauss limitedLinear 1; }
laplacianSchemes { default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes    { default uncorrected; }
""",
        "system/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    T { solver PBiCGStab; preconditioner { preconditioner GAMG; smoother DILUGaussSeidel; } tolerance 1e-8; relTol 0.01; }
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
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
""",
        "constant/solidProperties": header("dictionary", "solidProperties") + f"""
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (solid);
includeKineticEnergy    true;
includeBuoyancyWork     false;
interfaceNonOrthoMask   true;
default
{{
    rho     2700;
    Cv      900;
    kappa   {KAPPA_AL:g};
}}
zones
{{
    solid {{ kappa {KAPPA_AL:g}; Q 5.0; }}
}}
""",
        "constant/fluid/fvModels": header("dictionary", "fvModels") + """
internalFan
{
    type            semiImplicitSource;
    cellZone        fanZone;
    volumeMode      specific;
    sources
    {
        U
        {
            explicit    (600 0 0);
            implicit    0;
        }
    }
}

dustFilter
{
    type            porosityForce;
    porosityForce
    {
        cellZone        filter;
        type            DarcyForchheimer;
        d               (1.5e6 1.5e6 1.5e6);
        f               (200 200 200);
        coordinateSystem
        {
            type    cartesian;
            origin  (0 0 0);
            coordinateRotation
            {
                type    axesRotation;
                e1      (1 0 0);
                e3      (0 0 1);
            }
        }
    }
}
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
    thermodynamics  {{ Cp {CP:g}; Hf 0; }}
    transport       {{ mu {MU:g}; Pr {PR:g}; }}
}}
""",
        "constant/fluid/momentumTransport": header("dictionary", "momentumTransport") + "simulationType laminar;\n",
        "constant/fluid/thermophysicalTransport": header("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n",
        "0/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN:g};
boundaryField
{{
    inlet        {{ type inletOutlet; inletValue uniform {TIN:g}; value uniform {TIN:g}; }}
    outlet       {{ type inletOutlet; inletValue uniform {TIN:g}; value uniform {TIN:g}; }}
    walls        {{ type zeroGradient; }}
    frontAndBack {{ type empty; }}
}}
""",
        "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TIN:g};
boundaryField
{{
    inlet          {{ type inletOutlet; inletValue uniform {TIN:g}; value uniform {TIN:g}; }}
    outlet         {{ type inletOutlet; inletValue uniform {TIN:g}; value uniform {TIN:g}; }}
    walls          {{ type zeroGradient; }}
    fluid_to_solid {{ type fixedValue; value uniform {TIN:g}; }}
    frontAndBack   {{ type empty; }}
}}
""",
        "0/fluid/U": header("volVectorField", "U") + """
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0.5 0 0);
boundaryField
{
    inlet          { type pressureInletOutletVelocity; value uniform (0.5 0 0); }
    outlet         { type pressureInletOutletVelocity; value uniform (0.5 0 0); }
    walls          { type noSlip; }
    fluid_to_solid { type noSlip; }
    frontAndBack   { type empty; }
}
""",
        "0/fluid/p": header("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {P0:g};
boundaryField
{{
    inlet          {{ type totalPressure; p0 uniform {P0:g}; value uniform {P0:g}; }}
    outlet         {{ type fixedValue; value uniform {P0:g}; }}
    walls          {{ type zeroGradient; }}
    fluid_to_solid {{ type zeroGradient; }}
    frontAndBack   {{ type empty; }}
}}
""",
    }
    write_files(case_dir, files)


if __name__ == "__main__":
    out_dir = Path(sys.argv[1])
    kind = sys.argv[2]
    if kind == "b7_autostop":
        make_b7_autostop(out_dir)
    elif kind == "b5_mono":
        make_b5_high_yplus(out_dir, "mono")
    elif kind == "b5_std":
        make_b5_high_yplus(out_dir, "std")
    elif kind == "b4_porous_fan":
        make_b4_porous_fan(out_dir)
    else:
        raise SystemExit(f"Unknown case kind: {kind}")
