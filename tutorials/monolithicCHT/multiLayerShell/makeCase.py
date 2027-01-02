#!/usr/bin/env python3
"""Generate multi-layer exterior shell & 0-solid pure-fluid vessel verification cases.

Cases (ALL pure-fluid meshes with ZERO 3D solid cells — solidZones ()):
  - vessel_3layer_conv_rad  : 3-layer shell (stainless + insulation + jacket)
                              with combined external convection + radiation.
  - vessel_2layer_fixedT    : 2-layer shell with outerBC fixedTemperature.
  - vessel_2layer_fixedFlux : 2-layer shell with outerBC fixedFlux (heating in).
  - vessel_2layer_lateral   : 2-layer stainless + insulation wall with lateral
                              in-plane spreading (serial reference).
  - vessel_2layer_par2      : Same 2-layer lateral wall split across 2 MPI cores.
  - vessel_2layer_transient : 2-layer transient capacitance + Function1 qExt(t)
                              + restart at t=50s verifying per-layer IOFields.
"""
import shutil
import sys
from pathlib import Path

MU = 1.8e-5
CP = 1005.0
PR = 0.71
KF = MU * CP / PR  # ~0.025479 W/(m K)
TA = 300.0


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

    is_lat = kind in ("vessel_2layer_lateral", "vessel_2layer_par2")
    is_par = kind == "vessel_2layer_par2"
    is_trans = kind == "vessel_2layer_transient"

    if is_lat:
        # Pure fluid channel [0, 0.1] x [0, 0.01] x [0, 0.01] (40x2x1 cells)
        # Top wall `vesselWall` has 2-layer stainless (2mm, k=16) + insulation (10mm, k=0.05)
        # Left edge fixed at 400 K, external h=15 W/m2K, Ta=300 K.
        block_mesh = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0.00 0.00 0.00) (0.10 0.00 0.00) (0.10 0.01 0.00) (0.00 0.01 0.00)
    (0.00 0.00 0.01) (0.10 0.00 0.01) (0.10 0.01 0.01) (0.00 0.01 0.01)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (40 2 1) simpleGrading (1 1 1)
);
boundary
(
    vesselWall { type wall; faces ((3 2 6 7)); }
    leftWall   { type wall; faces ((0 3 7 4)); }
    rightWall  { type wall; faces ((1 5 6 2)); }
    bottomWall { type wall; faces ((0 4 5 1)); }
    sides
    {
        type symmetry;
        faces ((0 1 2 3) (4 7 6 5));
    }
);
"""
        solid_props = header("dictionary", "solidProperties") + """
fluidRegion     fluid;
solidZones      ();
includeKineticEnergy false;
includeBuoyancyWork  false;

shells
{
    vessel
    {
        patch       vesselWall;
        layers
        (
            {
                name        stainless;
                thickness   0.002;
                kappa       16;
                rho         8000;
                Cv          500;
            }
            {
                name        insulation;
                thickness   0.010;
                kappa       0.05;
                rho         100;
                Cv          840;
            }
        );
        outerBC     convection;
        h           15;
        Ta          300;
        edgeFixedT
        {
            leftWall 400;
        }
    }
}
"""
        ddt = "steadyState"
        end_time, dt, write_int = 40, 1, 40
        t_bcs = """
    vesselWall  { type zeroGradient; }
    leftWall    { type zeroGradient; }
    rightWall   { type zeroGradient; }
    bottomWall  { type zeroGradient; }
    sides       { type symmetry; }
"""
        u_bcs = """
    vesselWall  { type noSlip; }
    leftWall    { type noSlip; }
    rightWall   { type noSlip; }
    bottomWall  { type noSlip; }
    sides       { type symmetry; }
"""
        p_bcs = """
    vesselWall  { type zeroGradient; }
    leftWall    { type zeroGradient; }
    rightWall   { type zeroGradient; }
    bottomWall  { type zeroGradient; }
    sides       { type symmetry; }
"""

    else:
        # 1D pure-fluid slab x in [0, 0.01] (10x2x1 cells), leftWall at fixed T,
        # rightWall (`vesselWall`) carries the multi-layer exterior shell!
        nx = 4 if is_trans else 10
        x_end = 0.004 if is_trans else 0.01
        block_mesh = header("dictionary", "blockMeshDict") + f"""
scale 1;
vertices
(
    (0.00     0.00 0.00) ({x_end:g} 0.00 0.00) ({x_end:g} 0.01 0.00) (0.00     0.01 0.00)
    (0.00     0.00 0.01) ({x_end:g} 0.00 0.01) ({x_end:g} 0.01 0.01) (0.00     0.01 0.01)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) ({nx} 2 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall   {{ type wall; faces ((0 3 7 4)); }}
    vesselWall {{ type wall; faces ((1 5 6 2)); }}
    sides
    {{
        type symmetry;
        faces ((0 1 2 3) (4 7 6 5) (0 4 5 1) (3 2 6 7));
    }}
);
"""
        if kind == "vessel_3layer_conv_rad":
            solid_props = header("dictionary", "solidProperties") + """
fluidRegion     fluid;
solidZones      ();
includeKineticEnergy false;
includeBuoyancyWork  false;

shells
{
    vessel
    {
        patch       vesselWall;
        layers
        (
            {
                name        stainless;
                thickness   0.002;
                kappa       16;
                rho         8000;
                Cv          500;
            }
            {
                name        insulation;
                thickness   0.020;
                kappa       0.04;
                rho         100;
                Cv          840;
                Rc          0.005;
            }
            {
                name        jacket;
                thickness   0.001;
                kappa       200;
                rho         2700;
                Cv          900;
            }
        );
        outerBC     convection;
        h           10;
        Ta          300;
        emissivity  0.8;
        Trad        300;
    }
}
"""
            ddt = "steadyState"
            end_time, dt, write_int = 300, 1, 300
            left_t_bc = "leftWall    { type fixedValue; value uniform 450; }"

        elif kind == "vessel_2layer_fixedT":
            solid_props = header("dictionary", "solidProperties") + """
fluidRegion     fluid;
solidZones      ();
includeKineticEnergy false;
includeBuoyancyWork  false;

shells
{
    vessel
    {
        patch       vesselWall;
        layers
        (
            {
                name        stainless;
                thickness   0.004;
                kappa       16;
                rho         8000;
                Cv          500;
            }
            {
                name        insulation;
                thickness   0.020;
                kappa       0.05;
                rho         100;
                Cv          840;
            }
        );
        outerBC     fixedTemperature;
        TExt        320;
    }
}
"""
            ddt = "steadyState"
            end_time, dt, write_int = 300, 1, 300
            left_t_bc = "leftWall    { type fixedValue; value uniform 420; }"

        elif kind == "vessel_2layer_fixedFlux":
            solid_props = header("dictionary", "solidProperties") + """
fluidRegion     fluid;
solidZones      ();
includeKineticEnergy false;
includeBuoyancyWork  false;

shells
{
    vessel
    {
        patch       vesselWall;
        layers
        (
            {
                name        stainless;
                thickness   0.004;
                kappa       16;
                rho         8000;
                Cv          500;
            }
            {
                name        insulation;
                thickness   0.020;
                kappa       0.05;
                rho         100;
                Cv          840;
            }
        );
        outerBC     fixedFlux;
        qExt        500;
    }
}
"""
            ddt = "steadyState"
            end_time, dt, write_int = 350, 1, 350
            left_t_bc = "leftWall    { type fixedValue; value uniform 300; }"

        else:
            # vessel_2layer_transient: insulated leftWall, 2 layers with known
            # total heat capacity C_tot = d0*rho0*Cv0 + d1*rho1*Cv1 heated by
            # outerBC fixedFlux qExt(t) = 1000 W/m^2 for 0..50 s then 0 for 50..100 s.
            # Adiabatic fluid has negligible heat capacity (~4.7 J/m2K vs 12000 J/m2K).
            solid_props = header("dictionary", "solidProperties") + """
fluidRegion     fluid;
solidZones      ();
includeKineticEnergy false;
includeBuoyancyWork  false;

shells
{
    vessel
    {
        patch       vesselWall;
        layers
        (
            {
                name        stainless;
                thickness   0.002;
                kappa       16;
                rho         8000;
                Cv          500;
            }
            {
                name        insulation;
                thickness   0.004;
                kappa       10;
                rho         1000;
                Cv          1000;
            }
        );
        outerBC     fixedFlux;
        qExt
        {
            type    table;
            values
            (
                (0      1000)
                (50     1000)
                (50.01  0)
                (100    0)
            );
        }
    }
}
"""
            ddt = "Euler"
            end_time, dt, write_int = 50, 1, 50
            left_t_bc = "leftWall    { type zeroGradient; }"

        t_bcs = f"""
    {left_t_bc}
    vesselWall  {{ type zeroGradient; }}
    sides       {{ type symmetry; }}
"""
        u_bcs = """
    leftWall    { type noSlip; }
    vesselWall  { type noSlip; }
    sides       { type symmetry; }
"""
        p_bcs = """
    leftWall    { type zeroGradient; }
    vesselWall  { type zeroGradient; }
    sides       { type symmetry; }
"""

    files = {
        "system/blockMeshDict": block_mesh,
        "constant/solidProperties": solid_props,
        "system/controlDict": header("dictionary", "controlDict") + f"""
application     foamMultiRun;
regionSolvers
{{
    fluid       monolithicFluid;
    region0     monolithicEnergy;
}}
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {end_time};
deltaT          {dt};
writeControl    timeStep;
writeInterval   {write_int};
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
""",
        "system/fvSchemes": header("dictionary", "fvSchemes") + f"""
ddtSchemes       {{ default {ddt}; }}
gradSchemes      {{ default Gauss linear; }}
divSchemes
{{
    default                 none;
    div(phiCp,T)            Gauss upwind;
    div(phi,K)              Gauss linear;
}}
laplacianSchemes
{{
    default                 Gauss linear uncorrected;
    laplacian(kappaFace,T)  Gauss linear uncorrected;
}}
interpolationSchemes {{ default linear; }}
snGradSchemes    {{ default uncorrected; }}
""",
        "system/fvSolution": header("dictionary", "fvSolution") + f"""
solvers
{{
    "T.*"
    {{
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-12;
        relTol          0;
    }}
}}
PIMPLE
{{
    nOuterCorrectors        {3 if is_trans else 1};
    nNonOrthogonalCorrectors 0;
}}
relaxationFactors
{{
    equations {{ T 1.0; }}
}}
""",
        "system/fluid/fvSchemes": header("dictionary", "fvSchemes") + f"""
ddtSchemes       {{ default {ddt}; }}
gradSchemes      {{ default Gauss linear; }}
divSchemes
{{
    default         none;
    div(phi,U)      Gauss upwind;
    div(phi,K)      Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear uncorrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes    {{ default uncorrected; }}
""",
        "system/fluid/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    "rho.*" { solver diagonal; }
    "p_rgh.*"
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-12;
        relTol          0;
    }
    "(U|e|h).*"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-12;
        relTol          0;
    }
}
PIMPLE
{
    momentumPredictor   no;
    nOuterCorrectors    1;
    nCorrectors         1;
    nNonOrthogonalCorrectors 0;
    pRefCell            0;
    pRefValue           101325;
}
relaxationFactors
{
    fields    { p_rgh 0.3; }
    equations { U 0.5; }
}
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
    specie          {{ molWeight 28.9; }}
    equationOfState {{ rho 1.18; }}
    thermodynamics  {{ Cp {CP:g}; Hf 0; }}
    transport       {{ mu {MU:g}; Pr {PR:g}; }}
}}
""",
        "constant/fluid/momentumTransport": header("dictionary", "momentumTransport") + """
simulationType  laminar;
""",
        "constant/fluid/thermophysicalTransport": header("dictionary", "thermophysicalTransport") + """
laminar { model Fourier; }
""",
        "constant/fluid/g": header("uniformDimensionedVectorField", "g") + """
dimensions      [0 1 -2 0 0 0 0];
value           (0 0 0);
""",
        "constant/fluid/pRef": header("uniformDimensionedScalarField", "pRef") + """
dimensions      [1 -1 -2 0 0 0 0];
value           101325;
""",
        "0/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TA:g};
boundaryField
{{{t_bcs}}}
""",
        "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {TA:g};
boundaryField
{{{t_bcs}}}
""",
        "0/fluid/U": header("volVectorField", "U") + f"""
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{{{u_bcs}}}
""",
        "0/fluid/p_rgh": header("volScalarField", "p_rgh") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 101325;
boundaryField
{{{p_bcs}}}
""",
        "0/fluid/p": header("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 101325;
boundaryField
{{{p_bcs}}}
""",
    }

    if is_par:
        files["system/decomposeParDict"] = header("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          simple;
simpleCoeffs
{
    n               (2 1 1);
    delta           0.001;
}
"""
        files["system/fluid/decomposeParDict"] = header("dictionary", "decomposeParDict") + """
numberOfSubdomains 2;
method          manual;
manualCoeffs
{
    dataFile        "cellDecomposition";
}
"""

    for rel, content in files.items():
        p = case_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)


if __name__ == "__main__":
    make_case(Path(sys.argv[1]), sys.argv[2])
