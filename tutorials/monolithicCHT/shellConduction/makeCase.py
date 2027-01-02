#!/usr/bin/env python3
"""Generate thin-shell thermal conduction verification cases for monolithicEnergy.

Cases:
  - fin_patch       : External thin Al patch shell with in-plane 2D conduction,
                      fixed-T base edge, and external convection (1D fin exact).
  - fin_par2        : 2-core MPI parallel split across the thin shell (must
                      match fin_patch).
  - baffle_internal : 0-thickness internal faceZone baffle with through-plane
                      resistance d/kappaNormal and surface heat source Q.
  - transient_shell : Transient shell thermal capacitance d*rho*Cv*dTs/dt with
                      Function1 q(t) square-wave heating & cooling.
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

    is_fin = kind in ("fin_patch", "fin_par2")
    is_par = kind == "fin_par2"
    is_baffle = kind == "baffle_internal"
    is_trans = kind == "transient_shell"

    if is_fin:
        # 3D domain: x in [0, 0.1] (40 cells), y in [0, 0.02], z in [0, 0.01]
        # Bottom half y in [0, 0.005] is solid, top half y in [0.005, 0.02] is
        # stagnant air; topShell (y=0.02) is thin Al shell (d=1mm, k=200, h=20)
        # with leftWall edge fixed at 350 K.
        block_mesh = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0.00 0.000 0.00) (0.10 0.000 0.00) (0.10 0.005 0.00) (0.00 0.005 0.00)
    (0.00 0.020 0.00) (0.10 0.020 0.00)
    (0.00 0.000 0.01) (0.10 0.000 0.01) (0.10 0.005 0.01) (0.00 0.005 0.01)
    (0.00 0.020 0.01) (0.10 0.020 0.01)
);
blocks
(
    hex (0 1 2 3 6 7 8 9)     solid (40 1 1) simpleGrading (1 1 1)
    hex (3 2 5 4 9 8 11 10)   fluid (40 3 1) simpleGrading (1 1 1)
);
boundary
(
    topShell   { type wall; faces ((4 5 11 10)); }
    leftWall   { type wall; faces ((0 3 9 6) (3 4 10 9)); }
    rightWall  { type wall; faces ((1 7 8 2) (2 8 11 5)); }
    bottomWall { type wall; faces ((0 6 7 1)); }
    sides
    {
        type symmetry;
        faces
        (
            (0 1 2 3) (3 2 5 4)
            (6 9 8 7) (9 10 11 8)
        );
    }
);
"""
        solid_props = header("dictionary", "solidProperties") + """
fluidRegion     fluid;
interfacePatch  fluid_to_solid;
solidZones      (solid);
includeKineticEnergy false;
includeBuoyancyWork  false;

default
{
    kappa       1.0;
    rho         2700;
    Cv          900;
}

zones
{
    solid { kappa 1.0; }
}

shells
{
    casing
    {
        patch       topShell;
        thickness   0.001;
        kappa       200;
        kappaNormal 200;
        rho         2700;
        Cv          900;
        h           20;
        Ta          300;
        edgeFixedT
        {
            leftWall 350;
        }
    }
}
"""
        ddt = "steadyState"
        end_time, dt, write_int = 40, 1, 40
        t_bcs = """
    topShell    { type zeroGradient; }
    leftWall    { type zeroGradient; }
    rightWall   { type zeroGradient; }
    bottomWall  { type zeroGradient; }
    sides       { type symmetry; }
"""
        ft_bcs = """
    topShell    { type zeroGradient; }
    leftWall    { type zeroGradient; }
    rightWall   { type zeroGradient; }
    sides       { type symmetry; }
"""
        u_bcs = """
    topShell    { type noSlip; }
    leftWall    { type noSlip; }
    rightWall   { type noSlip; }
    sides       { type symmetry; }
"""
        p_bcs = """
    topShell    { type zeroGradient; }
    leftWall    { type zeroGradient; }
    rightWall   { type zeroGradient; }
    sides       { type symmetry; }
"""
        topo_set = None

    elif is_baffle:
        # 1D x-domain: solid [0, 0.005] + fluid1 [0.005, 0.0125] | baffle | fluid2 [0.0125, 0.02]
        # Baffle at x = 0.0125 is a 0-thickness internal faceZone with d=2mm,
        # kappaNormal=0.2 (R=0.01 m^2K/W), kappa=200, Q=0.02 W on A=1e-4 m^2.
        block_mesh = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0.0000 0.00 0.00) (0.0050 0.00 0.00) (0.0125 0.00 0.00) (0.0200 0.00 0.00)
    (0.0000 0.01 0.00) (0.0050 0.01 0.00) (0.0125 0.01 0.00) (0.0200 0.01 0.00)
    (0.0000 0.00 0.01) (0.0050 0.00 0.01) (0.0125 0.00 0.01) (0.0200 0.00 0.01)
    (0.0000 0.01 0.01) (0.0050 0.01 0.01) (0.0125 0.01 0.01) (0.0200 0.01 0.01)
);
blocks
(
    hex (0 1 5 4 8  9  13 12) solid (4 1 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9  10 14 13) fluid (6 1 1) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) fluid (6 1 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall  { type wall; faces ((0 4 12 8)); }
    rightWall { type wall; faces ((3 11 15 7)); }
    sides
    {
        type symmetry;
        faces
        (
            (0 1 5 4) (1 2 6 5) (2 3 7 6)
            (8 12 13 9) (9 13 14 10) (10 14 15 11)
            (0 8 9 1) (1 9 10 2) (2 10 11 3)
            (4 5 13 12) (5 6 14 13) (6 7 15 14)
        );
    }
);
"""
        topo_set = header("dictionary", "topoSetDict") + """
actions
(
    {
        name    baffleSet;
        type    faceSet;
        action  new;
        source  boxToFace;
        box     (0.0124 -1 -1) (0.0126 1 1);
    }
    {
        name    baffleFaces;
        type    faceZoneSet;
        action  new;
        source  setToFaceZone;
        faceSet baffleSet;
    }
);
"""
        solid_props = header("dictionary", "solidProperties") + """
fluidRegion     fluid;
interfacePatch  fluid_to_solid;
solidZones      (solid);
includeKineticEnergy false;
includeBuoyancyWork  false;

default
{
    kappa       10;
    rho         2700;
    Cv          900;
}

zones
{
    solid { kappa 10; }
}

shells
{
    baffle
    {
        faceZone    baffleFaces;
        thickness   0.002;
        kappa       200;
        kappaNormal 0.02;
        rho         2700;
        Cv          900;
        Q           0.02;
    }
}
"""
        ddt = "steadyState"
        end_time, dt, write_int = 60, 1, 60
        t_bcs = """
    leftWall    { type fixedValue; value uniform 350; }
    rightWall   { type fixedValue; value uniform 300; }
    sides       { type symmetry; }
"""
        ft_bcs = """
    rightWall   { type fixedValue; value uniform 300; }
    sides       { type symmetry; }
"""
        u_bcs = """
    rightWall   { type noSlip; }
    sides       { type symmetry; }
"""
        p_bcs = """
    rightWall   { type zeroGradient; }
    sides       { type symmetry; }
"""

    else:
        # transient_shell: thin Al shell (d=2mm, rho=2700, Cv=900 -> C''=4860 J/m2K)
        # on topShell (A=1e-4 m2), h=50 W/m2K, Ta=300 K, q(t)=2000 W/m2 for t<=100s then 0.
        # Tiny low-heat-capacity air+solid column underneath (adiabatic bottom) so
        # shell capacitance dominates -> matches analytical lumped ODE to < 0.5%!
        block_mesh = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0.00 0.000 0.00) (0.01 0.000 0.00) (0.01 0.001 0.00) (0.00 0.001 0.00)
    (0.00 0.002 0.00) (0.01 0.002 0.00)
    (0.00 0.000 0.01) (0.01 0.000 0.01) (0.01 0.001 0.01) (0.00 0.001 0.01)
    (0.00 0.002 0.01) (0.01 0.002 0.01)
);
blocks
(
    hex (0 1 2 3 6 7 8 9)     solid (2 1 1) simpleGrading (1 1 1)
    hex (3 2 5 4 9 8 11 10)   fluid (2 2 1) simpleGrading (1 1 1)
);
boundary
(
    topShell   { type wall; faces ((4 5 11 10)); }
    bottomWall { type wall; faces ((0 6 7 1)); }
    sides
    {
        type symmetry;
        faces
        (
            (0 1 2 3) (3 2 5 4)
            (6 9 8 7) (9 10 11 8)
            (0 3 9 6) (3 4 10 9)
            (1 7 8 2) (2 8 11 5)
        );
    }
);
"""
        solid_props = header("dictionary", "solidProperties") + """
fluidRegion     fluid;
interfacePatch  fluid_to_solid;
solidZones      (solid);
includeKineticEnergy false;
includeBuoyancyWork  false;

default
{
    kappa       1e-4;
    rho         1;
    Cv          1;
}

zones
{
    solid { kappa 1e-4; rho 1; Cv 1; }
}

shells
{
    plate
    {
        patch       topShell;
        thickness   0.002;
        kappa       200;
        kappaNormal 200;
        rho         2700;
        Cv          900;
        h           50;
        Ta          300;
        q
        {
            type    table;
            values
            (
                (0      2000)
                (100    2000)
                (100.01 0)
                (200    0)
            );
        }
    }
}
"""
        ddt = "backward"
        end_time, dt, write_int = 200, 1, 100
        t_bcs = """
    topShell    { type zeroGradient; }
    bottomWall  { type zeroGradient; }
    sides       { type symmetry; }
"""
        ft_bcs = """
    topShell    { type zeroGradient; }
    sides       { type symmetry; }
"""
        u_bcs = """
    topShell    { type noSlip; }
    sides       { type symmetry; }
"""
        p_bcs = """
    topShell    { type zeroGradient; }
    sides       { type symmetry; }
"""
        topo_set = None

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
startFrom       startTime;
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
{{{ft_bcs}    fluid_to_solid {{ type fixedValue; value uniform {TA:g}; }}
}}
""",
        "0/fluid/U": header("volVectorField", "U") + f"""
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{{{u_bcs}    fluid_to_solid {{ type noSlip; }}
}}
""",
        "0/fluid/p_rgh": header("volScalarField", "p_rgh") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 101325;
boundaryField
{{{p_bcs}    fluid_to_solid {{ type zeroGradient; }}
}}
""",
        "0/fluid/p": header("volScalarField", "p") + f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 101325;
boundaryField
{{{p_bcs}    fluid_to_solid {{ type zeroGradient; }}
}}
""",
    }

    if topo_set is not None:
        files["system/topoSetDict"] = topo_set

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
