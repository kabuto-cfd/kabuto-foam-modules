#!/usr/bin/env python3
"""Generate OpenFOAM-14 verification cases for advanced monolithic CHT features:

  - aniso_rot30_1d        : 30-deg rotated symmTensor Kappa (1D slab, exact K_xx)
  - aniso_rot30_2d        : 30-deg rotated symmTensor Kappa (2D insulated strip,
                            transverse tilt -K_xy/K_yy and effective K_eff)
  - temp_dep_kappa        : Temperature-dependent solid kappa(T) = 50 + 0.5*(T-300)
  - temp_dep_qoft_cv      : Transient Cv(T) + PTC heater QofT(T) ODE verification
  - multi_fluid_air_water : Simultaneous air + water regions around heated Al block
  - multi_fluid_par2      : Same air + water CHT decomposed across 2 MPI ranks
  - mpi_cellweights_4p    : 90%-solid / 10%-fluid block on 4 MPI ranks using
                            prepMonolithicCHT -cellWeights + weightField cellWeights
  - contact_facezones_auto: Auto-generated contactFaceZones (zonePair + plane + box)
                            coupled with contactResistance
"""
import math
import shutil
import sys
from pathlib import Path

CP_AIR = 1005.0
PR_AIR = 0.71
MU_AIR = 1.8e-5
KF_AIR = MU_AIR * CP_AIR / PR_AIR

# High-k fluid (k_f = 20 W/mK) used for 1D/2D solid analytical checks
KF_HIGH = 20.0
MU_HIGH = KF_HIGH * PR_AIR / CP_AIR

# Liquid water (constant rho=997, cp=4184, Pr=6.2, mu=8.9e-4 -> k=0.6006 W/mK)
RHO_WATER = 997.0
CP_WATER = 4184.0
PR_WATER = 6.2
MU_WATER = 8.9e-4
KF_WATER = MU_WATER * CP_WATER / PR_WATER


def header(cls: str, obj: str) -> str:
    return (
        "FoamFile\n"
        "{\n"
        "    format      ascii;\n"
        f"    class       {cls};\n"
        f"    object      {obj};\n"
        "}\n"
    )


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="ascii")


def write_fluid_region_files(
    case_dir: Path,
    region: str,
    interface_patch: str,
    t_bcs: str,
    u_bcs: str,
    p_bcs: str,
    mu: float = MU_AIR,
    cp: float = CP_AIR,
    pr: float = PR_AIR,
    rho_const: float | None = 1.2,
    t0: float = 300.0,
    ddt: str = "steadyState",
    n_procs: int = 1,
) -> None:
    r0 = case_dir / "0" / region
    rc = case_dir / "constant" / region
    rs = case_dir / "system" / region

    write(
        r0 / "T",
        header("volScalarField", "T")
        + f"dimensions      [0 0 0 1 0 0 0];\n"
        f"internalField   uniform {t0:g};\n"
        "boundaryField\n{\n"
        + t_bcs
        + f"    {interface_patch} {{ type fixedValue; value uniform {t0:g}; }}\n"
        "}\n",
    )
    write(
        r0 / "U",
        header("volVectorField", "U")
        + "dimensions      [0 1 -1 0 0 0 0];\n"
        "internalField   uniform (0 0 0);\n"
        "boundaryField\n{\n"
        + u_bcs
        + f"    {interface_patch} {{ type noSlip; }}\n"
        "}\n",
    )
    write(
        r0 / "p",
        header("volScalarField", "p")
        + "dimensions      [1 -1 -2 0 0 0 0];\n"
        "internalField   uniform 101325;\n"
        "boundaryField\n{\n"
        + p_bcs
        + f"    {interface_patch} {{ type calculated; value uniform 101325; }}\n"
        "}\n",
    )
    write(
        r0 / "p_rgh",
        header("volScalarField", "p_rgh")
        + "dimensions      [1 -1 -2 0 0 0 0];\n"
        "internalField   uniform 101325;\n"
        "boundaryField\n{\n"
        + p_bcs
        + f"    {interface_patch} {{ type fixedFluxPressure; value uniform 101325; }}\n"
        "}\n",
    )

    if rho_const is not None:
        thermo = (
            "thermoType\n{\n"
            "    type            heRhoThermo;\n"
            "    mixture         pureMixture;\n"
            "    transport       const;\n"
            "    thermo          hConst;\n"
            "    equationOfState rhoConst;\n"
            "    specie          specie;\n"
            "    energy          sensibleEnthalpy;\n"
            "}\n"
            "mixture\n{\n"
            "    specie          { molWeight 18.015; }\n"
            f"    equationOfState {{ rho {rho_const:.9g}; }}\n"
            f"    thermodynamics  {{ Cp {cp:.9g}; Hf 0; }}\n"
            f"    transport       {{ mu {mu:.9g}; Pr {pr:.9g}; }}\n"
            "}\n"
        )
    else:
        thermo = (
            "thermoType\n{\n"
            "    type            heRhoThermo;\n"
            "    mixture         pureMixture;\n"
            "    transport       const;\n"
            "    thermo          hConst;\n"
            "    equationOfState perfectGas;\n"
            "    specie          specie;\n"
            "    energy          sensibleEnthalpy;\n"
            "}\n"
            "mixture\n{\n"
            "    specie          { molWeight 28.96; }\n"
            f"    thermodynamics  {{ Cp {cp:.9g}; Hf 0; }}\n"
            f"    transport       {{ mu {mu:.9g}; Pr {pr:.9g}; }}\n"
            "}\n"
        )
    write(rc / "physicalProperties", header("dictionary", "physicalProperties") + thermo)
    write(
        rc / "momentumTransport",
        header("dictionary", "momentumTransport")
        + "simulationType  laminar;\n",
    )
    write(
        rc / "thermophysicalTransport",
        header("dictionary", "thermophysicalTransport")
        + "laminar { model Fourier; }\n",
    )
    write(
        rc / "g",
        header("uniformDimensionedVectorField", "g")
        + "dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 0 0);\n",
    )
    write(
        rs / "fvSchemes",
        header("dictionary", "fvSchemes")
        + f"ddtSchemes       {{ default {ddt}; }}\n"
        "gradSchemes      { default Gauss linear; }\n"
        "divSchemes       { default none; div(phi,U) bounded Gauss upwind; "
        "div(phi,K) bounded Gauss upwind; div(phi,h) bounded Gauss upwind; "
        "div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }\n"
        "laplacianSchemes { default Gauss linear corrected; }\n"
        "interpolationSchemes { default linear; }\n"
        "snGradSchemes    { default corrected; }\n",
    )
    write(
        rs / "fvSolution",
        header("dictionary", "fvSolution")
        + "solvers\n{\n"
        "    \"rho.*\" { solver diagonal; }\n"
        "    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0.01; }\n"
        "    p_rghFinal { $p_rgh; relTol 0; }\n"
        "    \"(U|h)\" { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0.01; }\n"
        "    \"(U|h)Final\" { $U; relTol 0; }\n"
        "}\n"
        "SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }\n"
        "PIMPLE { nOuterCorrectors 1; nCorrectors 1; nNonOrthogonalCorrectors 0; "
        "pRefCell 0; pRefValue 101325; }\n"
        "relaxationFactors { fields { p_rgh 0.3; } equations { U 0.7; } }\n",
    )
    if n_procs > 1:
        write(
            rs / "decomposeParDict",
            header("dictionary", "decomposeParDict")
            + f"numberOfSubdomains {n_procs};\n"
            "method          manual;\n"
            "manualCoeffs    { dataFile \"cellDecomposition\"; }\n",
        )


def write_region0_common(
    case_dir: Path,
    block_mesh: str,
    solid_props: str,
    t0_bcs: str,
    region_solvers: str,
    ddt: str = "steadyState",
    end_time: float = 20,
    dt: float = 1,
    write_int: float = 20,
    t0: float = 300.0,
    n_non_ortho: int = 2,
    n_procs: int = 1,
    weight_field: str | None = None,
    decomp_method: str = "scotch",
) -> None:
    write(case_dir / "system" / "blockMeshDict", block_mesh)
    write(case_dir / "constant" / "solidProperties", solid_props)
    write(
        case_dir / "0" / "T",
        header("volScalarField", "T")
        + "dimensions      [0 0 0 1 0 0 0];\n"
        f"internalField   uniform {t0:g};\n"
        "boundaryField\n{\n"
        + t0_bcs
        + "}\n",
    )
    write(
        case_dir / "system" / "fvSchemes",
        header("dictionary", "fvSchemes")
        + f"ddtSchemes       {{ default {ddt}; }}\n"
        "gradSchemes      { default leastSquares; }\n"
        "divSchemes       { default none; div(phiCp,T) bounded Gauss upwind; }\n"
        "laplacianSchemes { default Gauss linear uncorrected; "
        "laplacian(kappaFace,T) Gauss linear uncorrected; }\n"
        "interpolationSchemes { default linear; }\n"
        "snGradSchemes    { default uncorrected; }\n",
    )
    write(
        case_dir / "system" / "fvSolution",
        header("dictionary", "fvSolution")
        + "solvers\n{\n"
        "    T\n    {\n"
        "        solver          PBiCGStab;\n"
        "        preconditioner  DILU;\n"
        "        tolerance       1e-11;\n"
        "        relTol          0;\n"
        "    }\n"
        "    TFinal\n    {\n"
        "        $T;\n"
        "        relTol          0;\n"
        "    }\n"
        "}\n"
        f"SIMPLE {{ nOuterCorrectors 1; nNonOrthogonalCorrectors {n_non_ortho}; }}\n"
        f"PIMPLE {{ nOuterCorrectors 1; nNonOrthogonalCorrectors {n_non_ortho}; }}\n"
        "relaxationFactors { equations { T 1; } }\n",
    )
    write(
        case_dir / "system" / "controlDict",
        header("dictionary", "controlDict")
        + "application     foamMultiRun;\n"
        f"regionSolvers   {{ {region_solvers} }}\n"
        "startFrom       startTime;\n"
        "startTime       0;\n"
        "stopAt          endTime;\n"
        f"endTime         {end_time:g};\n"
        f"deltaT          {dt:g};\n"
        "writeControl    timeStep;\n"
        f"writeInterval   {write_int:g};\n"
        "purgeWrite      0;\n"
        "writeFormat     ascii;\n"
        "writePrecision  10;\n"
        "writeCompression off;\n"
        "timeFormat      general;\n"
        "timePrecision   6;\n"
        "runTimeModifiable false;\n"
        "libs\n(\n"
        "    \"libmonolithicFluidSolver.so\"\n"
        "    \"libmonolithicEnergySolver.so\"\n"
        ");\n",
    )
    if n_procs > 1:
        wf_line = f"weightField     {weight_field};\n" if weight_field else ""
        write(
            case_dir / "system" / "decomposeParDict",
            header("dictionary", "decomposeParDict")
            + f"numberOfSubdomains {n_procs};\n"
            f"method          {decomp_method};\n"
            + wf_line,
        )


def make_case(case_dir: Path, kind: str) -> None:
    if case_dir.exists():
        shutil.rmtree(case_dir)

    if kind in ("aniso_rot30_1d", "aniso_rot30_2d"):
        is_2d = kind == "aniso_rot30_2d"
        if is_2d:
            x_s, x_e, ly = 0.18, 0.20, 0.04
            nx_s, nx_f, ny = 36, 4, 16
        else:
            x_s, x_e, ly = 0.08, 0.10, 0.01
            nx_s, nx_f, ny = 16, 4, 1

        c30 = math.cos(math.pi / 6.0)
        s30 = math.sin(math.pi / 6.0)

        block_mesh = header("dictionary", "blockMeshDict") + f"""
scale 1;
vertices
(
    (0     0    0) ({x_s} 0    0) ({x_e} 0    0)
    (0     {ly} 0) ({x_s} {ly} 0) ({x_e} {ly} 0)
    (0     0    0.01) ({x_s} 0    0.01) ({x_e} 0    0.01)
    (0     {ly} 0.01) ({x_s} {ly} 0.01) ({x_e} {ly} 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9)  solid ({nx_s} {ny} 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid ({nx_f} {ny} 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall   {{ type wall; faces ((0 3 9 6)); }}
    rightWall  {{ type wall; faces ((2 8 11 5)); }}
    topBottom  {{ type wall; faces ((0 6 7 1) (1 7 8 2) (3 4 10 9) (4 5 11 10)); }}
    sides
    {{
        type symmetry;
        faces
        (
            (0 1 4 3) (1 2 5 4)
            (6 9 10 7) (7 10 11 8)
        );
    }}
);
"""
        solid_props = header("dictionary", "solidProperties") + f"""
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (solid);
includeKineticEnergy    false;
includeBuoyancyWork     false;
interfaceNonOrthoMask   false;
default
{{
    rho     2000;
    Cv      1000;
    kappa   10;
}}
zones
{{
    solid
    {{
        Kappa   (100 10 5);
        coordinateSystem
        {{
            e1  ({c30:.12g} {s30:.12g} 0);
            e3  (0 0 1);
        }}
    }}
}}
"""
        t0_bcs = (
            "    leftWall   { type fixedValue; value uniform 400; }\n"
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    topBottom  { type zeroGradient; }\n"
            "    sides      { type symmetry; }\n"
        )
        t_f_bcs = (
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    topBottom  { type zeroGradient; }\n"
            "    sides      { type symmetry; }\n"
        )
        u_f_bcs = (
            "    rightWall  { type noSlip; }\n"
            "    topBottom  { type noSlip; }\n"
            "    sides      { type symmetry; }\n"
        )
        p_f_bcs = (
            "    rightWall  { type fixedFluxPressure; value uniform 101325; }\n"
            "    topBottom  { type fixedFluxPressure; value uniform 101325; }\n"
            "    sides      { type symmetry; }\n"
        )
        write_region0_common(
            case_dir, block_mesh, solid_props, t0_bcs,
            "fluid monolithicFluid; region0 monolithicEnergy;",
            end_time=40 if is_2d else 15, dt=1, write_int=40 if is_2d else 15,
            n_non_ortho=4 if is_2d else 2,
        )
        write_fluid_region_files(
            case_dir, "fluid", "fluid_to_solid",
            t_f_bcs, u_f_bcs, p_f_bcs, mu=MU_HIGH,
        )
        return

    if kind == "temp_dep_kappa":
        block_mesh = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0    0    0) (0.08 0    0) (0.10 0    0)
    (0    0.01 0) (0.08 0.01 0) (0.10 0.01 0)
    (0    0    0.01) (0.08 0    0.01) (0.10 0    0.01)
    (0    0.01 0.01) (0.08 0.01 0.01) (0.10 0.01 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9)  solid (32 1 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid (8 1 1)  simpleGrading (1 1 1)
);
boundary
(
    leftWall   { type wall; faces ((0 3 9 6)); }
    rightWall  { type wall; faces ((2 8 11 5)); }
    sides
    {
        type symmetry;
        faces
        (
            (0 6 7 1) (1 7 8 2) (3 4 10 9) (4 5 11 10)
            (0 1 4 3) (1 2 5 4) (6 9 10 7) (7 10 11 8)
        );
    }
);
"""
        solid_props = header("dictionary", "solidProperties") + """
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (solid);
includeKineticEnergy    false;
includeBuoyancyWork     false;
default
{
    rho     2000;
    Cv      1000;
    kappa   50;
}
zones
{
    solid
    {
        kappa
        {
            type    table;
            values
            (
                (200  0)
                (300  50)
                (400  100)
                (500  150)
            );
        }
    }
}
"""
        t0_bcs = (
            "    leftWall   { type fixedValue; value uniform 400; }\n"
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n"
        )
        t_f_bcs = (
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n"
        )
        u_f_bcs = (
            "    rightWall  { type noSlip; }\n"
            "    sides      { type symmetry; }\n"
        )
        p_f_bcs = (
            "    rightWall  { type fixedFluxPressure; value uniform 101325; }\n"
            "    sides      { type symmetry; }\n"
        )
        write_region0_common(
            case_dir, block_mesh, solid_props, t0_bcs,
            "fluid monolithicFluid; region0 monolithicEnergy;",
            end_time=25, dt=1, write_int=25, n_non_ortho=2,
        )
        write_fluid_region_files(
            case_dir, "fluid", "fluid_to_solid",
            t_f_bcs, u_f_bcs, p_f_bcs, mu=MU_HIGH,
        )
        return

    if kind == "temp_dep_qoft_cv":
        # Lumped 0.02x0.01x0.01 solid block (V_s = 2e-6 m3) heated by PTC heater
        # Q(T) = 20 - 0.2*(T - 300) [W], rho = 2000, Cv(T) = 500 + 2*(T - 300).
        # Tiny fluid cell on right insulated by Rc = 1e6 so solid evolves as an
        # exact 0D ODE: rho*V_s*Cv(T)*dT/dt = Q(T)!
        block_mesh = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0    0    0) (0.02 0    0) (0.03 0    0)
    (0    0.01 0) (0.02 0.01 0) (0.03 0.01 0)
    (0    0    0.01) (0.02 0    0.01) (0.03 0    0.01)
    (0    0.01 0.01) (0.02 0.01 0.01) (0.03 0.01 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9)  heater (2 1 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid  (2 1 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall   { type wall; faces ((0 3 9 6)); }
    rightWall  { type wall; faces ((2 8 11 5)); }
    sides
    {
        type symmetry;
        faces
        (
            (0 6 7 1) (1 7 8 2) (3 4 10 9) (4 5 11 10)
            (0 1 4 3) (1 2 5 4) (6 9 10 7) (7 10 11 8)
        );
    }
);
"""
        solid_props = header("dictionary", "solidProperties") + """
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (heater);
includeKineticEnergy    false;
includeBuoyancyWork     false;
default
{
    rho     2000;
    Cv      500;
    kappa   200;
}
zones
{
    heater
    {
        rho     2000;
        kappa   200;
        Cv
        {
            type    table;
            values
            (
                (200  300)
                (300  500)
                (400  700)
                (500  900)
            );
        }
        QofT
        {
            type    table;
            values
            (
                (200  40)
                (300  20)
                (400  0)
                (500  -20)
            );
        }
    }
}
zonePairContactResistance
{
    insulate { zoneA heater; zoneB fluid; Rc 1e6; }
}
"""
        t0_bcs = (
            "    leftWall   { type zeroGradient; }\n"
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n"
        )
        t_f_bcs = (
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n"
        )
        u_f_bcs = (
            "    rightWall  { type noSlip; }\n"
            "    sides      { type symmetry; }\n"
        )
        p_f_bcs = (
            "    rightWall  { type fixedFluxPressure; value uniform 101325; }\n"
            "    sides      { type symmetry; }\n"
        )
        write_region0_common(
            case_dir, block_mesh, solid_props, t0_bcs,
            "fluid monolithicFluid; region0 monolithicEnergy;",
            ddt="Euler", end_time=10, dt=0.05, write_int=20, n_non_ortho=0,
        )
        write_fluid_region_files(
            case_dir, "fluid", "fluid_to_solid",
            t_f_bcs, u_f_bcs, p_f_bcs, ddt="Euler",
        )
        return

    if kind in ("multi_fluid_air_water", "multi_fluid_par2"):
        n_procs = 2 if kind == "multi_fluid_par2" else 1
        # Air [0, 0.04] + Aluminum heater [0.04, 0.06] (Q=2 W) + Water [0.06, 0.10]
        # Cross section A = 0.01 x 0.01 = 1e-4 m2.
        block_mesh = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0    0    0) (0.04 0    0) (0.06 0    0) (0.10 0    0)
    (0    0.01 0) (0.04 0.01 0) (0.06 0.01 0) (0.10 0.01 0)
    (0    0    0.01) (0.04 0    0.01) (0.06 0    0.01) (0.10 0    0.01)
    (0    0.01 0.01) (0.04 0.01 0.01) (0.06 0.01 0.01) (0.10 0.01 0.01)
);
blocks
(
    hex (0 1 5 4 8  9 13 12)  air    (8 2 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13)  heater (4 2 1) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) water  (8 2 1) simpleGrading (1 1 1)
);
boundary
(
    airCold    { type wall; faces ((0 4 12 8)); }
    waterCold  { type wall; faces ((3 11 15 7)); }
    sides
    {
        type symmetry;
        faces
        (
            (0 8 9 1) (1 9 10 2) (2 10 11 3)
            (4 5 13 12) (5 6 14 13) (6 7 15 14)
            (0 1 5 4) (1 2 6 5) (2 3 7 6)
            (8 12 13 9) (9 13 14 10) (10 14 15 11)
        );
    }
);
"""
        solid_props = header("dictionary", "solidProperties") + """
fluidRegions            (air water);
solidZones              (heater);
includeKineticEnergy    false;
includeBuoyancyWork     false;
default
{
    rho     2700;
    Cv      900;
    kappa   200;
}
zones
{
    heater
    {
        kappa   200;
        Q       2.0;
    }
}
"""
        t0_bcs = (
            "    airCold    { type fixedValue; value uniform 300; }\n"
            "    waterCold  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n"
        )
        write_region0_common(
            case_dir, block_mesh, solid_props, t0_bcs,
            "air monolithicFluid; water monolithicFluid; region0 monolithicEnergy;",
            end_time=20, dt=1, write_int=20, n_non_ortho=1,
            n_procs=n_procs,
            decomp_method="simple" if n_procs > 1 else "scotch",
        )
        if n_procs > 1:
            # Split along y (1x2x1) so both ranks own both air AND water cells
            dp = case_dir / "system" / "decomposeParDict"
            dp.write_text(
                dp.read_text(encoding="ascii")
                + "simpleCoeffs { n (1 2 1); delta 0.001; }\n",
                encoding="ascii",
            )
        write_fluid_region_files(
            case_dir, "air", "air_to_solid",
            "    airCold    { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n",
            "    airCold    { type noSlip; }\n"
            "    sides      { type symmetry; }\n",
            "    airCold    { type fixedFluxPressure; value uniform 101325; }\n"
            "    sides      { type symmetry; }\n",
            mu=MU_AIR, cp=CP_AIR, pr=PR_AIR, n_procs=n_procs,
        )
        write_fluid_region_files(
            case_dir, "water", "water_to_solid",
            "    waterCold  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n",
            "    waterCold  { type noSlip; }\n"
            "    sides      { type symmetry; }\n",
            "    waterCold  { type fixedFluxPressure; value uniform 101325; }\n"
            "    sides      { type symmetry; }\n",
            mu=MU_WATER, cp=CP_WATER, pr=PR_WATER, rho_const=RHO_WATER,
            n_procs=n_procs,
        )
        return

    if kind == "mpi_cellweights_4p":
        # 90% solid (36x16x1 = 576 cells) + 10% fluid (4x16x1 = 64 cells)
        block_mesh = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0    0    0) (0.09 0    0) (0.10 0    0)
    (0    0.04 0) (0.09 0.04 0) (0.10 0.04 0)
    (0    0    0.01) (0.09 0    0.01) (0.10 0    0.01)
    (0    0.04 0.01) (0.09 0.04 0.01) (0.10 0.04 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9)  block (36 16 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid (4  16 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall   { type wall; faces ((0 3 9 6)); }
    rightWall  { type wall; faces ((2 8 11 5)); }
    sides
    {
        type symmetry;
        faces
        (
            (0 6 7 1) (1 7 8 2) (3 4 10 9) (4 5 11 10)
            (0 1 4 3) (1 2 5 4) (6 9 10 7) (7 10 11 8)
        );
    }
);
"""
        solid_props = header("dictionary", "solidProperties") + """
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (block);
includeKineticEnergy    false;
includeBuoyancyWork     false;
default
{
    rho     2700;
    Cv      900;
    kappa   100;
}
zones
{
    block
    {
        kappa   100;
        Q       10.0;
    }
}
"""
        t0_bcs = (
            "    leftWall   { type zeroGradient; }\n"
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n"
        )
        write_region0_common(
            case_dir, block_mesh, solid_props, t0_bcs,
            "fluid monolithicFluid; region0 monolithicEnergy;",
            end_time=20, dt=1, write_int=20, n_non_ortho=1,
            n_procs=4, weight_field="cellWeights", decomp_method="scotch",
        )
        write_fluid_region_files(
            case_dir, "fluid", "fluid_to_solid",
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n",
            "    rightWall  { type noSlip; }\n"
            "    sides      { type symmetry; }\n",
            "    rightWall  { type fixedFluxPressure; value uniform 101325; }\n"
            "    sides      { type symmetry; }\n",
            mu=MU_HIGH, n_procs=4,
        )
        return

    if kind == "contact_facezones_auto":
        # chip [0, 0.02] + sink [0.02, 0.05] + fluid [0.05, 0.06], y in [0, 0.04]
        block_mesh = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0    0    0) (0.02 0    0) (0.05 0    0) (0.06 0    0)
    (0    0.04 0) (0.02 0.04 0) (0.05 0.04 0) (0.06 0.04 0)
    (0    0    0.01) (0.02 0    0.01) (0.05 0    0.01) (0.06 0    0.01)
    (0    0.04 0.01) (0.02 0.04 0.01) (0.05 0.04 0.01) (0.06 0.04 0.01)
);
blocks
(
    hex (0 1 5 4 8  9 13 12)  chip  (4 8 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13)  sink  (6 8 1) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) fluid (2 8 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall   { type wall; faces ((0 4 12 8)); }
    rightWall  { type wall; faces ((3 11 15 7)); }
    sides
    {
        type symmetry;
        faces
        (
            (0 8 9 1) (1 9 10 2) (2 10 11 3)
            (4 5 13 12) (5 6 14 13) (6 7 15 14)
            (0 1 5 4) (1 2 6 5) (2 3 7 6)
            (8 12 13 9) (9 13 14 10) (10 14 15 11)
        );
    }
);
"""
        solid_props = header("dictionary", "solidProperties") + """
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (chip sink);
includeKineticEnergy    false;
includeBuoyancyWork     false;
default
{
    rho     2700;
    Cv      900;
    kappa   100;
}
zones
{
    chip { kappa 100; Q 5.0; }
    sink { kappa 100; }
}
contactFaceZones
{
    timPad
    {
        zonePair (chip sink);
        box (0.019 0.010 -0.001) (0.021 0.030 0.011);
    }
    upperInsulator
    {
        plane
        {
            basePoint (0.02 0 0);
            normal    (1 0 0);
            tol       1e-5;
        }
        box (0.019 0.030 -0.001) (0.021 0.041 0.011);
    }
}
contactResistance
{
    timPad          0.005;
    upperInsulator  0.10;
}
"""
        t0_bcs = (
            "    leftWall   { type zeroGradient; }\n"
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n"
        )
        write_region0_common(
            case_dir, block_mesh, solid_props, t0_bcs,
            "fluid monolithicFluid; region0 monolithicEnergy;",
            end_time=20, dt=1, write_int=20, n_non_ortho=1,
        )
        write_fluid_region_files(
            case_dir, "fluid", "fluid_to_solid",
            "    rightWall  { type fixedValue; value uniform 300; }\n"
            "    sides      { type symmetry; }\n",
            "    rightWall  { type noSlip; }\n"
            "    sides      { type symmetry; }\n",
            "    rightWall  { type fixedFluxPressure; value uniform 101325; }\n"
            "    sides      { type symmetry; }\n",
            mu=MU_HIGH,
        )
        return

    raise ValueError(f"Unknown case kind: {kind}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <kind> <caseDir>", file=sys.stderr)
        sys.exit(2)
    make_case(Path(sys.argv[2]), sys.argv[1])
