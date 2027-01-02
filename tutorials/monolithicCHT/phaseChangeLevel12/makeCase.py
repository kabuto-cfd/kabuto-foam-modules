#!/usr/bin/env python3
"""Generate OpenFOAM-14 verification cases for Level 1 & Level 2 phase change:

  - pcm_lumped_melt       : Lumped PCM block heated past melting point with a
                            LARGE timestep dt=2.5s (verifies exact enthalpy
                            conservation + mid-melt restart of alphaL).
  - pcm_stefan_1d         : Classic 1D Neumann Stefan melting front problem
                            comparing X(t) against exact 2*lambda*sqrt(alpha*t).
  - condensation_cold     : Moist air (30C, Tdew~25C) condensing on a 10C Al
                            plate; verifies mDotCond, latent heat warming, and
                            energy conservation.
  - condensation_dry      : Dry air control (Tdew~-7C < 10C); verifies zero
                            condensation (mDotCond == 0).
  - wall_boiling_plate    : Subcooled water-cooled Al plate at 1 MW/m^2 heat
                            flux with Rohsenow nucleate boiling; verifies exact
                            wall superheat Tw vs analytical root and flux balance.
"""
import math
import shutil
import sys
from pathlib import Path

CP_AIR = 1005.0
PR_AIR = 0.71
MU_AIR = 1.8e-5
KF_AIR = MU_AIR * CP_AIR / PR_AIR

# Saturated/subcooled water near 80-100 C
RHO_W = 958.0
CP_W = 4216.0
MU_W = 2.82e-4
KF_W = 0.679
PR_W = MU_W * CP_W / KF_W  # ~1.751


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


def write_fluid(
    case_dir: Path,
    t_bcs: str,
    u_bcs: str,
    p_bcs: str,
    mu: float = MU_AIR,
    cp: float = CP_AIR,
    pr: float = PR_AIR,
    rho: float = 1.2,
    t0: float = 300.0,
    ddt: str = "steadyState",
    yv_bcs: str | None = None,
    yv0: float = 0.015,
) -> None:
    r0 = case_dir / "0" / "fluid"
    rc = case_dir / "constant" / "fluid"
    rs = case_dir / "system" / "fluid"

    write(
        r0 / "T",
        header("volScalarField", "T")
        + "dimensions      [0 0 0 1 0 0 0];\n"
        f"internalField   uniform {t0:g};\n"
        "boundaryField\n{\n"
        + t_bcs
        + f"    fluid_to_solid {{ type fixedValue; value uniform {t0:g}; }}\n"
        "}\n",
    )
    write(
        r0 / "U",
        header("volVectorField", "U")
        + "dimensions      [0 1 -1 0 0 0 0];\n"
        "internalField   uniform (0 0 0);\n"
        "boundaryField\n{\n"
        + u_bcs
        + "    fluid_to_solid { type noSlip; }\n"
        "}\n",
    )
    write(
        r0 / "p",
        header("volScalarField", "p")
        + "dimensions      [1 -1 -2 0 0 0 0];\n"
        "internalField   uniform 101325;\n"
        "boundaryField\n{\n"
        + p_bcs
        + "    fluid_to_solid { type calculated; value uniform 101325; }\n"
        "}\n",
    )
    write(
        r0 / "p_rgh",
        header("volScalarField", "p_rgh")
        + "dimensions      [1 -1 -2 0 0 0 0];\n"
        "internalField   uniform 101325;\n"
        "boundaryField\n{\n"
        + p_bcs
        + "    fluid_to_solid { type fixedFluxPressure; value uniform 101325; }\n"
        "}\n",
    )
    if yv_bcs is not None:
        write(
            r0 / "Yv",
            header("volScalarField", "Yv")
            + "dimensions      [0 0 0 0 0 0 0];\n"
            f"internalField   uniform {yv0:g};\n"
            "boundaryField\n{\n"
            + yv_bcs
            + "    fluid_to_solid { type zeroGradient; }\n"
            "}\n",
        )
    write(
        rc / "physicalProperties",
        header("dictionary", "physicalProperties")
        + "thermoType\n{\n"
        "    type            heRhoThermo;\n"
        "    mixture         pureMixture;\n"
        "    transport       const;\n"
        "    thermo          hConst;\n"
        "    equationOfState rhoConst;\n"
        "    specie          specie;\n"
        "    energy          sensibleEnthalpy;\n"
        "}\n"
        "mixture\n{\n"
        "    specie          { molWeight 28.96; }\n"
        f"    equationOfState {{ rho {rho:.9g}; }}\n"
        f"    thermodynamics  {{ Cp {cp:.9g}; Hf 0; }}\n"
        f"    transport       {{ mu {mu:.9g}; Pr {pr:.9g}; }}\n"
        "}\n",
    )
    write(rc / "momentumTransport", header("dictionary", "momentumTransport") + "simulationType laminar;\n")
    write(rc / "thermophysicalTransport", header("dictionary", "thermophysicalTransport") + "laminar { model Fourier; }\n")
    write(rc / "g", header("uniformDimensionedVectorField", "g") + "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")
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
        "    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-9; relTol 0.01; }\n"
        "    p_rghFinal { $p_rgh; relTol 0; }\n"
        "    \"(U|h|Yv)\" { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; }\n"
        "    \"(U|h|Yv)Final\" { $U; relTol 0; }\n"
        "}\n"
        "SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 101325; }\n"
        "PIMPLE { nOuterCorrectors 1; nCorrectors 1; nNonOrthogonalCorrectors 0; "
        "pRefCell 0; pRefValue 101325; }\n"
        "relaxationFactors { fields { p_rgh 0.3; } equations { U 0.7; Yv 1; } }\n",
    )


def write_region0(
    case_dir: Path,
    block_mesh: str,
    solid_props: str,
    t0_bcs: str,
    t0: float,
    ddt: str,
    end_time: float,
    dt: float,
    write_int: int,
    n_non_ortho: int = 1,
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
        "    T { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }\n"
        "    TFinal { $T; relTol 0; }\n"
        "}\n"
        f"SIMPLE {{ nOuterCorrectors 1; nNonOrthogonalCorrectors {n_non_ortho}; }}\n"
        f"PIMPLE {{ nOuterCorrectors 1; nNonOrthogonalCorrectors {n_non_ortho}; }}\n"
        "relaxationFactors { equations { T 1; } }\n",
    )
    write(
        case_dir / "system" / "controlDict",
        header("dictionary", "controlDict")
        + "application     foamMultiRun;\n"
        "regionSolvers   { fluid monolithicFluid; region0 monolithicEnergy; }\n"
        "startFrom       latestTime;\n"
        "startTime       0;\n"
        "stopAt          endTime;\n"
        f"endTime         {end_time:g};\n"
        f"deltaT          {dt:g};\n"
        "writeControl    timeStep;\n"
        f"writeInterval   {write_int};\n"
        "purgeWrite      0;\n"
        "writeFormat     ascii;\n"
        "writePrecision  10;\n"
        "writeCompression off;\n"
        "timeFormat      general;\n"
        "timePrecision   6;\n"
        "runTimeModifiable false;\n"
        "libs (\"libmonolithicFluidSolver.so\" \"libmonolithicEnergySolver.so\");\n",
    )


def make_case(case_dir: Path, kind: str) -> None:
    if case_dir.exists():
        shutil.rmtree(case_dir)

    if kind == "pcm_lumped_melt":
        # PCM block [0, 0.02] x [0, 0.01] x [0, 0.01], V = 2e-6 m3, rho=850,
        # Cv=2000, L=2e5, Ts=315, Tl=319, Q=10 W, insulated from fluid by Rc=1e6.
        # Large dt=2.5s (step jump 7.35 K > 4 K mushy width!) tests exact
        # Voller-Swaminathan enthalpy conservation and restart at t=20s.
        bm = header("dictionary", "blockMeshDict") + """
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
    hex (0 1 4 3 6 7 10 9)  pcm   (2 1 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid (2 1 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall  { type wall; faces ((0 3 9 6)); }
    rightWall { type wall; faces ((2 8 11 5)); }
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
        sp = header("dictionary", "solidProperties") + """
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (pcm);
includeKineticEnergy    false;
includeBuoyancyWork     false;
default { rho 850; Cv 2000; kappa 50; }
zones
{
    pcm
    {
        rho         850;
        Cv          2000;
        kappa       50;
        Q           10.0;
        phaseChange
        {
            L           200000;
            Tsolidus    315;
            Tliquidus   319;
            relax       0.6;
            maxIter     30;
            tol         1e-7;
        }
    }
}
zonePairContactResistance
{
    insulate { zoneA pcm; zoneB fluid; Rc 1e6; }
}
"""
        write_region0(
            case_dir, bm, sp,
            "    leftWall  { type zeroGradient; }\n"
            "    rightWall { type fixedValue; value uniform 305; }\n"
            "    sides     { type symmetry; }\n",
            t0=305.0, ddt="Euler", end_time=20, dt=2.5, write_int=4, n_non_ortho=0,
        )
        write_fluid(
            case_dir,
            "    rightWall { type fixedValue; value uniform 305; }\n    sides { type symmetry; }\n",
            "    rightWall { type noSlip; }\n    sides { type symmetry; }\n",
            "    rightWall { type fixedFluxPressure; value uniform 101325; }\n    sides { type symmetry; }\n",
            t0=305.0, ddt="Euler",
        )
        return

    if kind == "pcm_stefan_1d":
        # 1D Stefan melting: PCM [0, 0.05] (50 cells), T0=315 K, leftWall=335 K
        # rho=850, Cv=2000, kappa=0.5, L=2e5, Ts=314.8, Tl=315.2
        # Tiny insulated fluid on right [0.05, 0.052]
        bm = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0    0    0) (0.05 0    0) (0.052 0    0)
    (0    0.01 0) (0.05 0.01 0) (0.052 0.01 0)
    (0    0    0.01) (0.05 0    0.01) (0.052 0    0.01)
    (0    0.01 0.01) (0.05 0.01 0.01) (0.052 0.01 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9)  pcm   (50 1 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid (2  1 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall  { type wall; faces ((0 3 9 6)); }
    rightWall { type wall; faces ((2 8 11 5)); }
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
        sp = header("dictionary", "solidProperties") + """
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (pcm);
includeKineticEnergy    false;
includeBuoyancyWork     false;
default { rho 850; Cv 2000; kappa 0.5; }
zones
{
    pcm
    {
        rho         850;
        Cv          2000;
        kappa       0.5;
        phaseChange
        {
            L           200000;
            Tsolidus    314.8;
            Tliquidus   315.2;
            relax       0.5;
            maxIter     25;
            tol         1e-6;
        }
    }
}
zonePairContactResistance
{
    insulate { zoneA pcm; zoneB fluid; Rc 1e6; }
}
"""
        write_region0(
            case_dir, bm, sp,
            "    leftWall  { type fixedValue; value uniform 335; }\n"
            "    rightWall { type fixedValue; value uniform 315; }\n"
            "    sides     { type symmetry; }\n",
            t0=314.7, ddt="Euler", end_time=1000, dt=5.0, write_int=200, n_non_ortho=0,
        )
        write_fluid(
            case_dir,
            "    rightWall { type fixedValue; value uniform 315; }\n    sides { type symmetry; }\n",
            "    rightWall { type noSlip; }\n    sides { type symmetry; }\n",
            "    rightWall { type fixedFluxPressure; value uniform 101325; }\n    sides { type symmetry; }\n",
            t0=314.7, ddt="Euler",
        )
        return

    if kind in ("condensation_cold", "condensation_dry"):
        is_dry = kind == "condensation_dry"
        yv_warm = 0.002 if is_dry else 0.020
        # Moist air [0, 0.02] (10 cells) touching cold Al plate [0.02, 0.03] (4 cells)
        # Left wall: warm moist air T=303.15 K (30 C), Yv=0.020 (Tdew=24.9 C) or 0.002 (dry)
        # Right wall: cooled via externalTemperature or fixedValue T=283.15 K (10 C)
        # Put moderate-k solid (k=0.5 W/mK) so latent heat visibly raises Tw!
        bm = header("dictionary", "blockMeshDict") + """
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
    hex (0 1 4 3 6 7 10 9)  fluid (10 1 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) plate (4  1 1) simpleGrading (1 1 1)
);
boundary
(
    warmAir  { type wall; faces ((0 3 9 6)); }
    coldWall { type wall; faces ((2 8 11 5)); }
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
        sp = header("dictionary", "solidProperties") + f"""
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (plate);
includeKineticEnergy    false;
includeBuoyancyWork     false;
default {{ rho 2000; Cv 1000; kappa 0.5; }}
zones
{{
    plate {{ kappa 0.5; }}
}}
condensation
{{
    fluidRegion fluid;
    YvInlet     {yv_warm:g};
    Sc          0.6;
    Sct         0.7;
    hfg         2.45e6;
    relax       0.5;
}}
"""
        write_region0(
            case_dir, bm, sp,
            "    warmAir   { type fixedValue; value uniform 303.15; }\n"
            "    coldWall  { type fixedValue; value uniform 283.15; }\n"
            "    sides     { type symmetry; }\n",
            t0=293.15, ddt="steadyState", end_time=40, dt=1, write_int=40, n_non_ortho=0,
        )
        write_fluid(
            case_dir,
            "    warmAir { type fixedValue; value uniform 303.15; }\n    sides { type symmetry; }\n",
            "    warmAir { type noSlip; }\n    sides { type symmetry; }\n",
            "    warmAir { type fixedFluxPressure; value uniform 101325; }\n    sides { type symmetry; }\n",
            t0=293.15, ddt="steadyState",
            yv_bcs=f"    warmAir {{ type fixedValue; value uniform {yv_warm:g}; }}\n    sides {{ type symmetry; }}\n",
            yv0=yv_warm,
        )
        return

    if kind == "wall_boiling_plate":
        # Heated Al block [0, 0.01] (k=200, Q=32 W over A=1e-4 m2 -> q''=320 kW/m2)
        # cooled by subcooled water thermal boundary layer [0.01, 0.0102]
        # (2 cells, deltaF=5e-5 m, rightWall=293.15 K -> Tf=363.84 K < Tsat=373.15 K).
        # Without boiling Tw=387.41 K (14.3 K superheat); Rohsenow boiling drops
        # Tw to ~381.7 K (~8.5 K superheat) with q_nb ~ 88 kW/m2 (< CHF).
        bm = header("dictionary", "blockMeshDict") + """
scale 1;
vertices
(
    (0    0    0) (0.01 0    0) (0.0102 0    0)
    (0    0.01 0) (0.01 0.01 0) (0.0102 0.01 0)
    (0    0    0.01) (0.01 0    0.01) (0.0102 0    0.01)
    (0    0.01 0.01) (0.01 0.01 0.01) (0.0102 0.01 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9)  heater (4 1 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) water  (2 1 1) simpleGrading (1 1 1)
);
boundary
(
    leftWall  { type wall; faces ((0 3 9 6)); }
    rightWall { type wall; faces ((2 8 11 5)); }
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
        sp = header("dictionary", "solidProperties") + """
fluidRegion             fluid;
interfacePatch          fluid_to_solid;
solidZones              (heater);
includeKineticEnergy    false;
includeBuoyancyWork     false;
default { rho 2700; Cv 900; kappa 200; }
zones
{
    heater
    {
        kappa   200;
        Q       32.0;
    }
}
wallBoiling
{
    fluidRegion fluid;
    Tsat        373.15;
    hfg         2.257e6;
    rhoV        0.598;
    sigma       0.0589;
    Csf         0.013;
    n           1.0;
    g           9.81;
    suppression 1.0;
    qCHF        2.0e6;
    relax       0.35;
}
"""
        write_region0(
            case_dir, bm, sp,
            "    leftWall  { type zeroGradient; }\n"
            "    rightWall { type fixedValue; value uniform 293.15; }\n"
            "    sides     { type symmetry; }\n",
            t0=360.0, ddt="steadyState", end_time=60, dt=1, write_int=60, n_non_ortho=0,
        )
        write_fluid(
            case_dir,
            "    rightWall { type fixedValue; value uniform 293.15; }\n    sides { type symmetry; }\n",
            "    rightWall { type noSlip; }\n    sides { type symmetry; }\n",
            "    rightWall { type fixedFluxPressure; value uniform 101325; }\n    sides { type symmetry; }\n",
            mu=MU_W, cp=CP_W, pr=PR_W, rho=RHO_W, t0=360.0, ddt="steadyState",
        )
        return

    raise ValueError(f"Unknown case kind: {kind}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <kind> <caseDir>", file=sys.stderr)
        sys.exit(2)
    make_case(Path(sys.argv[2]), sys.argv[1])
