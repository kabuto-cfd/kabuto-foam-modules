#!/usr/bin/env python3
"""Generate transient monolithic CHT verification cases with Function1 Q(t).

Cases:
  - pulse_Euler        : square-wave Q(t) heating + cooling (Euler)
  - pulse_backward     : square-wave Q(t) heating + cooling (2nd-order backward)
  - pulse_par2_restart : 2-core MPI parallel + restart at t = 200 s -> 400 s
  - contact_effusivity : sudden solid-fluid contact (exact effusivity Tw)
"""
import shutil
import sys
from pathlib import Path

RHO_S = 2700.0
CV_S = 900.0
K_S = 200.0
H_EXT = 50.0
TA = 300.0
MU = 1.8e-5
CP = 1005.0
PR = 0.71
Q_PULSE = 0.5  # W on 0.01 x 0.01 x 0.01 m^3 solid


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

    is_eff = kind == "contact_effusivity"
    is_par = kind == "pulse_par2_restart"
    ddt_scheme = "backward" if kind == "pulse_backward" else "Euler"

    if is_eff:
        # Semi-infinite contact: sqrt(4*alpha_s*t) = 0.0126 m << L = 0.05 m,
        # while fluid wave sqrt(4*alpha_f*t) = 0.004 m spans > 6 cells (dx=0.625 mm)
        nx_s, nx_f = 80, 80
        x_mid, x_end = 0.05, 0.10
        nyz = 1
        end_time = 4.0
        dt = 0.02
        write_int = 200
        mu_f = 1.0 * PR / 1000.0  # kf = mu*Cp/Pr = 1.0 W/mK
        rho_f, cp_f = 1000.0, 1000.0  # rho*Cp = 1e6 J/m3K
        ks, rhos, cvs = 10.0, 1000.0, 1000.0  # ks=10, rho*Cv=1e6 -> e_s=sqrt(10)*e_f
        q_block = ""
        left_bc = "leftWall        { type zeroGradient; }"
        right_bc = "rightWall       { type zeroGradient; }"
        right_fluid_bc = "rightWall       { type zeroGradient; }"
        init_T = (
            "nonuniform List<scalar>\n160\n(\n"
            + "400\n" * 80
            + "300\n" * 80
            + ")"
        )
        init_fluid_T = "uniform 300"
    else:
        nx_s, nx_f = 5, 5
        x_mid, x_end = 0.01, 0.02
        nyz = 2 if is_par else 1
        end_time = 200 if is_par else 400
        dt = 2.0
        write_int = 100
        mu_f, rho_f, cp_f = MU, 1.18, CP
        ks, rhos, cvs = K_S, RHO_S, CV_S
        q_block = f"""
        Q
        {{
            type    table;
            values
            (
                (0      {Q_PULSE:g})
                (200    {Q_PULSE:g})
                (200.01 0)
                (400    0)
            );
        }}
"""
        left_bc = f"""leftWall
    {{
        type            externalTemperature;
        h               uniform {H_EXT:g};
        Ta              uniform {TA:g};
        value           uniform {TA:g};
    }}"""
        right_bc = f"rightWall       {{ type fixedValue; value uniform {TA:g}; }}"
        right_fluid_bc = right_bc
        init_T = f"uniform {TA:g}"
        init_fluid_T = f"uniform {TA:g}"

    files = {
        "system/blockMeshDict": header("dictionary", "blockMeshDict") + f"""
scale 1;
vertices
(
    (0.00      0.00 0.00)
    ({x_mid:g} 0.00 0.00)
    ({x_end:g} 0.00 0.00)
    (0.00      0.01 0.00)
    ({x_mid:g} 0.01 0.00)
    ({x_end:g} 0.01 0.00)
    (0.00      0.00 0.01)
    ({x_mid:g} 0.00 0.01)
    ({x_end:g} 0.00 0.01)
    (0.00      0.01 0.01)
    ({x_mid:g} 0.01 0.01)
    ({x_end:g} 0.01 0.01)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) solid ({nx_s} {nyz} {nyz}) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) fluid ({nx_f} {nyz} {nyz}) simpleGrading (1 1 1)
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
""",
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
endTime         {end_time:g};
deltaT          {dt:g};
writeControl    timeStep;
writeInterval   {write_int};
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
        writeControl    timeStep;
        writeInterval   1;
    }}
}}
""",
        "system/fvSchemes": header("dictionary", "fvSchemes") + f"""
ddtSchemes       {{ default {ddt_scheme}; }}
gradSchemes      {{ default Gauss linear; }}
divSchemes       {{ default none; div(phiCp,T) bounded Gauss upwind; }}
laplacianSchemes {{ default Gauss linear uncorrected; laplacian(kappaFace,T) Gauss linear uncorrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes    {{ default uncorrected; }}
""",
        "system/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    "T.*"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-12;
        relTol          0;
    }
}
PIMPLE { nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { "T.*" 1.0; } }
""",
        "system/fluid/fvSchemes": header("dictionary", "fvSchemes") + f"""
ddtSchemes       {{ default {ddt_scheme}; }}
gradSchemes      {{ default Gauss linear; }}
divSchemes
{{
    default         none;
    div(phi,U)      bounded Gauss upwind;
    div(phi,K)      Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear corrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes    {{ default corrected; }}
""",
        "system/fluid/fvSolution": header("dictionary", "fvSolution") + """
solvers
{
    "rho.*" { solver diagonal; }
    "p.*"   { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; }
    "U.*"   { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol 0; }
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
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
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
    rho     {rhos:g};
    Cv      {cvs:g};
    kappa   {ks:g};
}}
zones
{{
    solid
    {{
        rho     {rhos:g};
        Cv      {cvs:g};
        kappa   {ks:g};
{q_block}    }}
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
    equationOfState {{ rho {rho_f:g}; }}
    thermodynamics  {{ Cp {cp_f:g}; Hf 0; }}
    transport       {{ mu {mu_f:g}; Pr {PR:g}; }}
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
internalField   {init_T};
boundaryField
{{
    {left_bc}
    {right_bc}
    sides           {{ type symmetry; }}
}}
""",
        "0/fluid/T": header("volScalarField", "T") + f"""
dimensions      [0 0 0 1 0 0 0];
internalField   {init_fluid_T};
boundaryField
{{
    {right_fluid_bc}
    fluid_to_solid  {{ type fixedValue; value uniform {TA:g}; }}
    sides           {{ type symmetry; }}
}}
""",
        "0/fluid/U": header("volVectorField", "U") + """
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    rightWall       { type noSlip; }
    fluid_to_solid  { type noSlip; }
    sides           { type symmetry; }
}
""",
        "0/fluid/p": header("volScalarField", "p") + """
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 101325;
boundaryField
{
    rightWall       { type zeroGradient; }
    fluid_to_solid  { type zeroGradient; }
    sides           { type symmetry; }
}
""",
    }

    if is_eff:
        files["system/setFieldsDict"] = header("dictionary", "setFieldsDict") + """
defaultFieldValues
(
    volScalarFieldValue T 300
);
regions
(
    zoneToCell
    {
        zone        solid;
        fieldValues
        (
            volScalarFieldValue T 400
        );
    }
);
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
