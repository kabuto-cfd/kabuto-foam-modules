# kabuto-foam-modules

Add-on modules for [OpenFOAM-14](https://openfoam.org) (OpenFOAM Foundation release) by Kabuto CFD.
Every module builds with `wmake` against an unmodified OpenFOAM-14 and is loaded at run time
through `libs (...)` (a solver module by `solver <name>;`); nothing in OpenFOAM itself is changed.

## Modules

| Module | Library | What it does |
|---|---|---|
| [`realizableR`](src/fvConstraints/realizableR/realizableR.H) | `libkabutoFvConstraints.so` | fvConstraint that keeps a Reynolds-stress field realizable: in cells where the smallest eigenvalue of **R** drops below a floor, the eigenvalues are clipped to that floor and **R** is rebuilt from its unchanged eigenvectors |
| [`stressOmega`](src/momentumTransportModels/RAS/stressOmega/stressOmega.H) | `libkabutoMomentumTransportModels.so` | Wilcox's stress-ω Reynolds-stress model (2006): six stress equations with the LRR-QI pressure-strain model, closed with the ω equation of k-ω (2006); integrates to the wall or runs with wall functions; incompressible and compressible |
| [`nut/epsilon/omegaNonEquilibriumWallFunction`](src/wallFunctions/nutNonEquilibriumWallFunction/nutNonEquilibriumWallFunctionFvPatchScalarField.H) | `libkabutoWallFunctions.so` | Kim & Choudhury's non-equilibrium wall functions: log law sensitised to the pressure gradient along the wall, production and dissipation in the wall cell averaged over a two-layer profile; first cell in the log layer |
| [`nut/epsilon/omegaNonEquilibriumSpaldingWallFunction`](src/wallFunctions/nutNonEquilibriumSpaldingWallFunction/nutNonEquilibriumSpaldingWallFunctionFvPatchScalarField.H) | `libkabutoWallFunctions.so` | y⁺-insensitive version: Spalding's law with the same pressure-gradient correction, production from the Spalding profile under the local total stress; first cell anywhere from y⁺ ≈ 1 to the log layer |
| [`twoLayerEpsilon`](src/wallFunctions/twoLayerEpsilon/twoLayerEpsilon.H) | `libkabutoWallFunctions.so` | fvConstraint: Wolfstein's two-layer ε and ν_t in the viscosity-affected cells (Re_y < 200), which ε models need to be y⁺-insensitive |
| [`sigma`](src/momentumTransportModels/LES/sigma/sigma.H) | `libkabutoMomentumTransportModels.so` | Nicoud et al.'s σ subgrid-scale model (2011): eddy viscosity from the singular values of the velocity gradient; zero in pure shear and, unlike WALE, in solid-body rotation (vortex cores, swirl); y³ at walls without damping; incompressible and compressible |
| [`nutSpaldingLESWallFunction`](src/wallFunctions/nutSpaldingLESWallFunction/nutSpaldingLESWallFunctionFvPatchScalarField.H) | `libkabutoWallFunctions.so` | Wall-stress model for wall-modelled LES: Spalding's law fed with the velocity of a cell layer away from the wall and / or filtered in time, the remedies for the log-layer mismatch (default: wall cell, filtered in time with an automatic time scale) |
| [`wallModelledNut`](src/wallFunctions/wallModelledNut/wallModelledNut.H) | `libkabutoWallFunctions.so` | fvConstraint: optional floor of the eddy viscosity in the wall-modelled layer at the viscosity of Spalding's law (`nutFloor yes` of `nutSpaldingLESWallFunction`) |
| [`wallLayerBlended`](src/interpolationSchemes/wallLayerBlended/wallLayerBlended.H) | `libkabutoInterpolationSchemes.so` | Interpolation scheme: one scheme in the first n cell layers from the walls, another elsewhere, e.g. central differencing next to the walls and LUST in the bulk of a wall-modelled LES on a polyhedral mesh; optional guards return badly non-orthogonal cells and the surroundings of wall edges and corners to the second scheme |
| [`blendingFactorFromZone`](src/functionObjects/blendingFactorFromZone/blendingFactorFromZone.H) | `libkabutoFunctionObjects.so` | Function object: the blending factor of `localBlended` (`<field>BlendingFactor`) made once at the start from a faceZone, 0 on its faces and 1 elsewhere, so that a scheme falls back to its second one (e.g. upwind) only where a mesh generator marked the faces, for example around its worst faces; the same in parallel |
| [`diffusionExchange`](src/solverModules/diffusionExchange/diffusionExchange.H) | `libdiffusionExchangeSolver.so` | Solver module for `foamRun`: diffusion of a scalar with a diffusivity field (cells with D = 0 are closed), a linear exchange with a time-dependent reservoir and, optionally, convection by a frozen flux and a source field; for transport through porous or fibrous media whose cell properties come from a sub-grid model such as a pore network |
| [`monolithicFluid`](src/solverModules/monolithicFluid/monolithicFluid.H) | `libmonolithicFluidSolver.so` | Solver module for `foamMultiRun`: compressible fluid flow (`solvers::fluid` without its own energy solve), paired with `monolithicEnergy` for monolithic conjugate heat transfer |
| [`monolithicEnergy`](src/solverModules/monolithicEnergy/monolithicEnergy.H) | `libmonolithicEnergySolver.so` | Solver module for `foamMultiRun`: solves fluid + solid temperature `T` in one linear system on `region0` with exact series interface conductance, harmonic solid conductivity, masked interface non-orthogonality, MPI parallel interface coupling, and standard `externalTemperature` / `wallHeatFlux` support; eliminates high-conductivity metal slow convergence |
| [`prepMonolithicCHT`](applications/utilities/prepMonolithicCHT/prepMonolithicCHT.C) | `prepMonolithicCHT` (utility) | Extracts the fluid sub-mesh `constant/fluid/polyMesh` + addressing from a single full CHT mesh (`region0`) and generates same-rank `cellDecomposition` (`-decomposeMap`) for MPI runs |

### realizableR

OpenFOAM's `ReynoldsStress::boundNormalStress` bounds the normal stresses from below but
leaves the shear stresses free. On meshes with thin prism layers this can let **R** lose
positive definiteness (shear components grow while the normal ones sit at `kMin`) until an
LRR or SSG run diverges. The limiter acts right after **R** is solved for (the models call
`fvConstraints.constrain(R)` there):

```
floor = max(minEigenvalue, relativeMinEigenvalue * tr(R)/3)
R     = sum_i max(lambda_i, floor) e_i e_i^T      (only where min(lambda) < floor)
```

In an unsteady LRR run of a cyclone with layered walls it touched about 0.1 % of the cells per
time step and let the run go on past the point where it had diverged without it.

`system/fvConstraints`:

```
realizableR
{
    type        realizableR;
    libs        ("libkabutoFvConstraints.so");

    field       R;                    // optional, default R
    minEigenvalue          1e-6;      // optional [m^2/s^2], default 1e-6
    relativeMinEigenvalue  1e-3;      // optional, default 1e-3
}
```

The log reports, every time it acts, how many cells were clipped:
`realizableR realizableR: <n> of <N> cells clipped`.

### stressOmega

The ε-based LRR and SSG of OpenFOAM need wall functions or damping near walls. Wilcox's
stress-ω model carries the length scale in ω instead, so it can be integrated down to the wall
(R = 0 there, ω from `omegaWallFunction`) like k-ω, while keeping the full stress anisotropy
that drives secondary flows in ducts and the effects of swirl and curvature.

```
D(R)/Dt     = P + Π - 2/3 β* ω k I + ∇·((ν + σ* k/ω) ∇R)
Π           = β* C1 ω (2/3 k I - R) - α̂ dev(P) - β̂ dev(D) - γ̂ k dev(S)
D(ω)/Dt     = γ G ω/k - β ω² + σd/ω ∇k·∇ω + ∇·((ν + σ k/ω) ∇ω)
```

with P = −twoSymm(R·∇U), D = −twoSymm(R·∇Uᵀ), G = tr(P)/2, β = β0 fβ (vortex stretching),
and the 2006 coefficients (C1 = 1.8, C2 = 10/19, γ = 0.52, β0 = 0.0708, β* = 0.09, σ = 0.5,
σ* = 0.6, σdo = 1/8), all settable in `stressOmegaCoeffs`.

`constant/momentumTransport` and `system/controlDict`:

```
RAS { model stressOmega; turbulence on; }

libs ("libkabutoMomentumTransportModels.so");
```

Fields: `0/R`, `0/omega` (k is computed from R), `0/nut`. Divergence schemes for `div(phi,R)`
and `div(phi,omega)`.

Checks (`tutorials/stressOmega/`):

- `channel395`: plane channel integrated to the wall (first cell at y+ ≈ 0.8) at
  Re_b = 13 750. Re_τ = 385.4 against 392 from the DNS of Moser, Kim & Mansour (1999) (k-ω 2006 on
  the same mesh: 388.6); U⁺ follows y⁺ below y⁺ ≈ 5 and the log law (κ = 0.41, B = 5.0) within 1.2 at
  y⁺ = 30–200; the normal stresses come out anisotropic in the right order
  (⟨u'u'⟩ > ⟨w'w'⟩ > ⟨v'v'⟩).
- `ductSecondaryFlow`: OpenFOAM's duct tutorial (wall functions) with the model switched from
  LRR. Run to convergence, both give the corner vortices that eddy-viscosity models miss, with
  the flow along the corner bisector going into the corner: largest secondary velocity 2.95 %
  of the bulk velocity (LRR 2.59 %), 1.2 % into the corner at 5 mm from it (LRR 1.7 %).
  stressOmega needed 14 931 SIMPLE iterations to the tutorial's residual targets, LRR 5 207.

The compressible variant is built and registered but not yet run on a test case.

### sigma

WALE's eddy viscosity vanishes in pure shear and decays as y³ at a wall, but it does not vanish
in solid-body rotation: in a forced vortex (the core of a cyclone or a swirl tube, which
laminarises) it returns a subgrid viscosity proportional to the rotation rate. Smagorinsky's
model has the opposite defect. The σ model of Nicoud et al. (2011) is built from the singular
values σ1 ≥ σ2 ≥ σ3 of the resolved velocity gradient g and vanishes in both:

```
nut     = (Cσ Δ)² Dσ,   Dσ = σ3 (σ1 − σ2)(σ2 − σ3)/σ1²
k       = (nut/(Ck Δ))²,   ε = Ce k^(3/2)/Δ
```

σ1, σ2 come in closed form from the invariants of gᵀg; σ3 = |det g|/(σ1 σ2), which keeps the
zero of Dσ for two-dimensional gradients and its y³ decay exact (its own square root would carry
√ε round-off). Cσ = 1.35 is the value of the reference; implementations that write
nut = C Δ² Dσ with C = 1.68 correspond to Cσ = 1.30.

```
LES { model sigma; delta cubeRootVol; cubeRootVol { deltaCoeff 1; } }   // momentumTransport

libs ("libkabutoMomentumTransportModels.so");                            // controlDict
```

Checks: `Test-sigma` (singular values against the eigenvalues of gᵀg for 2000 random tensors,
Dσ(diag(3, 2, 1)) = 1/9, invariance under rotation, Dσ = 0 for pure shear, rotation about any
axis, isotropic and axisymmetric expansion and two-dimensional gradients, order 2.99 of the
decay at a no-slip wall from a Taylor expansion that satisfies continuity);
`tutorials/sigma/channel395/Allrun [steps]` runs OpenFOAM-14's wall-resolved channel with the
model switched from WALE.

Reference: Nicoud, Baya Toda, Cabrit, Bose & Lee (2011), Phys. Fluids 23, 085106.

### Non-equilibrium wall functions

Two families, each a nut boundary condition and the matching epsilon or omega one (Cmu, κ, E
and `yvStar` are set on the nut condition; `p` / `rho` name the pressure and density fields,
p in Pa is divided by ρ):

| | `…NonEquilibriumWallFunction` | `…NonEquilibriumSpaldingWallFunction` |
|---|---|---|
| velocity law | log law (y* > 11.5), laminar below | Spalding's law, any y⁺ |
| pressure gradient | Ũ = U − ½ (dp/ds) […] (Kim & Choudhury) | the same Ũ |
| G and ε / ω in the wall cell | averages over the cell of the two-layer profile | G = u_τ⁴/ν (τ⁺ − γ) γ with γ = dU⁺/dy⁺ of Spalding's profile and τ⁺ = 1 + p⁺y⁺; ε blended viscous/log (Kader), ω = (ω_vis² + ω_log²)^½ |
| first cell | y⁺ ≳ 30 | y⁺ ≈ 1 … 100+ (ε models with `twoLayerEpsilon`) |

The pressure-gradient correction is limited to 0 ≤ Ũ ≤ 2U, so it fades where the near-wall
velocity vanishes (separation and reattachment lines); unlimited, it fed back on itself there.

```
wall { type nutNonEquilibriumSpaldingWallFunction;  value uniform 0; }        // 0/nut
wall { type omegaNonEquilibriumSpaldingWallFunction; value $internalField; }  // 0/omega
wall { type kqRWallFunction;                          value $internalField; }  // 0/k

libs ("libkabutoWallFunctions.so");                                            // controlDict
```

For an ε model, the y⁺-insensitive family also needs `twoLayerEpsilon` in `system/fvConstraints`
(and `wallDist { method meshWave; }` in `fvSchemes`): a high-Re ε model in the cells between the
wall cell and y⁺ ≈ 30 overpredicts the mixing by itself, which no wall function can correct.
With it the ε equation's initial residual stays near 1e-2 (the near-wall ε is imposed after each
solve); judge convergence from the other fields.

Checks:

- `tutorials/wallFunctions/channelYPlus`: plane channel at Re_τ = 1864 (Dean's correlation),
  first cell centre at y⁺ = 1 … 100. Deviation of Re_τ from 1864 (`./Allrun -all`):

  | model | treatment | y⁺ = 1 | 2 | 5 | 11 | 20 | 40 | 100 |
  |---|---|---|---|---|---|---|---|---|
  | k-ε | OpenFOAM standard | +37.4 % | +36.3 % | +28.7 % | +10.2 % | −3.0 % | −2.9 % | −2.9 % |
  | k-ε | NonEquilibrium | +37.4 % | +36.3 % | +28.7 % | +10.2 % | −1.2 % | −4.5 % | −6.8 % |
  | k-ε | NonEquilibriumSpalding | +37.3 % | +35.9 % | +30.0 % | +7.9 % | +1.5 % | −1.0 % | −1.7 % |
  | k-ε | NonEquilibriumSpalding + twoLayerEpsilon | −2.0 % | −0.9 % | +4.6 % | +4.1 % | +1.9 % | −1.4 % | −1.8 % |
  | k-ω SST | OpenFOAM standard | −3.4 % | −4.6 % | +0.8 % | +11.6 % | −3.1 % | −3.0 % | −2.9 % |
  | k-ω SST | NonEquilibrium | −3.4 % | −4.6 % | +0.8 % | +0.9 % | −2.3 % | −5.0 % | −6.8 % |
  | k-ω SST | NonEquilibriumSpalding | −3.5 % | −4.7 % | +0.1 % | +3.2 % | +2.0 % | −0.1 % | −1.8 % |

  The channel is driven by a body force (meanVelocityForce), so the pressure gradient is zero
  and the table shows the near-wall treatment alone. The two-layer averaging of the
  NonEquilibrium family lowers the friction by up to 7 % on coarse wall cells (y⁺ = 100).
- `tutorials/wallFunctions/pitzDailySteady`: OpenFOAM's backward-facing step (k-ε; first-cell
  y⁺ 0.3 … 27 on the lower wall). Reattachment length: standard 6.76 h, NonEquilibrium 6.72 h,
  NonEquilibriumSpalding 6.95 h, with twoLayerEpsilon 6.91 h. On this mesh the near-wall cells
  sit mostly in the buffer layer, where the NonEquilibrium family falls back to its laminar
  branch, so this shows that the treatments are stable in separated flow rather than which is
  more accurate.
- `Test-wallLaw`: Spalding's law and its inverses, the friction velocity from a sample at
  y⁺ = 0.5 … 3000, and the pressure-gradient correction (no gradient, exact laminar profile,
  continuity at y_v, the limit).

References: Kim & Choudhury (1995), ASME FED 217; the form of the Fluent theory guide.
Spalding (1961), J. Appl. Mech. 28, 455. Kader (1981), Int. J. Heat Mass Transfer 24, 1541.
Popovac & Hanjalić (2007), Flow Turbul. Combust. 78, 177. Wolfshtein (1969), Int. J. Heat
Mass Transfer 12, 301.

### nutSpaldingLESWallFunction

In a wall-modelled LES the first cell sits in the log layer and a wall function supplies the wall
stress. Fed with the instantaneous velocity of the wall cell itself (`nutUSpaldingWallFunction`),
the modelled stress follows the same cell's fluctuations, the resolved turbulence next to the
wall is damped, and the mean velocity of the cells above lies above the log law: the log-layer
mismatch (Kawai & Larsson 2012; Yang, Park & Moin 2017). The wall stress is then too low for the
flow outside. This boundary condition takes the input velocity of Spalding's law elsewhere:

- `sampleLayer n`: from the cell n layers from the wall (1 = the wall cell), found by walking
  from the wall cell through the face whose normal is closest to the wall normal (the cell
  straight above in prism layers); the walk stops early at a processor or domain boundary and
  the start of the run reports on how many faces it did;
- `Tf`: through an exponential time filter, U_f ← (1 − ε) U_f + ε U_s, once per time step; U_f is
  written with the field so that a restart continues it. `Tf auto` (the default) sets the time
  scale per face to 4 times the time the flow takes to cross the wall cell,
  ε = min(Δt max(|U_s|, |U_f|)/(4 |S_f|^½), 1) (`TfCrossings 4`), so no time scale has to be
  chosen; a number sets T_f in seconds, `Tf 0` switches the filter off.

```
uτ: y_s uτ/ν = y⁺(|U_in|/uτ) (Spalding),   ν_t,w = max(uτ²/|∂U/∂n|_w − ν, 0)
```

with y_s the distance of the sample cell centre from the wall and U_in its wall-parallel velocity
relative to the wall (filtered unless `Tf 0`). With `sampleLayer 1` and `Tf 0` it is
`nutUSpaldingWallFunction`. No coefficient is added; κ = 0.41, E = 9.8 as upstream.

```
wall { type nutSpaldingLESWallFunction; value uniform 0; }   // 0/nut: sampleLayer 1, Tf auto

libs ("libkabutoWallFunctions.so");                           // controlDict
```

Optional, off by default: `nutFloor yes` with the `wallModelledNut` fvConstraint raises the
eddy viscosity of the cells in layers 1 … max(`sampleLayer`, 2) to that of Spalding's law
itself, ν (dy⁺/dU⁺ − 1) at the cell's y⁺ with the face's uτ (≈ κ y uτ in the log layer), so that
a subgrid model that fades near walls (WALE, σ: ν_t/ν ≈ 0.1 in the wall cell against ≈ 27 from
the law) carries the wall stress across the wall-modelled layer (the idea of Schumann 1975,
Sullivan et al. 1994, Templeton et al. 2005). It overcounts the stress the resolved eddies carry
there, and did not help in the checks below.

```
nutFloor yes;                                              // 0/nut, the wall entry
wallModelledNut { type wallModelledNut; nut nut; }         // system/fvConstraints
```

Checks. Plane channel at Re_τ ≈ 2000 (Dean) built from OpenFOAM-14's `channel395` (4 × 2 × 2) on
a coarse uniform grid of 40 × 30 × 30 cells (wall-cell centre at y⁺ ≈ 67, Δx⁺ ≈ 200,
Δz⁺ ≈ 133), 16 000 steps (≈ 20 h/u_τ), Re_τ from the driving pressure gradient and the log-layer
mismatch (U₂ − U₁ against the log law, relative to U₂; Yang et al.) from the mean profile over
the second half; all with `Tf auto`:

| wall model | SGS | τ_w / Dean | mismatch |
|---|---|---|---|
| `nutUSpaldingWallFunction` (upstream, no filter) | WALE | 0.935 | +7.7 % |
| `sampleLayer 1` (default) | WALE | 0.959 | +5.6 % |
| `sampleLayer 2` | WALE | 1.026 | +5.2 % |
| `sampleLayer 3` | WALE | 0.965 | +4.3 % |
| `sampleLayer 1; nutFloor yes` | WALE | 0.934 | −3.7 % |
| `sampleLayer 2; nutFloor yes` | WALE | 0.875 | −3.8 % |
| `sampleLayer 3; nutFloor yes` | WALE | 0.844 | −2.5 % |
| `sampleLayer 1` (default) | σ | 0.917 | +7.5 % |
| `sampleLayer 2` | σ | 1.001 | +7.4 % |
| `sampleLayer 2; nutFloor yes` | σ | 0.907 | −3.9 % |

`Tf auto` gives what a hand-set T_f of 4 crossing times gave. Periodic hill at Re_H = 10 595
(9 × 3.035 × 4.5, WALE, 96 × 48 × 48 cells, against the DNS of Krank, Kronbichler & Wall 2018:
separation at x/H = 0.20, reattachment at 4.51):

| wall model | separation | reattachment | U rms vs DNS (10 stations) |
|---|---|---|---|
| `sampleLayer 1` (default) | 0.46 | 3.44 | 0.052 |
| `sampleLayer 2` | 0.51 | 2.86 | 0.110 |
| `sampleLayer 1; nutFloor yes` | 0.51 | 3.36 | 0.098 |
| `sampleLayer 2; nutFloor yes` | 0.61 | 3.05 | 0.118 |

A sample further out helps the attached channel a little but shortens the separation bubble: in
the backflow it reads the outer flow. The floor turns the mismatch negative and lowers the wall
stress in the channel. Hence the defaults: wall-cell input, filtered in time, no floor. The
grid is too coarse for the hill (the bubble is short in every case, also with the upstream wall
function), so its numbers rank the settings, not the model's accuracy. Differences of 1–2 % in
the channel are within the scatter of a run of this length. `tutorials/wallFunctions/channelWMLES/Allrun -full`
reruns the default / WALE case and fails when Re_τ is more than 3 % off (−2.1 % above).

Resolve the boundary layer before moving the sample. In a swirling flow (the gas cyclone of
Hoekstra 2000, D = 0.29 m, inlet 16.1 m/s, σ, default settings) the swirl boundary layer on the
body wall is δ ≈ 10 mm. With wall faces of 3.5 mm and 3 prism layers reaching 6 mm, the mean
velocity at 0.4–0.9 δ lay 11–18 % above the log law (with each run's own uτ). Wall faces of
1.7 mm and 5 prism layers (cells of 1.5–1.7 mm up to 10 mm) brought that to 1–13 % and raised
uτ by 4–6 %, at 1.9 times the cells. What remains is one step between the wall cell and the
next (first layer 1 mm in both meshes), with the wall cell itself on Spalding's law within
0–3 %:

| case | ν_t/ν at the face between cells 1 and 2 | κ y⁺ there | dU⁺/d ln y⁺ across it (log law 2.44) |
|---|---|---|---|
| channel above, WALE / σ | 3 / 6 | 53 | 3.4 / 3.7 |
| cyclone, WALE | 0.2–0.6 | 22–33 | 6.6–8.1 |
| cyclone, σ (both meshes) | 1.6–4.2 | 23–34 | 5.1–7.0 |

The subgrid viscosity next to the wall is a small fraction of the law's in both flows; the
resolved eddies close the gap in the channel, much less so in the cyclone.

References: Kawai & Larsson (2012), Phys. Fluids 24, 015105. Yang, Park & Moin (2017), Phys. Rev.
Fluids 2, 104601. Spalding (1961), J. Appl. Mech. 28, 455. Schumann (1975), J. Comput. Phys. 18,
376. Sullivan, McWilliams & Moeng (1994), Boundary-Layer Meteorol. 71, 247. Templeton, Medic &
Kalitzin (2005), Phys. Fluids 17, 105101. Krank, Kronbichler & Wall (2018), Flow Turbul. Combust.
101, 521. Hoekstra (2000), Gas flow field and collection efficiency of cyclone separators, PhD
thesis, TU Delft.

### wallLayerBlended

A wall-modelled LES on a polyhedral mesh often needs an upwind-biased convection scheme such as
LUST (75 % linear, 25 % linear-upwind) to stay stable. Next to the walls its upwind part damps
the few resolved eddies that carry the wall stress across the first cells, and the mean velocity
jumps between the wall cell and the next: in the channel below, LUST instead of linear raises
dU⁺/d ln y⁺ across the face between cells 1 and 2 from 3.4–3.7 to 6.5–6.8 (log law 2.44) and
lowers the wall stress by about a quarter. This scheme uses one scheme in the wall layers and
another in the bulk:

```
b_f = 1 when both cells of face f are in wall layers 1 … n, else 0
φ_f = b_f φ_f,1 + (1 − b_f) φ_f,2
```

Layer 1 is the cells with a face on a wall patch, layer k + 1 the cells that share a face with
layer k (across processor boundaries too); in prism layers it is the prism layer number. The
factor is computed once and kept in the mesh registry, so the mesh topology must not change.
Optional guards return parts of the wall layers to the second scheme:

- `maxNonOrtho <deg>`: cells whose largest face non-orthogonality exceeds it;
- `featureAngle <deg>`: the cells within n face neighbours of a wall feature edge, an edge
  where two wall faces meet at more than the angle, where two wall patches meet (at any angle,
  also tangentially) or where a wall meets an inlet or outlet.

```
div(phi,U)  Gauss wallLayerBlended 2 linear LUST grad(U);                                  // fvSchemes
div(phi,U)  Gauss wallLayerBlended 2 maxNonOrtho 40 featureAngle 30 linear LUST grad(U);  // with the guards

libs ("libkabutoInterpolationSchemes.so");                                                // controlDict
```

Checks. The channel of `nutSpaldingLESWallFunction` above (Re_τ ≈ 2000, 40 × 30 × 30 cells,
WALE, default wall model, 16 000 steps):

| div(phi,U) | Re_τ / Dean |
|---|---|
| linear | −2.1 % |
| LUST | −14.3 % (τ_w −26 %) |
| `wallLayerBlended 2 linear LUST` | −0.5 % |

Two wall layers are enough: only the face between cells 1 and 2 matters (with σ, the step there is
3.7 with linear everywhere, 3.6 with linear in layers 1–2 and 6.5 with LUST). In the gas cyclone
(D = 0.29 m, polyhedral mesh, σ, wall cells of 1 mm, 3.9 M cells) linear everywhere diverged at
the first step, and so did `CoBlended`, `filteredLinear2V` and a blend by cell quality alone
within 61 steps. The quality blend (linear where a cell's largest face non-orthogonality is below 40°,
LUST above 50°, ramped between) failed not at the bad cells: the fastest-growing cells were good hexes
(non-orthogonality 5–37°, skewness < 0.14) at abrupt size changes (volume ratio 0.02–0.1 at the top of the
prism layers) and in the vortex core, so on such a grid a quality sensor alone cannot keep central differencing
stable in the bulk. Linear in the wall layers of the body, LUST elsewhere, was stable, brought the
step at face 1–2 from 5.1–6.1 to 3.3–3.7, raised u_τ by 4–13 % and moved the mean swirl peak from
2.03 to 1.89–1.94 U_in (measured ≈ 1.8, Hoekstra 2000). On all walls it blew up at the second
step, and with `maxNonOrtho 40` alone within 45–69 steps, there at wall edges (the floor of the
inlet duct meeting the body, the corner between the roof and the vortex finder); with `maxNonOrtho 40 featureAngle 30`
(3 % of the layer cells excluded) it ran 300 steps at the same Courant numbers as LUST (max
30–33), but a production run failed after 2400 steps without warning (Courant number and solver
iterations steady). The largest change of the velocity per time step sat at the tangential
junction of the inlet duct's outer wall with the body (0°, so no feature edge by angle), where it
stayed at 9–10 m/s per step with linear and decayed within 5 steps with LUST; edges between two
wall patches now count as feature edges too. `tutorials/wallLayerBlended/channelWMLES/Allrun -full`
reruns the channel case and fails when Re_τ is more than 3 % off.

### diffusionExchange

A solver module for `foamRun` (`solver diffusionExchange;` in `system/controlDict`, no `libs`
entry: `foamRun` loads `libdiffusionExchangeSolver.so` by that name). It solves

```
ddt(C) + div(phi C) - div(D grad(C)) = kExchange (Cref(t) - C) + source + fvModels
```

for a scalar `C` in a medium whose diffusivity `D` and exchange rate `kExchange` are fields
(`0/D`, `0/kExchange`; without a field file the uniform value of `constant/physicalProperties`
is used). `Cref` is a `Function1` of time, the value of a reservoir the medium exchanges with:
a network of channels or vessels the mesh does not resolve, for instance. The intended use is
transport through porous or fibrous media where each cell gets its properties from a sub-grid
model, such as a pore-network model that gives the effective diffusivity of particles of a
given size and returns zero where they cannot pass.

The convection term is there only when a face flux `0/phi` is found: a flow computed
beforehand and kept frozen (it must be conservative), for example in a vessel the mesh
resolves, with `phi = 0` in the medium around it; `divSchemes` then needs `div(phi,C)`.
`source` [C/s] is a field `0/source` or a uniform value, default 0. With `C` a temperature,
`D = k/(ρc)`, `kExchange = w_b c_b/(ρc)`, `Cref` the arterial temperature and
`source = Q/(ρc)`, the equation is Pennes' bioheat equation for a medium of uniform `ρc`.

Cells with `D = 0` are closed. With the harmonic scheme

```
laplacianSchemes { laplacian(D,C) Gauss harmonic corrected; }
```

a face is closed as soon as one of its two cells is, and a jump of `D` between two cells is
two resistances in series (the linear scheme would let a closed cell leak). For that scheme
the module floors `D` at `Dmin` (default 1e-30 m²/s) and reports the number of closed cells.

`constant/physicalProperties`:

```
Cref
{
    type    table;                 // any Function1 of time
    values  ((0 1) (21600 0.5) (43200 0.25) (86400 0.0625));
}
// D          1e-10;    uniform diffusivity [m^2/s], only without a field 0/D
// kExchange  0;        uniform exchange rate [1/s], only without a field 0/kExchange
// source     0;        uniform source [C/s], only without a field 0/source
// Dmin       1e-30;    floor of the diffusivity [m^2/s]
// field      C;        name of the solved field
```

`tutorials/diffusionExchange/slab/Allrun` checks five exact solutions in a 1-D slab:

| case | exact | computed |
|---|---|---|
| two layers, D = 1e-10 and 1e-11 m²/s, steady: values next to the interface | 0.91000, 0.90000 | 0.91000, 0.90000 (max error 5e-11) |
| right half closed (D = 0), 20000 s: maximum in the closed half | 0 | 4e-16 |
| exchange only, kExchange = 1e-3 1/s, Cref = 1, 1000 s (Δt = 1 s, Euler) | 0.63212 | 0.63194 (−0.03 %) |
| convection against diffusion, frozen flux, Péclet number 5, steady: value at mid length | 0.92205 | 0.92211 (max error 3e-4) |
| source only, 1e-3 1/s, 1000 s | 1 | 1.000000 |

`tutorials/diffusionExchange/tumourNodule/Allrun` is an illustration of the intended use:
nanoparticles supplied from the blood to a tumour nodule (radius 3 mm) in liver tissue over
24 h after one dose. `nodule.py` gives every cell its diffusivity from a pore-network lookup
(`poreNetworkLookup.csv`: relative diffusivity of hard spheres against particle radius / mean
throat radius, zero above the percolation threshold at 1.925) and its exchange rate from the
vessel wall and the distance between capillaries. Interstitial concentration at 24 h, relative
to the plasma concentration at the start (`nodule.py make <dir> <radius in nm>`):

| particle radius | rim of the nodule | core (no vessels) | liver tissue | closed cells |
|---|---|---|---|---|
| 5 nm | 0.115 | 0.198 | 0.071 | 0 |
| 20 nm | 0.157 | 0.088 | 0.081 | 0 |
| 50 nm | 0.112 | 0.00002 | 0.099 | 117 of 32768 |

`Allrun` (50 nm) fails when a region average is more than 3 % off an explicit scheme written
in Python without the module (nodule −0.05 %, rim −0.08 %, tissue +2.0 %), or when a closed
cell leaks. **The tissue is assumed throughout** (throat radii, capillary spacing, wall
permeability), interstitial flow, uptake by cells and clearance are left out, and the lookup
has been compared with diffusion measurements in agarose gel only (Fatin-Rouge, Starchev &
Buffle, *Biophys. J.* 86, 2004), not with tissue: a demonstration of the solver, not a
validated model, and not for any clinical use.

### monolithicFluid & monolithicEnergy (monolithic CHT)

Standard `foamMultiRun` couples fluid and solid regions weakly through `coupledTemperature`
boundary conditions. When a solid has high thermal conductivity (aluminium κ ≈ 200 W/(m K),
copper κ ≈ 400 W/(m K)), the interface resistance ratio κ_s/κ_f ~ 10⁴ causes slow iterative
convergence of the global heat balance.

`monolithicFluid` and `monolithicEnergy` solve fluid flow on the extracted fluid sub-mesh
(`fluid`) and the full fluid + solid temperature field `T` in a single coupled linear system on
the intact full mesh (`region0`), without modifying OpenFOAM-14:

```
ddt(rhoC, T) + div(phiCp, T) - laplacian(kappaFace, T) = qVol + Sfluid + div(nonOrthoFlux) + fvModels
```

- `prepMonolithicCHT` extracts `constant/fluid/polyMesh` + region addressing from `constant/polyMesh`,
  preserving fluid-side `cellZones` (e.g. porous filters, fan actuator zones, MRF zones), generating
  optional `-cellWeights` for load-balanced decomposition, and writing `constant/fluid/cellDecomposition`
  with `-decomposeMap` for same-rank MPI decomposition.
- Solid-fluid internal (and processor-crossing) faces use exact series conductance
  `Gf = 1 / (deltaF/kappaEff_f,w + deltaS/kappa_s + Rc)` encoded in `kappaFace = Gf / nonOrthDeltaCoeffs`;
  solid-solid faces use distance-weighted harmonic conductivity; explicit non-orthogonal flux is masked
  at solid-fluid and high-contrast interfaces.
- Supports orthotropic and arbitrarily rotated anisotropic solid conductivity (`Kappa` / `KappaTensor` +
  `coordinateSystem`), temperature-dependent solid properties (`kappa(T)`, `Cv(T)`, `Q(T)`), contact
  resistance (`faceZone` and `zonePair`), multi-layer thin shells (`shells`), fluid radiation (`fvDOM`,
  `viewFactor`), multi-fluid regions (`fluidRegions`), phase-change Level 1–2 (enthalpy-porosity PCM,
  surface condensation, boiling/evaporation), and steady-state automatic convergence stopping
  (`convergenceControl { enabled; minIter; window; tempTol; balanceTol; writeFinal; }`).
- Recommended `region0` `system/fvSolution`: `PBiCGStab` with `GAMG` preconditioner, `maxIter 200;`, and
  `relaxationFactors { equations { T 1.0; } }` (never use Patankar implicit relaxation < 1 on high-κ
  metals; use optional explicit `fields { T 0.7; }` for strong buoyancy).
- Registers a lightweight `thermophysicalTransportModel` adapter on `region0` so standard
  `externalTemperature` boundary conditions and `wallHeatFlux` function objects work unmodified.

Checks:
- `Test-monolithicCHT`: unit tests for Layer 1 interface math (`monolithicInterfaceMath.H`: harmonic
  conductivity, series conductance, wall temperature & flux continuity with/without contact resistance,
  anisotropy, shell conduction, phase change, and conductivity jump masking).
- `tutorials/monolithicCHT/slab1d/Allrun`: 1-D composite slab (Al 200 and Cu 400 W/(m K) + air)
  against the exact analytical heat flux and interface temperature (err < 0.01 %).
- `tutorials/monolithicCHT/ductBlock/Allrun`: 3-D laminar duct with heated aluminium block (Q = 5 W):
  serial energy balance (< 1 %), 2-processor MPI run cutting across the solid-fluid interface
  (processor-crossing interface faces coupled, < 0.1 % vs serial), and `0 -> 50 -> 150` restart
  consistency (< 0.05 %).
- `tutorials/monolithicCHT/industrialValidation/Allrun`: industrial edge-case suite verifying
  (B7) automatic steady-state convergence stop (`convergenceControl`),
  (B5) high-y⁺ (`y⁺ ≈ 54`) turbulent `kOmegaSST` + `alphatJayatillekeWallFunction` parity against
  standard `foamMultiRun` (`|ΔT| < 0.001 K` with >8× fewer iterations), and
  (B4) Darcy–Forchheimer porous filter + internal fan momentum source coexistence with preserved
  fluid `cellZones`.

## Build

```bash
source /opt/openfoam14/etc/bashrc     # or <your OpenFOAM-14>/etc/bashrc
git clone https://github.com/kabuto-cfd/kabuto-foam-modules.git
cd kabuto-foam-modules
./Allwmake -j
```

The libraries go to `$FOAM_USER_LIBBIN`, which OpenFOAM searches when a case names them in
`libs`. `./Allwclean` removes the build.

## Tests and tutorials

- `Test-realizableR` (built by `Allwmake`) checks the eigenvalue clipping on a few tensors.
- `tutorials/realizableR/ductSecondaryFlow/Allrun [iterations]` copies OpenFOAM-14's
  `ductSecondaryFlow` tutorial (LRR in a square duct), adds the limiter and runs it.
- `tutorials/stressOmega/ductSecondaryFlow/Allrun [iterations]` runs the same duct with
  stressOmega.
- `tutorials/stressOmega/channel395/Allrun` runs the wall-resolved channel and fails when Re_τ
  is more than 3 % off the DNS of Moser, Kim & Mansour (1999).
- `Test-wallLaw` checks the laws of the wall used by the wall functions.
- `Test-sigma` checks the σ model's operator; `tutorials/sigma/channel395/Allrun [steps]` runs
  the wall-resolved channel with σ and fails when it was not selected or gives no subgrid
  viscosity.
- `tutorials/wallFunctions/channelWMLES/Allrun [steps | -full]` runs the wall-modelled LES channel
  with `nutSpaldingLESWallFunction` on 2 processors, each holding one of the walls, and fails
  when the wall function did not sample both walls or write its filtered velocity; `-full` (about 45 min) also fails when Re_τ is more than 3 %
  off Dean's correlation.
- `tutorials/wallLayerBlended/channelWMLES/Allrun [steps | -full]` runs the same channel with
  `wallLayerBlended 2 linear LUST` on 2 processors cut at a third of the height and fails when
  the layer count is wrong (2 layers: 4800 of 36 000 cells; 12 layers, which cross the
  processor boundary: 28 800); `-full` also fails when Re_τ is more than 3 % off Dean's
  correlation.
- `tutorials/wallFunctions/channelYPlus/Allrun [-all]` runs the channel y⁺ sweep and fails when
  a y⁺-insensitive treatment is more than 6 % off; `tutorials/wallFunctions/pitzDailySteady/Allrun
  [std|ne|nes|nes2l]` runs the backward-facing step and fails when it does not reattach between
  5 and 9 step heights.
- `tutorials/diffusionExchange/slab/Allrun` runs the `diffusionExchange` solver module on five
  1-D cases and fails when a result is off its exact solution;
  `tutorials/diffusionExchange/tumourNodule/Allrun` runs the illustrative nodule case and fails
  when it is more than 3 % off an independent explicit scheme or a closed cell leaks.
- `Test-monolithicCHT` checks the point-wise monolithic CHT interface math;
  `tutorials/monolithicCHT/slab1d/Allrun` checks 1-D Al/Cu + air slabs against exact solutions;
  `tutorials/monolithicCHT/ductBlock/Allrun` checks 3-D duct CHT in serial, 2-rank MPI across the
  solid-fluid interface, and restart.

GitHub Actions builds every module against the openfoam.org OpenFOAM-14 package on
Ubuntu 24.04 and runs all of these for every change.

## Licence

GNU General Public License v3 or later (`COPYING`), as OpenFOAM itself.
Copyright (C) 2026 Kabuto CFD.

## Trademarks

This offering is not approved or endorsed by OpenCFD Limited, producer and distributor of the
OpenFOAM software via www.openfoam.com, and owner of the OPENFOAM® and OpenCFD® trade marks,
nor by the OpenFOAM Foundation.
