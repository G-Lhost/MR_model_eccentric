# MR_model_eccentric_EMRIs

Codes and data for the **merger–ringdown (MR) trajectories and waveforms of eccentric
extreme-mass-ratio inspirals (EMRIs)** around a Schwarzschild black hole.

The model starts when the small body crosses the separatrix. After the crossing, the
motion is described by two geodesics that share the energy and angular momentum of the
unstable circular orbit at the double root `r_s` of the radial potential:

- the **homoclinic orbit** ("final approach", `r_s < r_p ≤ r_a`), which tends to the
  circular orbit at `r_s` as `t → ±∞`;
- the **critical plunge** (`2 < r_p < r_s`), which leaves `r_s` at `t → -∞` and reaches
  the horizon at `t → +∞`.

The Regge–Wheeler–Zerilli (RWZ) perturbations sourced by a point particle on these
geodesics are computed in the **frequency domain** and stored as tables of Fourier modes
`C_lm(ω)`. These tables are then inverse-Fourier transformed and combined into a composite
merger–ringdown waveform `ψ = ψ_FA + ψ_PL − ψ_⋆`.

## Repository layout

```
.
├── computations/            # Production of the Fourier-mode tables (HPC)
│   ├── homoclinic_orbit/    #   Mathematica: C(ω) on the homoclinic orbit ("In" and "Up")
│   ├── critical_plunge/     #   Mathematica: C(ω) on the critical plunge ("In")
│   ├── scalar_homoclinic/   #   Mathematica: scalar-field version of the homoclinic computation
│   ├── Ain_data/            #   Tabulated inverse Wronskian 1/(2iω A_in) + AinData paclet
│   └── RWZAlpha/            #   Julia port of the Mathematica pipeline (no license needed)
├── analysis/                # Time-domain waveforms, composite MR model, figures
│   ├── *.wl, *.wls, *.nb    #   Mathematica packages, scripts and notebooks
│   ├── Freq_data_homoclinic/        # C_lm(ω) tables, homoclinic orbit, l = 2..8
│   ├── Freq_data_critical/          # C_lm(ω) tables, critical plunge, l = 2..8
│   ├── Freq_data_SCALAR_homoclinic/ # scalar-field tables
│   ├── Fluxes/              #   GW energy/momentum flux tables (output of Fluxes.wls)
│   ├── Guglielmo-Maartens_data/     # External reference trajectories/waveforms (a = 0)
│   ├── Oliver_data/         #   External homoclinic flux data used for validation
│   └── Documentation/       #   Data_packages_overview.{tex,pdf}
└── LICENSE
```

## Conventions

- Units `G = c = M = 1`; horizon at `r = 2`; tortoise coordinate `x = r + 2 log(r/2 − 1)`.
- Orbits are labelled by the separatrix eccentricity `e`:
  `r_s = (6 + 2e)/(1 + e)`, `r_a = (6 + 2e)/(1 − e)`, `Ω_s = r_s^{-3/2}`.
- Fourier convention `e^{-iωt}`, `ψ(t) = (1/2π) ∫ F(ω) e^{-iωt} dω`.
- `"In"` is the field at infinity, `"Up"` the field at the horizon.
- Only `m > 0` is tabulated; negative `m` follow from `Ψ_{l,-m} = (-1)^l conj(Ψ_{lm})`.

## 1. Computing the Fourier modes (`computations/`)

### Mathematica (`wolframscript`)

The scripts compute `C(ω)` on a grid of frequencies for all `m` of a given `l`, and
export a CSV with columns `e, l, m, omega, ReC, ImC`. They need
`HSCSolverHomogeneousRWZ.wl` (homogeneous RWZ solvers), `AinData.wl` and the
`OneOver2iwAinData<l>.csv` tables in the same folder.

```bash
# critical plunge: l, {eccentricities}, ω_cutoff, Δω, precision
wolframscript ComputeCritical.wls 4 "{2/10}" 4 1/2000 30

# homoclinic orbit: l, {eccentricities}, ω_cutoff, Δω, order-of-magnitude exponent, precision
wolframscript ComputeChomoclinicIn.wls <l> "{e1,e2,...}" <wcut> <dw> <oom> <prec>
```

Slurm submission scripts (`submit*.sh`, `run_all.sh`) are provided for the CECI clusters.
The `Ain_data/Generate_Ain_data/` folder regenerates the inverse-Wronskian tables.

### Julia (`computations/RWZAlpha/`)

`RWZAlpha.jl` is an open-source Julia port of the Mathematica pipeline. It implements the
homoclinic orbit (`In` and `Up`) and the critical plunge (`In`), with an adaptive
precision ladder (`Float64` → `Double64` → `BigFloat`) to handle deep cancellations far
from resonance. Requires Julia ≥ 1.10.

```bash
cd computations/RWZAlpha
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl

# l, eccentricities, ω_cutoff, Δω, output dir, number of local workers
julia --project=. scripts/compute_homoclinic_in.jl 2 0.1,0.25 3.0 0.0005 results/ 4
```

See [`computations/RWZAlpha/README.md`](computations/RWZAlpha/README.md) for the
single-mode/single-point scripts, Slurm usage, validation against Mathematica and known
limitations.

## 2. Waveforms and analysis (`analysis/`)

| File | Role |
|------|------|
| `Geodesics.wl` | Closed forms of `t_p(r_p)`, `φ_p(r_p)`, `r_p(t)` and RWZ source coefficients on both geodesics |
| `HSCSolverHomogeneousRWZ.wl` | Homogeneous "In"/"Up" solutions of the Regge–Wheeler and Zerilli equations |
| `DataReader3.wl` | Reads the mode tables, removes the pole at `ω = mΩ_s`, inverse DFT, strain |
| `EccentricMergerRingdownV2.wl` | Composite trajectory (Mino time) and composite MR waveform |
| `Fluxes.wls` | Computes the GW flux tables stored in `Fluxes/` |
| `Mismatch2.wl` | Planck-taper windows, inner products, overlaps and mismatches |
| `PubPlots.wl` | Publication-quality plotting helpers |
| `PsiISCO_reference.wl` | Reference ISCO-plunge waveform data |

Notebooks (`*.nb`) use these packages for visualisation (`MergerRingdown_visualizerV2`,
`Flux_visualiser`, `Data_reader_AllV4`), validation (`validation_code_v2`,
`Fluxes_all_trajV2`) and comparisons with external results (`Comparison_with_ISCO_v2`,
`Comparison_with_Guglielmo_Maarten*`).

Typical session, with `analysis/` as working directory:

```mathematica
SetDirectory[NotebookDirectory[]];
Get["Geodesics`"];
Get["DataReader3`"];                  (* also loads HSCSolverHomogeneousRWZ.wl and AinData` *)
Get["EccentricMergerRingdownV2.wl"];
Get["Mismatch2`"]; Get["PubPlots`"];
```

`DataReader3.wl`, `Mismatch2.wl` and `EccentricMergerRingdownV2.wl` have a context name
different from their file name: load them with `Get` on the file name.

**AinData paclet.** `DataReader3.wl` loads `AinData``, whose CSV tables are read from
`/Applications/Wolfram.app/Contents/AddOns/Packages/AinData/Kernel`. Install the paclet
from `computations/Ain_data/Copy_of_paclet_AinData/` (see its README) before running
headless scripts such as `Fluxes.wls`.

A full description of every package (functions, options, returned Associations and
examples) is given in
[`analysis/Documentation/Data_packages_overview.pdf`](analysis/Documentation/Data_packages_overview.pdf).

## Requirements

- Wolfram Mathematica / `wolframscript` (Mathematica pipeline and analysis);
- Julia ≥ 1.10 (optional, for `RWZAlpha`);
- a Slurm cluster is recommended for production runs of the mode tables.

## Author and license

Guillaume Lhost (UMONS). Released under the [MIT License](LICENSE).
