# MR_model_eccentric_EMRIs

Codes for the **merger–ringdown (MR) waveforms of eccentric extreme-mass-ratio inspirals
(EMRIs)** around a Schwarzschild black hole, accompanying

- **Paper I**: L. Barack, G. Compère, G. Lhost, O. Long and G. A. Piovano, *Transition to plunge
  in eccentric mass-asymmetric binary coalescence: I. Composite model from self-force theory*
  (2026), [arXiv:2612.15082](https://arxiv.org/abs/2612.15082);
- **Paper II**: G. Lhost, A. Campoleoni, G. Compère, G. A. Piovano and C. Whittall, *Transition
  to plunge in eccentric mass-asymmetric binary coalescence: II. Implementation of
  Regge–Wheeler–Zerilli waveforms* (2026).

After the separatrix crossing, the motion of the small body is described by two geodesics
asymptotic to the unstable circular orbit of radius `r⋆`:

- the **homoclinic orbit**, which leaves `r⋆`, reaches its apoapsis and returns to `r⋆`;
- the **critical plunge**, which leaves `r⋆` and falls into the black hole.

The Regge–Wheeler–Zerilli (RWZ) perturbations sourced by a point particle on these geodesics are
computed in the **frequency domain** (spectra `C_lm(ω)`), transformed back to the time domain,
and combined into the composite merger–ringdown waveform of Papers I and II.

The **data** (spectra, fluxes and inverse-Wronskian tables) are not stored in this repository.
They are available on Zenodo: **https://zenodo.org/records/25118261**.

## Repository layout

```
.
├── computations/
│   ├── RWZSpectra_Mathematica/   # Wolfram Language API that computes the spectra C_lm(ω)
│   │   ├── RWZSpectra.wl         #   API: RWZAlpha, RWZSpectrum, RWZSpectraRun, ...
│   │   ├── RWZSpectra.wls        #   command-line interface
│   │   ├── Packages/             #   HomoclinicAlpha, CriticalPlungeAlpha, InverseWronskian, SpectrumIO
│   │   ├── Data/InverseWronskian/#   tables 1/(2iω A^inc_l) (l = 2 included)
│   │   ├── Examples/             #   Spectra22.wls, AlphaAtOmega.wls
│   │   ├── Tests/                #   RunTests.wls
│   │   └── notebook_run_C.nb     #   runs RWZSpectraRun from a notebook
│   └── RWZSpectra_Julia/         # Julia port of the spectrum computation (no licence needed)
└── analysis/                     # time-domain waveforms, composite MR model, fluxes, figures
    ├── Geodesics.wl, DataReader.wl, InverseWronskian.wl, EccentricMergerRingdown.wl,
    │   Mismatch.wl, PubPlots.wl, PsiISCO_reference.wl, Fluxes.wls
    └── *.nb                      #   notebooks (figures and validations of Papers I and II)
```

## Installation

You need Wolfram Mathematica (or the Wolfram Engine with `wolframscript`). Julia ≥ 1.10 is only
needed for `RWZSpectra_Julia`.

### 1. Clone the repository

```bash
git clone https://github.com/G-Lhost/MR_model_eccentric_EMRIs.git
cd MR_model_eccentric_EMRIs
```

### 2. Install the package `HSCSolverHomogeneousRWZ.wl`

The homogeneous Regge–Wheeler and Zerilli solutions are computed by the package
`HSCSolverHomogeneousRWZ.wl`. It is not included here. Download the latest version from
**https://github.com/gabriel-andres-piovano/HSCSolverHomogeneousRWZ** and copy the file
`HSCSolverHomogeneousRWZ.wl` into **both** folders below:

| Copy to | Used by |
|---|---|
| `computations/RWZSpectra_Mathematica/Packages/` | `RWZSpectra.wl` (spectra) |
| `analysis/` | `DataReader.wl` and `InverseWronskian.wl` (waveforms) |

```bash
git clone https://github.com/gabriel-andres-piovano/HSCSolverHomogeneousRWZ.git ../HSCSolverHomogeneousRWZ
cp ../HSCSolverHomogeneousRWZ/HSCSolverHomogeneousRWZ.wl computations/RWZSpectra_Mathematica/Packages/
cp ../HSCSolverHomogeneousRWZ/HSCSolverHomogeneousRWZ.wl analysis/
```

### 3. Download the data from Zenodo

Download the archives you need from https://zenodo.org/records/25118261. For each orbit, the
per-`l` archives (`Freq_data_<orbit>_l<l>.zip`) and the `all_modes` archive hold the same files;
download one or the other.

| Archive | Content | Unzip into | Resulting folder |
|---|---|---|---|
| `Freq_data_homoclinic_all_modes.zip` (or `_l<l>.zip`) | spectra, homoclinic orbit, In and Up, l = 2,…,8 | `analysis/` | `analysis/Freq_data_homoclinic/mode<l>/` |
| `Freq_data_critical_all_modes.zip` (or `_l<l>.zip`) | spectra, critical plunge, In, l = 2,…,6 | `analysis/` | `analysis/Freq_data_critical/mode<l>/` |
| `data_fluxes.zip` | energy and angular-momentum fluxes, homoclinic orbit | `analysis/` | `analysis/Fluxes/` |
| `InverseWronskian.zip` | tables `OneOver2iwAinData<l>.csv`, l = 2,…,8 | `analysis/` **and** `computations/RWZSpectra_Mathematica/Data/` | `analysis/InverseWronskian/` and `computations/RWZSpectra_Mathematica/Data/InverseWronskian/` |

From the root of the repository, with the archives in `~/Downloads`:

```bash
unzip ~/Downloads/Freq_data_homoclinic_all_modes.zip -d analysis -x '__MACOSX/*'
unzip ~/Downloads/Freq_data_critical_all_modes.zip   -d analysis -x '__MACOSX/*'
unzip ~/Downloads/data_fluxes.zip                    -d analysis -x '__MACOSX/*'
unzip -n ~/Downloads/InverseWronskian.zip -d analysis -x '__MACOSX/*'
unzip -n ~/Downloads/InverseWronskian.zip -d computations/RWZSpectra_Mathematica/Data -x '__MACOSX/*'
```

(`-n` keeps the files already present, such as the table for l = 2 and the README of
`Data/InverseWronskian/`.)

Where the codes look for these files:

- `DataReader.wl` reads `Freq_data_homoclinic/` and `Freq_data_critical/` in its own folder
  (`analysis/`). Another folder can be set with `SetDataDirectory[dir]`.
- `EccentricMergerRingdown.wl` reads the flux tables in `analysis/Fluxes/`.
- `analysis/InverseWronskian.wl` reads the tables in `analysis/InverseWronskian/`, and
  `RWZSpectra.wl` in `computations/RWZSpectra_Mathematica/Data/InverseWronskian/`. To keep a
  single copy elsewhere, set `$InverseWronskianDirectory = "/path/to/InverseWronskian"` after
  loading `DataReader.wl` or `RWZSpectra.wl`, or pass `tables=/path/to/InverseWronskian` to the
  scripts of `RWZSpectra_Mathematica`.
- Without a table for some `l`, `1/W_l(ω)` is computed at each frequency from the homogeneous
  solutions: the result is the same (to about 24 significant digits), but each frequency takes
  about one second longer.
- `RWZSpectra_Julia` reads the tables in `computations/RWZSpectra_Julia/data/` (l = 2 included);
  copy the other `OneOver2iwAinData<l>.csv` there to use other values of `l`.

After these steps, `analysis/` contains:

```
analysis/
├── HSCSolverHomogeneousRWZ.wl
├── Freq_data_homoclinic/mode2/ … mode8/
├── Freq_data_critical/mode2/ … mode6/
├── Fluxes/
├── InverseWronskian/
└── *.wl, *.wls, *.nb
```

### 4. Optional: MaTeX

`PubPlots.wl` typesets the figure labels with [MaTeX](https://github.com/szhorvat/MaTeX) (which
needs a LaTeX installation) when it is installed, and falls back to plain text otherwise.
`Flux_visualiser.nb` loads MaTeX explicitly.

## Conventions

- Units `G = c = M = 1`, with `M` the black-hole mass; `ε = μ/M` is the mass ratio. Spectra and
  master functions are given per unit `ε`, fluxes per unit `ε²`.
- Both geodesics are labelled by the separatrix eccentricity `e⋆ ∈ (0, 1)`:
  `r⋆ = (6 + 2e⋆)/(1 + e⋆)`, `Ω⋆ = r⋆^(-3/2)`.
- Fourier transform: `g̃(ω) = ∫ g(t) e^{iωt} dt` (Paper II, Sec. II).
- `"In"` is the radiation at infinity (retarded time `u`), `"Up"` the radiation at the horizon
  (advanced time `v`).
- Strain: `h = h₊ − i h×`, with `h_lm = ε (√D_l / 2) (Ψ^e_lm ∓ i Ψ^o_lm)`,
  `D_l = (l+2)(l+1)l(l−1)`, minus sign at infinity and plus sign at the horizon (Paper II, Sec. II).
- Only `m > 0` is stored; negative `m` follow from `h_{l,−m} = (−1)^l h*_{lm}`.
- Stored spectra: `C_lm(ω) = i α_lm(ω)/(ω − mΩ⋆)`, with `α_lm` the amplitude of Paper II, Sec. IV.
  The files have columns `"e","l","m","omega","ReC","ImC"` and are named
  `Modes<In|Up><l>e0<Round[10^5 e⋆]><Homo|Critical>.csv`.

## 1. Computing the spectra (`computations/`)

### Wolfram Language (`RWZSpectra_Mathematica/`)

```wolfram
Get["/path/to/computations/RWZSpectra_Mathematica/RWZSpectra.wl"];

RWZAlpha["homoclinic", "In", 2, 2, 1/10, 1/4]                (* one amplitude α(ω) *)
RWZSpectrum["plunge", "In", 2, 2, 1/10, "OmegaRange" -> {1/4, 1/2}]
RWZSpectraRun["homoclinic", "In", 2, {1/10, 1/4}, "OutputDirectory" -> "results", "Parallel" -> True]
```

From a terminal:

```bash
cd computations/RWZSpectra_Mathematica
wolframscript -file RWZSpectra.wls orbit=homoclinic radiation=In l=2 "e={1/10,1/4}" out=results parallel=True
wolframscript -file Tests/RunTests.wls
```

Give `e` and `ω` as exact numbers (`1/10`, not `0.1`). The defaults reproduce the settings of the
spectra of Papers I and II (`Δω = 1/2000`, `N = 21` for the homoclinic orbit and `N = 12` for the
critical plunge); at `e⋆ = 7/10`, use `"WorkingPrecision" -> 40`. All functions, options, output
files, examples and tests are described in
[`computations/RWZSpectra_Mathematica/README.md`](computations/RWZSpectra_Mathematica/README.md).

### Julia (`RWZSpectra_Julia/`)

A Julia port of the same computation (homoclinic orbit In and Up, critical plunge In), for runs
without a Mathematica licence:

```bash
cd computations/RWZSpectra_Julia
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
julia --project=. scripts/compute_homoclinic_in.jl 2 0.1,0.25 3.0 0.0005 results/ 4
```

See [`computations/RWZSpectra_Julia/README.md`](computations/RWZSpectra_Julia/README.md).

## 2. Waveforms and analysis (`analysis/`)

| File | Role |
|---|---|
| `Geodesics.wl` | closed forms of `t_p(r_p)`, `φ_p(r_p)`, `r_p(t)` and RWZ source terms on both geodesics |
| `DataReader.wl` | reads the spectra, removes the pole at `ω = mΩ⋆` and restores its analytic contribution, inverse Fourier transform; master functions `Ψ_lm` and strain `h_lm` |
| `InverseWronskian.wl` | `1/W_l(ω) = 1/(2iω A^inc_l(ω))` from the tables or from the homogeneous solutions |
| `EccentricMergerRingdown.wl` | composite trajectory and composite merger–ringdown waveform (Papers I and II) |
| `Mismatch.wl` | Planck-taper windows, inner products, overlaps and mismatches |
| `PubPlots.wl` | plotting and figure-export helpers (figures go to `analysis/figures/`) |
| `PsiISCO_reference.wl` | reference waveform of the plunge from the ISCO |
| `Fluxes.wls` | computes the flux tables of `Fluxes/` (`./Fluxes.wls --usage` lists the options) |

| Notebook | Content |
|---|---|
| `Data_reader.nb` | reading the spectra, master functions and strain of single modes |
| `Merger_Ringdown_visualizer.nb` | composite merger–ringdown waveforms |
| `Flux_visualiser.nb`, `Fluxes_contribution_all_modes.nb` | energy and angular-momentum fluxes, contribution of each mode |
| `validation_code.nb` | convergence and mismatch tests of the spectra and waveforms (frequency step, band, regulator) |
| `effect_sigma_RWZ.nb` | effect of the regulator `σ` of the inverse Fourier transform |
| `Comparison_with_ISCO.nb` | limit `e⋆ → 0` and comparison with the plunge from the ISCO |
| `Comparison_with_Guglielmo_Maarten_22.nb`, `Comparison_with_Guglielmo_Maarten_general_lm.nb` | comparison with the waveforms of [arXiv:2507.05870](https://arxiv.org/abs/2507.05870) |

Every notebook sets its own folder as working directory and loads the packages it needs, e.g.

```wolfram
SetDirectory[NotebookDirectory[]];
Get["Geodesics`"]; Get["DataReader`"]; Get["EccentricMergerRingdown`"]; Get["PubPlots`"];
```

The two `Comparison_with_Guglielmo_Maarten` notebooks need the trajectories and waveforms of
[arXiv:2507.05870](https://arxiv.org/abs/2507.05870), which are not distributed here; they are read
from `analysis/Guglielmo-Maartens_data/`.

## Citation

If you use these codes or data, please cite Papers I and II and the Zenodo dataset
(https://zenodo.org/records/25118261).

## Author and licence

Guillaume Lhost (UMONS). Released under the MIT License.

## Use of AI tools

The reorganisation of the codes for this public release was carried out with the help of an AI
coding assistant (Claude, Anthropic). It was used to restructure the packages and notebooks, to
translate and shorten comments, to harmonise the notebook layout, to build the
`RWZSpectra_Mathematica` interface around the existing production scripts, and to write the
documentation. The physics, the methods and the numerical results are those of Papers I and II.
The reorganised codes were checked against the published data (test suite of
`RWZSpectra_Mathematica` and comparisons with the stored spectra and figures), and the author has
reviewed the changes and remains responsible for the content of this repository.
