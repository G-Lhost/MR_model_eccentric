# MR_model_eccentric

Codes for the **merger–ringdown waveforms of eccentric mass-asymmetric binaries** (a small body of
mass μ around a Schwarzschild black hole of mass M ≫ μ), accompanying

- **Paper I**: L. Barack, G. Compère, G. Lhost, O. Long and G. A. Piovano, *Transition to plunge
  in eccentric mass-asymmetric binary coalescence: I. Composite model from self-force theory*
  (2026), [arXiv:2612.15082](https://arxiv.org/abs/2612.15082);
- **Paper II**: G. Lhost, A. Campoleoni, G. Compère, G. A. Piovano and C. Whittall, *Transition
  to plunge in eccentric mass-asymmetric binary coalescence: II. Implementation of
  Regge–Wheeler–Zerilli waveforms* (2026).

The Regge–Wheeler–Zerilli spectra of a particle on the **homoclinic orbit** and on the **critical
plunge** are computed in the frequency domain, transformed to the time domain and combined into the
composite merger–ringdown waveform. The data are on Zenodo: **https://zenodo.org/records/25118261**.

## Contents

| Folder | Content |
|---|---|
| `computations/RWZSpectra_Mathematica/` | computes the spectra `C_lm(ω)` ([README](computations/RWZSpectra_Mathematica/README.md)) |
| `computations/RWZSpectra_Julia/` | Julia port of the same computation ([README](computations/RWZSpectra_Julia/README.md)) |
| `analysis/` | time-domain waveforms, composite model, fluxes, mismatches; notebooks of the figures and validations of Papers I and II |

## Installation

Requires Wolfram Mathematica (or the Wolfram Engine). From the folder where you want the code:

```bash
git clone https://github.com/G-Lhost/MR_model_eccentric.git
git clone https://github.com/gabriel-andres-piovano/HSCSolverHomogeneousRWZ.git
cd MR_model_eccentric
cp ../HSCSolverHomogeneousRWZ/HSCSolverHomogeneousRWZ.wl computations/RWZSpectra_Mathematica/Packages/
cp ../HSCSolverHomogeneousRWZ/HSCSolverHomogeneousRWZ.wl analysis/
```

The package `HSCSolverHomogeneousRWZ.wl` (homogeneous Regge–Wheeler and Zerilli solutions) is not
included: it comes from https://github.com/gabriel-andres-piovano/HSCSolverHomogeneousRWZ and must
be in both folders above.

Then download the archives from Zenodo and unzip them from the root of the repository:

```bash
unzip Freq_data_homoclinic_all_modes.zip -d analysis
unzip Freq_data_critical_all_modes.zip   -d analysis
unzip data_fluxes.zip                    -d analysis
unzip -n InverseWronskian.zip -d computations/RWZSpectra_Mathematica/Data -x '__MACOSX/*'
```

This gives `analysis/Freq_data_homoclinic/`, `analysis/Freq_data_critical/`, `analysis/Fluxes/`
and `computations/RWZSpectra_Mathematica/Data/InverseWronskian/`, where the Mathematica packages
look for them. The per-`l` archives `Freq_data_<orbit>_l<l>.zip` can replace the `all_modes`
ones. Optional: [MaTeX](https://github.com/szhorvat/MaTeX) for LaTeX labels in the figures.

## Usage

Spectra (exact numbers for `e` and `ω`):

```wolfram
Get["/path/to/MR_model_eccentric/computations/RWZSpectra_Mathematica/RWZSpectra.wl"];
RWZAlpha["homoclinic", "In", 2, 2, 1/10, 1/4]
RWZSpectraRun["homoclinic", "In", 2, {1/10}, "OutputDirectory" -> "results", "Parallel" -> True]
```

Waveforms: open a notebook of `analysis/` (e.g. `Data_reader.nb`, `Merger_Ringdown_visualizer.nb`);
each one loads the packages it needs:

```wolfram
SetDirectory[NotebookDirectory[]];
Get["Geodesics`"]; Get["DataReader`"]; Get["EccentricMergerRingdown`"]; Get["PubPlots`"];
```

The two `Comparison_with_Guglielmo_Maarten` notebooks also need the data of
[arXiv:2507.05870](https://arxiv.org/abs/2507.05870), which are not distributed here.

## Conventions

Units `G = c = M = 1`, mass ratio `ε = μ/M`. The orbits are labelled by the separatrix eccentricity
`e⋆`, with `r⋆ = (6 + 2e⋆)/(1 + e⋆)` and `Ω⋆ = r⋆^(-3/2)`. `"In"` is the radiation at infinity,
`"Up"` at the horizon. The strain is `h = h₊ − i h×`, and the stored spectra are
`C_lm(ω) = i α_lm(ω)/(ω − mΩ⋆)` (Paper II), for `m > 0`.

## Citation and licence

Please cite Papers I and II and the Zenodo dataset (https://zenodo.org/records/25118261).
Guillaume Lhost (UMONS). Released under the [MIT License](LICENSE).

## Use of AI tools

The reorganisation of the codes for this public release was carried out with the help of an AI
coding assistant (Claude, model Opus 5.5). It was used to restructure the packages and notebooks, to translate and shorten comments, to harmonise the notebook layout, and to build the
`RWZSpectra_Mathematica` interface. The physics, the methods and the numerical results are those of Papers I and II. The reorganised codes were checked, and the author has reviewed the changes and remains responsible for the content of this repository.
