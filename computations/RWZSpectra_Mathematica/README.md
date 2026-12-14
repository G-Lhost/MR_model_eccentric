# RWZSpectra_Mathematica

Computes the Fourier amplitudes α_lm(ω) and the spectra

    C_lm(ω) = i α_lm(ω) / (ω − m Ω⋆)

of the Regge–Wheeler–Zerilli master functions sourced by a particle on the **homoclinic orbit**
(`"homoclinic"`, radiation `"In"` at infinity or `"Up"` at the horizon) or on the **critical plunge**
(`"plunge"`, `"In"`) of eccentricity e, with r⋆ = (6+2e)/(1+e), Ω⋆ = r⋆^(−3/2) and G = c = M = 1.
Definitions as in Paper II (α: Eq. (57); frequency band: Eq. (84)).

## Requirements

- Mathematica or the Wolfram Engine (`wolframscript`).
- `HSCSolverHomogeneousRWZ.wl`, from https://github.com/gabriel-andres-piovano/HSCSolverHomogeneousRWZ,
  copied into `Packages/`.
- Recommended: the inverse-Wronskian tables `OneOver2iwAinData<l>.csv` in `Data/InverseWronskian/`
  (l = 2 is included; l = 2, …, 8 are in `InverseWronskian.zip` on https://zenodo.org/records/25118261):

  ```bash
  unzip -n InverseWronskian.zip -d Data -x '__MACOSX/*'
  ```

  Another folder can be set with `$InverseWronskianDirectory = "/path"`. Without a table, 1/W is
  computed at each frequency (same values, about one second more per frequency).

## Usage

```wolfram
Get["/path/to/RWZSpectra_Mathematica/RWZSpectra.wl"];

RWZAlpha["homoclinic", "In", 2, 2, 1/10, 1/4]           (* α(ω) *)
RWZAlphaResonant["homoclinic", "In", 2, 2, 1/10]        (* α(mΩ⋆), closed form *)
RWZFrequencyThresholds["plunge", "In", 2, 2, 1/10]      (* band {ω−, ω+} *)
RWZSpectrum["plunge", "In", 2, 2, 1/10]                 (* {{ω, C(ω)}, ...} for one mode *)
RWZSpectraRun["homoclinic", "In", 2, {1/10, 1/4}, "OutputDirectory" -> "results", "Parallel" -> True]
```

Give e and ω as exact numbers (`1/10`, not `0.1`). From a terminal:

```bash
wolframscript -file RWZSpectra.wls orbit=homoclinic radiation=In l=2 "e={1/10,1/4}" out=results parallel=True
```

(other arguments: `m`, `wcut`, `dw`, `precision`, `exponent`, `timeout`, `chunk`, `kernels`, `tables`).

Main options, whose defaults are the settings of the spectra of Papers I and II:

| Option | Default |
|---|---|
| `"DeltaOmega"` | 1/2000 |
| `"OmegaCut"` (grid covers \|ω\| ≤ OmegaCut) | 3 (homoclinic), 4 (plunge) |
| `"OrderOfMagnitudeExponent"` (N of Eq. (84)) | 21 (homoclinic), 12 (plunge) |
| `"WorkingPrecision"` | 30 (use 40 at e = 7/10) |
| `"Parallel"`, `"Kernels"` | `False`, `Automatic` |
| `"Timeout"` (s per integration) | 300 |

## Output

`RWZSpectraRun` writes one file per eccentricity, `Modes<In|Up><l>e0<Round[10^5 e]><Homo|Critical>.csv`
(e.g. `ModesIn2e010000Homo.csv`), with columns `"e","l","m","omega","ReC","ImC"` for m = l, …, 1: the
format of the Zenodo files, read by `DataReader.wl`. The run is checkpointed and resumes where it stopped.

## Examples and tests

```bash
cd Examples
wolframscript -file Spectra22.wls e=1/10                 # (2,2) spectra of both orbits, Paper II settings
wolframscript -file AlphaAtOmega.wls orbit=plunge e=1/10 "omega={1/4,1/2}"
cd ..
wolframscript -file Tests/RunTests.wls                   # comparison with the spectra of Paper II
```

`Spectra22.wls` takes about one hour on 8 subkernels; with `reference=/path/to/analysis` it compares
the result with the Zenodo spectra.

## Files

| File | Content |
|---|---|
| `RWZSpectra.wl`, `RWZSpectra.wls` | API and command-line interface |
| `Packages/HomoclinicAlpha.wl`, `Packages/CriticalPlungeAlpha.wl` | α for each orbit |
| `Packages/InverseWronskian.wl` | 1/W from the tables or from the homogeneous solutions |
| `Packages/SpectrumIO.wl` | reading and writing of the spectrum files |
| `notebook_run_C.nb` | example of `RWZSpectraRun` from a notebook |
