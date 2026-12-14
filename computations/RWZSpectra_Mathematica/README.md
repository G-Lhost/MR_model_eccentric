# RWZSpectra — frequency-domain spectra of separatrix geodesics (Wolfram Language)

RWZSpectra computes the Fourier amplitudes α_lm(ω) and the spectra

    C_lm(ω) = i α_lm(ω) / (ω − m Ω⋆)

of the Regge-Wheeler (odd l+m) and Zerilli (even l+m) master functions sourced by a point particle
on a separatrix geodesic of the Schwarzschild spacetime. There are two orbits:

| orbit          | description                                                    | radiation        |
|----------------|----------------------------------------------------------------|------------------|
| `"homoclinic"` | homoclinic orbit: whirls at r⋆, goes out to apastron, comes back | `"In"`, `"Up"` |
| `"plunge"`     | critical plunge: leaves r⋆ and falls into the black hole       | `"In"`           |

`"In"` gives the radiation at infinity, `"Up"` the radiation at the horizon. An orbit is fixed by
its eccentricity e: the unstable circular orbit sits at r⋆ = (6+2e)/(1+e), with frequency
Ω⋆ = r⋆^(−3/2), and e = 0 is the plunge from the ISCO. Units are G = c = M = 1.

The method and the notation are those of

* Paper I: L. Barack, G. Compère, G. Lhost, O. Long, G. A. Piovano, *Transition to plunge in eccentric
  mass-asymmetric binary coalescence: I. Composite model from self-force theory*;
* Paper II: G. Lhost, A. Campoleoni, G. Compère, G. A. Piovano, C. Whittall, *Transition to plunge in
  eccentric mass-asymmetric binary coalescence: II. Implementation of Regge-Wheeler-Zerilli waveforms*.

α is defined in Eq. (57) of Paper II, the Wronskian W = 2iωA^inc in Eq. (30), and the frequency
band in Eq. (84). The spectra are the input of the waveform package `DataReader.wl` (analysis folder),
which builds Ψ_lm(u) by inverse Fourier transform.

## Requirements

* Mathematica / Wolfram Engine (`wolframscript` for the command line).
* Optionally, the tables of the inverse Wronskian 1/(2iωA^inc_l(ω)), one file `OneOver2iwAinData<l>.csv` per l
  (about 13 MB each, ω ∈ [−6, 6] with step 1/2000; l = 2, ..., 8 are distributed with the spectra in
  `InverseWronskian.zip`). Put them in `Main/Data/InverseWronskian/`, or set

  ```wolfram
  $InverseWronskianDirectory = "/path/to/the/tables";
  ```

  Without a table, 1/W is computed at each frequency from the homogeneous Regge-Wheeler solutions,
  W = (1 − 2/r)(R_In R_Up′ − R_Up R_In′) at r = 3. This adds about one second per frequency. At the tabulated frequencies the values agree
  with the tables to about 24 significant digits; between them, the interpolated table is accurate to about 10⁻¹¹.

## Quick start

```wolfram
Get["/path/to/Main/RWZSpectra.wl"];

(* one amplitude, homoclinic orbit e = 1/10, mode (2,2), radiation at infinity *)
RWZAlpha["homoclinic", "In", 2, 2, 1/10, 1/4]

(* closed-form amplitude at the resonant frequency m Ω⋆ *)
RWZAlphaResonant["homoclinic", "In", 2, 2, 1/10]

(* frequencies beyond which |α| < |α(mΩ⋆)|/10^N *)
RWZFrequencyThresholds["plunge", "In", 2, 2, 1/10]

(* spectrum of one mode: list of {ω, C(ω)} *)
spec = RWZSpectrum["plunge", "In", 2, 2, 1/10, "OmegaRange" -> {1/4, 1/2}];

(* every mode m = l, ..., 1 for several eccentricities, written to disk *)
RWZSpectraRun["homoclinic", "In", 2, {1/10, 1/4}, "OutputDirectory" -> "results", "Parallel" -> True]
```

Give e and ω as exact numbers (`1/10`, not `0.1`): the amplitudes are computed at the working
precision, which machine numbers cannot provide.

From a terminal:

```bash
wolframscript -file RWZSpectra.wls orbit=homoclinic radiation=In l=2 "e={1/10,1/4}" out=results parallel=True
wolframscript -file RWZSpectra.wls orbit=plunge radiation=In l=3 m=2 "e={1/2}" out=results
```

The arguments are `orbit`, `radiation`, `l`, `e` (a list), and optionally `m`, `wcut`, `dw`, `precision`,
`exponent`, `timeout`, `chunk`, `out`, `parallel`, `kernels` and `tables` (folder of the inverse-Wronskian
tables).

## Options

| option                       | default                                | meaning                                                         |
|------------------------------|----------------------------------------|-----------------------------------------------------------------|
| `"OmegaCut"`                 | 3 (homoclinic), 4 (plunge)             | the grid covers \|ω\| ≤ OmegaCut                                 |
| `"DeltaOmega"`               | 1/2000                                 | grid step                                                       |
| `"WorkingPrecision"`         | 30                                     | starting precision p; raised by 10 digits when an integral fails or \|α\| < 10^(10−p) |
| `"OrderOfMagnitudeExponent"` | 21 (homoclinic), 12 (plunge)           | N of Eq. (84): the band stops where \|α\| < \|α(mΩ⋆)\|/10^N       |
| `"Thresholds"`               | `Automatic`                            | `{ω−, ω+}` to skip the threshold search                         |
| `"OmegaRange"`               | `All`                                  | `{ωmin, ωmax}`: keep only part of the band (`RWZSpectrum`)      |
| `"Parallel"`, `"Kernels"`    | `False`, `Automatic`                   | distribute the frequencies over subkernels                      |
| `"ChunkSize"`                | 100                                    | frequencies per checkpoint                                      |
| `"KernelRestartEvery"`       | 10 (homoclinic In), 3 (Up), 5 (plunge) | restart the subkernels every n chunks to release memory         |
| `"Timeout"`                  | 300                                    | seconds allowed per numerical integration (and per evaluation in the band search of the plunge) |
| `"OutputFile"`               | `None`                                 | base name of a CSV file for `RWZSpectrum`                       |
| `"OutputDirectory"`          | current directory                      | folder of the files of `RWZSpectraRun`                          |
| `"Verbose"`                  | `True`                                 | print the progress                                              |

The defaults are the settings of the spectra used in Papers I and II, except the time limit (60 s in the
production runs).

**Precision at e = 7/10.** With 30 digits, |α| of the homoclinic orbit at e = 7/10 stops decreasing at about
10^−19 for |ω| ≳ 1.3, above the threshold of Eq. (84): no threshold is found, the whole grid is computed and
the message `RWZSpectra::noband` is issued. Use `"WorkingPrecision" -> 40` there; the stored spectra of
l = 2 at e = 7/10 were computed with 40 digits.

## Output files

`RWZSpectraRun` writes one file per eccentricity, named
`Modes<In|Up><l>e0<Round[10^5 e]><Homo|Critical>.csv` (e.g. `ModesIn2e010000Homo.csv`), with columns

    "e","l","m","omega","ReC","ImC"

for m = l, ..., 1 and ω in increasing order. ω is exact; Re C and Im C keep their full precision
(`ReadSpectrumCSV` reads them back). These are the files read by `DataReader.wl`.
The run is checkpointed: after each chunk of frequencies, the rows are appended to
`<file>_tempmode_m<m>.csv` and a flag is written, so an interrupted run started again with the same
arguments resumes where it stopped. Temporary files are removed when the file of the eccentricity is
complete.

## How α is computed

* `HomoclinicAlpha.wl`: the two branches of the orbit (outgoing s_r = +1, ingoing s_r = −1) are
  integrated from r⋆ to apastron r_ap; Levin rule on [r⋆, r_mid], double-exponential rule on [r_mid, r_ap],
  with r_mid = min(r⋆+1/10, r_ap) as in Paper II (r_mid = r⋆+1/10 for every e > 0.0083).
  The homogeneous solutions are not rescaled. The Up amplitude uses the Up solution, with precision
  raised up to 80 digits (60 for In).
* `CriticalPlungeAlpha.wl`: the orbit reaches the horizon, so the rescaled solution and sources of
  Eqs. (77)-(82) of Paper II are used; the integral from r⋆ to r = 2 is split into sub-intervals
  (Levin rule away from the horizon, double-exponential rule near it). Precision is raised up to 40 digits.
* The band [ω−, ω+] is found by a linear scan (homoclinic) or by bracketing and bisection (plunge);
  outside it, C = 0.
* `HSCSolverHomogeneousRWZ.wl` integrates the homogeneous Regge-Wheeler and Zerilli equations in
  hyperboloidal coordinates; `InverseWronskian.wl` gives 1/W from the tables, or from the homogeneous
  solutions when a table is missing.

The packages use the same definitions as the scripts `ComputeChomoclinicIn.wls`,
`ComputeChomoclinicUp.wls` (folder `homoclinic_orbit/3_ComputeC_homoclinic/scripts/main`) and
`ComputeCritical.wls` (folder `critical_plunge/3_ComputeC_critical_plunge/scripts/main`), which produced
the spectra of Papers I and II.

## Example: the (2,2) spectra

`Examples/Spectra22.wls` computes the (2,2) spectra of the homoclinic orbit at infinity and at the horizon
and of the critical plunge at infinity, by default with the settings of Paper II (step 1/2000, N = 21 for
the homoclinic orbit and N = 12 for the plunge). It writes one file per case in the output folder
(m = 2 rows only):

```bash
cd Examples
wolframscript -file Spectra22.wls e=1/10
```

writes `output/ModesIn2e010000Homo.csv`, `output/ModesUp2e010000Homo.csv` and
`output/ModesIn2e010000Critical.csv`. The step and the truncation of Eq. (84) are set by `dw`, `Nhomoclinic`
and `Nplunge` (exact numbers):

```bash
wolframscript -file Spectra22.wls e=1/10 dw=1/1000 Nhomoclinic=18 Nplunge=10
```

With settings other than the defaults the files go to `output_dw<dw>_N<Nhomoclinic>-<Nplunge>`
(here `output_dw1-1000_N18-10`), so that spectra computed with different settings never share a folder: a
folder that already holds a finished spectrum is not recomputed. The other optional arguments are `out`
(output folder), `parallel` (default `True`), `kernels`, and `reference`: the folder that holds
`Freq_data_homoclinic/` and `Freq_data_critical/` (the analysis folder). With `reference`, the new spectra are
compared with the stored ones (computed with the default settings) on their common frequencies, and the result
is written to `comparison_22.txt` in the output folder. For e = 1/10 and the default settings the
two homoclinic spectra are identical to the stored ones, and the plunge spectrum agrees with the stored one
to 4×10^-12 of max |C|; the stored plunge file has C = 0 at the 106 frequencies near the ends of the band where
|α| < |α(mΩ⋆)|/10^12. The run takes about one hour on 8 subkernels (1745 frequencies per homoclinic
spectrum, 10035 for the plunge).

## Example: alpha at given frequencies

`Examples/AlphaAtOmega.wls` prints α(ω) and C(ω) for one mode at one or several frequencies, with r⋆, mΩ⋆ and
the closed-form α(mΩ⋆):

```bash
cd Examples
wolframscript -file AlphaAtOmega.wls orbit=plunge radiation=In l=2 m=2 e=1/10 "omega={1/4,1/2}"
```

The defaults are orbit=homoclinic, radiation=In, l=m=2, e=1/10, omega=1/4; e and omega must be exact numbers.
With `reference=` (the analysis folder), C(ω) is also read from the stored spectrum when ω lies on its grid
(step 1/2000) and the relative difference is printed. Each frequency takes from about one second to a few seconds.

## Tests

```bash
wolframscript -file Tests/RunTests.wls
wolframscript -file Tests/RunTests.wls full=True parallel=True
```

The tests compare C(ω) with rows of the spectra of Paper II (l = 2, e = 1/10; plunge In, homoclinic
In and Up; Zerilli and Regge-Wheeler modes) and check the CSV output. With `full=True` they also
recompute the frequency band of the plunge (a few minutes), and with `parallel=True` they repeat the
grid on two subkernels and run a checkpointed `RWZSpectraRun`.

## Layout

```
Main/
  RWZSpectra.wl          API (RWZAlpha, RWZAlphaResonant, RWZFrequencyThresholds, RWZSpectrum, RWZSpectraRun)
  RWZSpectra.wls         command-line interface
  Packages/
    HSCSolverHomogeneousRWZ.wl   homogeneous Regge-Wheeler and Zerilli solutions (In, Up)
    InverseWronskian.wl          1/(2iωA^inc): tables or homogeneous solutions
    HomoclinicAlpha.wl           α^In, α^Up for the homoclinic orbit
    CriticalPlungeAlpha.wl       α^In for the critical plunge
    SpectrumIO.wl                spectrum files
  Data/InverseWronskian/         place for the tables OneOver2iwAinData<l>.csv (not included)
  Tests/
    RunTests.wls, reference_values.m
  Examples/
    Spectra22.wls                (2,2) spectra of both orbits with the default settings
    AlphaAtOmega.wls             alpha and C at given frequencies
```