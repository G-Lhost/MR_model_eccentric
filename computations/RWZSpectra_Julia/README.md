# RWZSpectra_Julia

Julia port of [`RWZSpectra_Mathematica`](../RWZSpectra_Mathematica): it computes the Fourier amplitudes
α_lm(ω) and the spectra

    C_lm(ω) = i α_lm(ω) / (ω − m Ω⋆)

of the Regge–Wheeler–Zerilli master functions sourced by a point particle on the **homoclinic orbit**
(radiation at infinity `In` and at the horizon `Up`) and on the **critical plunge** (`In`), for a
Schwarzschild black hole (Paper II). No Mathematica licence is needed. The Julia package is named
`RWZAlpha`.

## Installation

Julia ≥ 1.10.

```bash
cd computations/RWZSpectra_Julia
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
```

The inverse-Wronskian tables `OneOver2iwAinData<l>.csv` are read from `data/`. The table for l = 2 is
included; for other values of l, copy the corresponding files of `InverseWronskian.zip`
(https://zenodo.org/records/25118261) into `data/`. Without a table, 1/W is computed at each frequency,
which is much slower.

## Usage

Eccentricities and frequencies are given as exact values (`1/10`, not `0.1`): far from resonance, α is a
small difference of large terms, and only exact inputs let the extended-precision retries help.

| Script | Computes |
|---|---|
| `scripts/compute_homoclinic_in_all_modes.jl` | homoclinic orbit, `In`, every m = l, …, 1 |
| `scripts/compute_homoclinic_in_single_mode.jl` | homoclinic orbit, `In`, one mode (l, m) |
| `scripts/compute_homoclinic_up_all_modes.jl` | homoclinic orbit, `Up`, every m |
| `scripts/compute_homoclinic_up_single_mode.jl` | homoclinic orbit, `Up`, one mode |
| `scripts/compute_critical_plunge_all_modes.jl` | critical plunge, `In`, every m |
| `scripts/compute_critical_plunge_single_mode.jl` | critical plunge, `In`, one mode |
| `scripts/compute_alpha_single_point.jl` | homoclinic orbit, α(ω) at one frequency |

The grid scripts share the same arguments (the single-mode scripts take `M` after `L`):

```bash
julia --project=. scripts/compute_homoclinic_in_all_modes.jl L ECC OMEGA_CUTOFF DELTA_OMEGA \
    [MIN_PRECISION] [MAX_PRECISION] [ORDER_OF_MAGNITUDE_DIVISOR] [OUTPUT_DIR] [N_WORKERS] \
    [EXTENDED_PRECISION_RETRY] [CHUNK_SIZE]

# example: l = 2, e = 1/10, |ω| ≤ 3, Δω = 1/2000, 8 local workers
julia --project=. scripts/compute_homoclinic_in_all_modes.jl 2 1/10 3 1/2000 30 60 1e21 results/ 8

# one α(ω): PART (In or Up), L, M, ECC, OMEGA, [MAX_PRECISION], [START_PRECISION]
julia --project=. scripts/compute_alpha_single_point.jl In 2 2 1/10 -1/4 50
```

- The frequency band stops where |α| < |α(mΩ⋆)| / `ORDER_OF_MAGNITUDE_DIVISOR` (default `1e12`). The spectra
  of Paper II use Δω = 1/2000 with `OMEGA_CUTOFF` = 3 and a divisor 10²¹ for the homoclinic orbit, and
  `OMEGA_CUTOFF` = 4 and 10¹² for the critical plunge.
- Precision is raised from `MIN_PRECISION` (default 30) up to `MAX_PRECISION` (default 60, 80 for `Up`) when
  needed.
- Each run writes one CSV file per eccentricity in `OUTPUT_DIR`, with columns `e,l,m,omega,ReC,ImC` (the
  columns of the Mathematica files), named `Modes<HomoIn|HomoUp|Critical><l>e0<Round[10^5 e]>.csv`
  (`_m<m>` is added after l for a single mode). Results are checkpointed by chunks of frequencies, so an
  interrupted run started again with the same arguments resumes where it stopped.
- On a Slurm cluster, see `scripts/slurm_launch_example.sh` and `example_submit.sh`.

## Known limitations

- Far from resonance, values of |α| around 10⁻¹⁵ and below need exact inputs and may need a higher
  `MAX_PRECISION`; each additional precision step can cost from seconds to minutes per frequency.
- The ISCO limit of the critical plunge (e = 0) uses a dedicated integration and costs about 1000 s per
  frequency.

## Validation

The test suite (`test/runtests.jl`) compares the trajectories, sources, homogeneous solutions, Wronskian and
α(ω) with values computed by the Mathematica implementation. α^In was also compared at 97 frequencies of the
grid of l = 2, m = 1, 2, e = 1/10: 91 agree to better than 10⁻³ in relative terms; the other six are
deep-cancellation points (|α| down to 10⁻²⁰) that need more precision.
