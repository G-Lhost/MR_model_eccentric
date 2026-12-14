# RWZAlpha.jl

Julia port of the Wolfram Mathematica pipeline (`commun/`, `homoclinic/`,
`plunge/` in this repository) that computes the Fourier modes α(ω) of the
Regge-Wheeler/Zerilli metric perturbations sourced by a point particle on
an eccentric geodesic around a Schwarzschild black hole. It exists so this
computation can be distributed open-source and run on HPC clusters without
a Mathematica license.

**Status**: the shared physics core (homogeneous RWZ solvers, sources,
kernels, quadrature) and the full **homoclinic orbit**, both **"in"** and
**"up"** solutions, are implemented (see "Validation" below). The
**critical-plunge** orbit ("in" only -- the "up" homogeneous solution is
not implemented for this orbit upstream either) is also implemented, with
its own `Trajectories/CriticalPlunge.jl`, `CriticalPlungeKernels.jl`, and
`AlphaCriticalPlunge.jl` -- the *rescaled* formulation this orbit needs
(its geodesic genuinely reaches the horizon, unlike the homoclinic orbit's
periapsis-apoapsis oscillation) reuses the homoclinic pipeline's
non-rescaled source terms algebraically rather than duplicating them --
see "Module layout" and `AlphaCriticalPlunge.jl`'s module docstring.

For frequencies far from resonance (deep cancellation between the near-`rs`
and far-field pieces of the integral), full accuracy requires *exact*
(`Rational`, not `Float64`) inputs and a higher `max_precision` -- see
"Known limitations" below.

## Getting started

Requires Julia 1.10 or later (developed and tested on 1.12).

```bash
cd 2_computations/RWZAlpha   # depuis la racine du projet 1_eccentric_IMR
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
```

That's the entire install: everything else is a registered package pulled
in by `Pkg.instantiate()` (see `Project.toml`), and the one non-code
dependency (the tabulated Wronskian data, `data/OneOver2iwAinData2.csv`)
ships in the repository. No Mathematica/`wolframscript` is needed to run
or install the package -- it was only used as an oracle during
development, to generate the reference values hardcoded in `test/`.

If `Pkg.instantiate()` complains about a stale manifest (e.g. after
pulling changes that touch `Project.toml`, or when reusing a manifest
generated on a different machine), run:

```bash
julia --project=. -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
```

## Computing α(ω)

```bash
# l, comma-separated eccentricities, ω_cutoff, Δω, output dir, local workers
julia --project=. scripts/compute_homoclinic_in.jl 2 0.1,0.25 3.0 0.0005 results/ 4
```

or from a Julia session/script:

```julia
using RWZAlpha
run_compute_alpha(:In, 2, [0.1, 0.25], 3.0, 0.0005; output_dir="results")
```

Progress is printed at every level: one line per eccentricity, one per
mode (with the ω range and chunk count `find_threshold` found), one live
progress bar per checkpoint chunk (`ProgressMeter.jl`'s `progress_pmap` --
percentage, ETA, and `s/it`, updating as each ω point in the chunk
finishes, not just once the whole chunk is done), and one summary line per
completed chunk (running average chunk time and ETA for the mode). All of
it is `flush`ed immediately -- safe to redirect to a log file for a
multi-day run without output appearing to "hang".

The output CSV has columns `e,l,m,omega,ReC,ImC`, where `(ReC,ImC)` is the
**Fourier mode** `i·α(ω)/(ω - mΩs)` (matching the original pipeline's own
`fourierChunk` conversion), *not* α(ω) itself -- expect large values right
at the physical resonance `ω ≈ mΩs`, where this conversion has a pole.

`run_compute_alpha` disables the `BigFloat` extended-precision retry (see
"Design notes" below) by default, since a single retry can take tens of
minutes at the precision needed to resolve deep cancellation for
far-from-resonance ω (most of a typical grid). Pass
`compute_kwargs=(extended_precision_retry=true, max_precision=50)` to opt
back in for a run where that extra cost is worthwhile -- and see "Known
limitations" for why `rs`/ω also need to be exact for this to actually
help.

For a Slurm cluster, see `scripts/slurm_launch_example.sh` (uses
`ClusterManagers.jl`'s `SlurmManager` to launch one Julia worker per task
across the allocation -- add it with `Pkg.add("ClusterManagers")`).

For a single `(l, m, e, ω)` point with full control over precision (e.g.
the deep-cancellation, far-from-resonance regime -- see "Known
limitations"), use `scripts/compute_alpha_single_point.jl` instead, which
parses `e`/`ω` as *exact* values:

```bash
julia --project=. scripts/compute_alpha_single_point.jl In 2 2 1/10 -1/4 50
```

For a full CSV *grid* over ω but restricted to a single `(l, m)` mode and
built entirely from exact-rational eccentricity/ω-cutoff/Δω (so the
`BigFloat` extended-precision retry genuinely benefits from it, unlike
`compute_homoclinic_in.jl` above), use
`scripts/compute_homoclinic_in_single_mode.jl`:

```bash
# l, m, e, ω_cutoff, Δω, min_precision, max_precision, order_of_magnitude_divisor, output dir, local workers
julia --project=. scripts/compute_homoclinic_in_single_mode.jl 2 2 1/10 2 1/100 30 60 1e12 results/ 8
```

To compute *every* mode `m = l, l-1, ..., 1` for a given `l` in one run
(mirroring `ListModes` in the original `.wls` scripts), same exact-value
CLI syntax minus the `M` argument, use
`scripts/compute_homoclinic_in_all_modes.jl`:

```bash
# l, e, ω_cutoff, Δω, min_precision, max_precision, order_of_magnitude_divisor, output dir, local workers
julia --project=. scripts/compute_homoclinic_in_all_modes.jl 2 1/10 2 1/100 30 60 1e12 results/ 8
```

Only use this when every mode is actually wanted -- cost scales with `l`
(one full `find_threshold` search plus grid per mode), so prefer the
single-mode script when a specific `m` is all that's needed.

The **"up"** homoclinic solution has the same two single-mode/all-modes
scripts, `scripts/compute_homoclinic_up_single_mode.jl`/
`compute_homoclinic_up_all_modes.jl` -- identical CLI syntax, with
`MAX_PRECISION` defaulting to `80` rather than `60` (the reference
pipeline's own ceiling for `ComputeαUp`):

```bash
julia --project=. scripts/compute_homoclinic_up_single_mode.jl 2 2 1/10 2 1/100 30 80 1e12 results/ 8
```

The **critical-plunge** orbit has its own pair of scripts,
`scripts/compute_critical_plunge_single_mode.jl`/
`compute_critical_plunge_all_modes.jl` (no `PART` argument -- there is
only an "in" solution for this orbit). `ECC` must be `>= 0`
(`rs = (6+2e)/(1+e) <= 6`); `e = 0` is the ISCO limit, `rs = 6` -- see
`Trajectories/CriticalPlunge.jl`. Its per-mode ω cutoff is found by
`find_threshold_dichotomy` (`OmegaGrid.jl`), a coarse-walk-then-bisection
search, rather than the homoclinic pipeline's linear `find_threshold`
scan -- faster here because the critical-plunge integral does not have
the homoclinic integral's near-`rs`/near-apoapsis features that make a
bisection search unsafe to assume monotonic (see
`find_threshold_dichotomy`'s docstring).

**The ISCO limit (`e=0`) is a different integration problem, not a harder
instance of the same one**, and gets a dedicated code path. At `rs=6` the
apoapsis collides with `rs`: the integrand's amplitude diverges as
`(rs-r)^(-1/2)` and its phase as `~1/√(rs-r)`, so the oscillation
frequency grows without bound at the domain endpoint. For `rs<6` neither
happens. Feeding that endpoint to a general-purpose adaptive quadrature
produces a confidently-reported wrong answer -- values that plateau
instead of decaying, off by up to ten orders of magnitude, with
`BigFloat` at `precision=30` and `40` agreeing with each other on the
wrong value (a systematic integration error, invisible to any precision
check). The fix substitutes `u = √(rs-r)`, which removes the amplitude
divergence exactly, and evaluates the residual oscillating sliver
analytically (two terms of the non-stationary-phase recursion) rather than
numerically. See `_integrate_critical_plunge_isco` in
`AlphaCriticalPlunge.jl`.

Validated against independently computed reference values at `l=2, m=2`
(an `e=1e-5` grid): α(ω) agrees to `~1e-3` relative from `1.0895e-4` at
`ω=1.1361` down to `4.2174e-13` at `ω=2.6361`, and the derived ω cutoff
(`2.7271`) matches the reference grid's own extent (`2.7295`) to 0.1%.

**Cost, not accuracy, is the constraint here.** Every ISCO probe escalates
past `Float64` (see `AlphaCriticalPlunge.jl` for why its error estimate
cannot be trusted to make that decision), and escalated tiers cost
`~1000-1700s` per ω point -- the validation threshold search above took
`4565s` for one branch of one mode. Budget for that on a full grid, and
consider lowering `find_threshold_dichotomy`'s `probe_precision` if a
cutoff good to `~1e-3` suffices (it selects which ω to tabulate, not the
tabulated values themselves).

```bash
julia --project=. scripts/compute_critical_plunge_single_mode.jl 2 2 1/10 2 1/100 30 60 1e12 results/ 8
```

### Watching (and speeding up) the threshold search

The per-mode ω cutoff search is the slowest *opaque* part of a run: each
probe is a full extended-precision α(ω) evaluation (~15-20s), and there
can be dozens per branch. Both searches therefore print one line per
probe -- its ω, the |α| found there, the noise floor it is compared
against, and its duration -- plus a header and a closing summary, all
`flush`ed immediately so it stays readable in a redirected log:

```
[threshold l=2 m=2 +] linear scan for (l=2, m=2): up to 8 probes over ω ∈ [0.1897, 0.9172], floor=1.21e-13, BigFloat precision=30, 4 threads
[threshold l=2 m=2 +] probe 1/8  ω=0.1897  |α|=0.03078    floor=1.21e-13  active  (1.1s)
[threshold l=2 m=2 +] probe 3/8  ω=0.3976  |α|=8.676e-10  floor=1.21e-13  active  (20.9s)
[threshold l=2 m=2 +] probe 5/8  ω=0.6054  |α|=2.952e-17  floor=1.21e-13  BELOW FLOOR -> cutoff here  (11.9s)
[threshold l=2 m=2 +] done: cutoff ω=0.7093 after 5 probe(s) (3 speculative probe(s) discarded), 40.8s total
```

A healthy search looks exactly like that: |α| falling steadily toward the
floor. If instead |α| *flattens* while still far above the floor, the
search prints a note explaining that the probe has likely stopped
resolving α(ω) at all -- that plateau signature is what caught the
`Double64`-tier bug described under "Known limitations".

Probes also run **in parallel across threads** by default, in ordered
batches of `Threads.nthreads()`. This needs Julia started with threads to
do anything -- it silently stays sequential otherwise:

```bash
julia --project=. -t auto scripts/compute_homoclinic_in_single_mode.jl 2 2 1/10 2 1/100 30 60 1e12 results/ 8
```

The returned cutoff is bit-for-bit what a sequential scan would find:
batches are consumed in order and the lowest-index below-floor probe
wins, so parallelism only ever discards speculative work past the answer
(reported in the summary line). Threading here does not contend with the
grid computation's own `pmap` parallelism -- the search runs on the master
process while any `Distributed` workers are idle -- so `-t auto` and a
large `N_WORKERS` are complementary, not competing. Pass
`verbose=false` / `threaded=false` to `find_threshold` /
`find_threshold_dichotomy` to opt out of either.

**Cost**: bounded mainly by how far `find_threshold` decides the grid
needs to extend, which in turn is set by `ORDER_OF_MAGNITUDE_DIVISOR`
(default `1e12`, matching the original Wolfram pipeline's own
`OrderOfMagnitudeIn = Abs[alpha_s/10^12]`) -- pass `1e12` itself if you
set this explicitly, *not* the bare exponent `12` (a diviser 10^11 times
too small, which would prune away nearly the entire near-resonance peak).
For `l=2, m=2, e=1/10`, `ω_cutoff=2`, `Δω=1/100`, this correctly narrows
the active grid to `ω ∈ [-0.196, 0.385]` (58 points, not the full ~400 a
naive `[-2,2]` sweep would need) -- confirmed by an actual run: 202.8s
total (including `find_threshold`'s own probing) at `max_precision=30`,
serially. Raising `max_precision` costs more only for the points that
still fail `_compute_alpha_extended`'s plausibility check at `30` (see its
docstring in `AlphaHomoclinic.jl`); budget accordingly, and use
`N_WORKERS` to parallelize (checkpointing means an interrupted run can
simply be restarted -- already-computed chunks are skipped). A *smaller*
`ORDER_OF_MAGNITUDE_DIVISOR` (e.g. `1e6`) prunes the grid further still,
trading away the (physically tiny) far-from-resonance tail for speed --
your call, no single right answer.

**`find_threshold`'s own probes must themselves use enough precision to
see past Float64's cancellation floor, or this pruning silently breaks.**
Far from resonance, the `sr=±1` branch integrals `I1`/`I2` cancel far
beyond Float64's ~16 digits (confirmed down to ~22-23 decimal digits of
cancellation for one case) -- a plain `Float64` evaluation there does not
converge to the true (much smaller) α(ω) at all, it converges to a
cancellation *noise floor* set by Float64 rounding error, which does not
keep shrinking as `|ω|` grows the way the true α(ω) does. An earlier
version of `find_threshold` probed with `extended_precision_retry=false`
for speed, which is exactly this bug: the probe's own noise floor
(~1e-7-1e-8 for this system) never drops below any sane
`ORDER_OF_MAGNITUDE_DIVISOR` threshold, so it never read as "zero" and
`find_threshold` always returned `±Inf` -- *every* ω up to `ω_cutoff`
looked "active" regardless of how negligible α(ω) truly was, silently
inflating the cost of every bulk run by roughly the ratio of the true
active range to the full `[-ω_cutoff, ω_cutoff]` range (7x for the
`l=2,m=2,e=1/10,ω_cutoff=2` case above). Fixed: each probe now runs a
single `BigFloat` rung at `probe_precision=30` (`find_threshold`'s own
keyword), confirmed against exact wolframscript references to correctly
track α(ω)'s real decay (down to exactly `0.0`, i.e. below the noise
floor, by the 5th probe past resonance for this system, versus a
Float64-only probe plateauing at `~1e-7`-`~9e-8` all the way to
`ω_cutoff=2`).

**Worker memory growth**: long, `BigFloat`-heavy `pmap` runs are a known
case where a Julia worker process's resident memory keeps growing over
its lifetime and is not fully reclaimed by the GC (compiled-method-cache
growth, GMP/`BigFloat` allocator fragmentation) -- `run_compute_alpha`
does *not* do this by default (workers persist for the whole run once
`addprocs`ed), but `compute_homoclinic_in_single_mode.jl` always passes
`recycle_workers=true`: after every checkpoint chunk, every worker process
is killed and a fresh one respawned with the same count/`--project` flags
(see `_recycle_workers!` in `RunHomoclinic.jl`, confirmed by a real
multi-worker test to actually replace the OS processes -- worker PIDs
differ before/after -- while producing identical results). This is a
no-op when running serially (`N_WORKERS=0`), and its overhead (`RWZAlpha`
precompilation on each fresh worker, a few seconds) is negligible next to
a chunk's own runtime for any non-trivial `chunk_size`.

## Module layout

| File | Mirrors | Contents |
|---|---|---|
| `src/Constants.jl` | shared constants across all `.wl`/`.wls` files | M, γ_l, Λ_l, tortoise coordinate, `complex_type` (generic-precision helper) |
| `src/SphericalHarmonics.jl` | `MySphericalHarmoncis.jl` (draft) | Y_l^m, ∂Y_l^m/∂θ |
| `src/WronskianData.jl` | `commun/AinData.wl` | tabulated 1/(2iω A_in) lookup |
| `src/Quadrature/` | `NIntegrate` methods used throughout | adaptive Gauss-Kronrod (`QuadGK.jl`, used by α(ω)), plus classical rules, double-exponential, and custom Levin implementations kept as alternatives -- see below |
| `src/RWZEquations/` | `commun/HSCSolverHomogeneousRWZ.wl` | boundary series + homogeneous ODE solvers, RW and Zerilli |
| `src/Trajectories/Homoclinic.jl` | "III. Geodesic trajectories" | rpdot, t_p, φ_p, Ω_p, φ_0 |
| `src/Trajectories/CriticalPlunge.jl` | critical-plunge geodesic | φ_p, t_p, φ_0 for the critical-plunge orbit (`g_homoclinic`/`Ω_p`/`Upp`/`rpdot` reused from `Homoclinic.jl` at `sr=1`) |
| `src/Sources/HomoclinicSources.jl` | "V. Sources" | A_odd/A_even/B_odd/B_even (+ derivatives, via autodiff); reused as-is (at `sr=1`) by the critical-plunge kernel |
| `src/Kernels.jl` | "Kernels"/"Integrand H'" | K_odd/K_even, H', the (non-rescaled) α integrand -- used by both orbits' `alpha_s` |
| `src/CriticalPlungeKernels.jl` | critical-plunge "Integrand H' (rescaled)" | the *rescaled* H' kernel this orbit needs (its geodesic reaches the horizon) -- rescaled source terms derived algebraically from `HomoclinicSources.jl`, not re-transcribed |
| `src/AlphaHomoclinic.jl` | `\[Alpha]s`, `Compute\[Alpha]In`, `Compute\[Alpha]Up` | per-mode/per-ω α(ω) for the homoclinic orbit, including the extended-precision retry ladder |
| `src/AlphaCriticalPlunge.jl` | critical-plunge `\[Alpha]s`, `Compute\[Alpha]In` | per-mode/per-ω α(ω) for the critical-plunge orbit (single integral over `[2M, rs]`, no "up") |
| `src/OmegaGrid.jl` | `findThreshold`, ω table | grid + cutoff search -- shared by both orbits |
| `src/Pipeline/RunHomoclinic.jl` | "VI. Parallel computation" | homoclinic chunked/checkpointed CSV output + progress reporting, `Distributed.jl` orchestration |
| `src/Pipeline/RunCriticalPlunge.jl` | critical-plunge "VI. Parallel computation" | the same orchestration shape for the critical-plunge orbit |

## Design notes

- **Float64 by default, with a `BigFloat` extended-precision retry.** Most
  frequencies are resolved correctly in plain `Float64`. When the Float64
  pass shows signs it can't be trusted -- either significant digit
  cancellation between the near-`rs` and far-field integration pieces, or
  a result too small for Float64's own precision floor to certify -- the
  whole computation (homogeneous-solution ODE, boundary series, and
  quadrature) is re-run in `BigFloat`, at an escalating target precision
  (30, 40, ... digits). The tolerance relationships at each precision
  level are not arbitrary: they are derived directly from the
  `WorkingPrecision`/`AccuracyGoal`/`PrecisionGoal` values the original
  Wolfram scripts actually use (see `_wolfram_precision_schedule` in
  `AlphaHomoclinic.jl`). This is what lets the pipeline resolve α values
  down to `1e-15` and smaller, which plain Float64 cannot represent
  reliably once enough digits are lost to cancellation.
- **A `Double64` tier sits between the `Float64` pass and the `BigFloat`
  ladder**, and is what makes the pipeline fast in practice. Profiling
  traced `BigFloat`'s cost to allocation, not arithmetic: at
  `precision=30`, the homogeneous-solution ODE solve (many steps, but
  each one cheap) takes `~0.3s` warm, while quadrature (far fewer steps,
  but each `BigFloat` `sqrt`/`cis`/autodiff operation allocates on the
  heap via GMP) takes `~5.5s` -- 15x more, despite doing far less
  arithmetic. `DoubleFloats.jl`'s `Double64` (two `Float64`s per value,
  no heap allocation) is a generic drop-in for the exact same code and
  measured ~6x faster end-to-end (`ω=1/4`: `~5.6s` `BigFloat` ->
  `~0.9s`). It does not have `BigFloat`'s precision, though: direct
  comparison against 97 exact wolframscript reference points found its
  *effective* reliable precision -- in this cancellation-dominated
  calculation -- degrades well before its nominal ~31-32 digits, becoming
  outright wrong (relative error > 1) once cancellation between the
  `sr=±1` branches exceeds `~10^14`. `_compute_alpha_double64` (tried
  automatically whenever the `Float64` pass is untrustworthy, before
  `_compute_alpha_extended`) has its own trustworthiness check calibrated
  directly against that measured falloff, falling back to genuine
  `BigFloat` only when it fails -- see both functions' docstrings in
  `AlphaHomoclinic.jl`, and "Known limitations" below for the numbers. The
  *Float64* pass's own untrustworthy-detection was also tightened
  (`cancellation_digits_trigger` `9` -> `3`) after the same 97-point
  comparison caught it missing real errors -- see `_compute_alpha`'s
  docstring and "Known limitations" for that finding specifically.
- **α(ω) integration splits `[rs, ra]` into two pieces**: `[rs, gap]`
  (near the log-divergent phase at `r=rs`) and `[gap, ra]` (the rest of
  the domain, including the algebraic amplitude blow-up `~1/√(ra-r)` at
  the apoapsis `r=ra`). Both pieces default to plain adaptive
  Gauss-Kronrod quadrature (`QuadGK.jl`), falling back to a specialized
  method (Levin collocation near `rs`, tanh-sinh/double-exponential near
  `ra`) only when `quadgk` itself throws -- see `_integrate_alpha_branches`
  in `AlphaHomoclinic.jl` for the full rationale. An earlier design used
  the specialized methods unconditionally for both boundary pieces, on the
  assumption that `quadgk` alone wasn't safe near either singular
  endpoint. Direct testing found this half-right: controlled comparison
  against exact wolframscript per-piece references (`l=2, m=2, e=1/10`,
  ω ∈ {1/4, 1/1000, -1/10}) showed `quadgk` matches to ~2e-16 relative
  error at `BigFloat` precision on *both* pieces -- tying this package's
  own Levin code near `rs` and beating its own tanh-sinh code near `ra` by
  about 9 orders of magnitude, and running without error at Float64's
  default `rtol=1e-10` for all three cases -- so `quadgk` genuinely is the
  better default. But it is *not* unconditionally safe: a full pipeline
  run's `find_threshold` probing (which sweeps a much wider range of `ω`
  than those three near-resonance cases) hit a real `quadgk` `DomainError`
  near `rs` at a larger `|ω|`, where the log-divergent phase oscillates
  fast enough for adaptive nodes to land on the singularity. Hence the
  fallback, exercised only on that (`ω`-dependent, unpredictable in
  advance) minority of calls. The custom Levin/double-exponential
  code (`Quadrature/LevinOscillatory.jl`, `LevinOscillatoryAdaptatif.jl`,
  `DoubleExponential.jl`) is kept in the package as a general-purpose
  quadrature building block (exercised directly by
  `scripts/validate_psi_integrandp.jl`, and reached by α(ω) itself only
  through the `quadgk`-failure fallback above).
- **`DAodd`/`DAeven`/`DBodd`/`DBeven`** (radial derivatives of the source
  terms) are computed by automatic differentiation of
  `Aodd`/`Aeven`/`Bodd`/`Beven`, not transcribed from the original's very
  long closed-form expressions (`DAeven` alone runs to several hundred
  terms). This is exact by construction and was cross-checked against
  Wolfram's hand-derived forms (see `test/test_sources.jl`).
- **Zerilli is solved independently** of Regge-Wheeler (its own boundary
  series + ODE), matching `HSCSolverHomogeneousRWZ.wl`, *not* derived from
  the Regge-Wheeler solution via a Chandrasekhar-type transformation (the
  approach the pre-existing `julia_temp/HomogeneousSolutionsOLD.jl` draft
  used).
- **The Wronskian lookup (`wronskian_inverse_interpolant`) is always
  Float64**, even during the `BigFloat` extended-precision retry: it only
  rescales the already-integrated result once at the end (it does not
  appear inside the integrand), so its own precision does not need to
  track the target precision elsewhere, and building a `BigFloat` version
  of it would only cost time for no accuracy benefit.
- **`parse_wolfram_real` (`WronskianData.jl`) handles Wolfram's `*^N`
  scientific-notation exponent suffix**, e.g. `` "5.349...`294.05*^-7" ``
  for a value of order `1e-7`. This is not cosmetic: `1/(2iω A_in(ω))` is
  itself `~1e-7` near `ω=0`, and an earlier version of this parser silently
  dropped the exponent (treating the mantissa as the whole value), making
  `invW(ω)` -- and so α(ω), which multiplies it -- wrong by the
  corresponding power of 10 for any `ω` whose tabulated value needed
  scientific notation, despite every other part of the pipeline (the
  homogeneous solution, the integrand, the quadrature) being individually
  correct. Confirmed fixed against an independent wolframscript reference
  for `l=2, m=2, e=1/10, ω=1/1000`.

## Known limitations

**Reaching very deep precision (α(ω) values at `1e-15` and smaller, far
from resonance) needs exact-rational inputs.** `max_precision=30` (the
retry ladder's first rung, and often satisfied by the much faster
`Double64` tier before it even gets there -- see "Design notes") is
usually enough; the most extreme cancellation cases still need it raised.

**A tier's own trustworthiness check can be structurally blind, so the
tiers are now cross-checked against each other.** At `l=2, m=2, rs=5.2
(e=1/4), ω=0.6054`, the `Double64` tier returned `|α| ≈ 1.69e-7` and
certified it as trustworthy; the true value is `≈ 2.9e-17` -- wrong by ten
orders of magnitude. The cause is not a mis-tuned threshold but a
circularity in the diagnostic itself: `cancellation = pieces_sum/|total|`
divides by the *computed* total, so a total that is spuriously far too
large makes the cancellation ratio look correspondingly small (it read
`10^6.17` against a `10^11` trigger; recomputed with the true total it is
`10^15.9`, which would have fired). No threshold on that quantity can fix
it. What does work is comparing the two tiers: Float64 gave `1.06e-7`
against `Double64`'s `1.69e-7`, disagreeing in the first significant
digit, which is decisive evidence neither had converged. `_compute_alpha`
now requires `Double64` to agree with the Float64 pass to
`tier_agreement_rtol` (default `1e-6`) *in addition to* passing its own
check, before its result is accepted. The practical impact was not subtle:
this bug made `find_threshold` return `±Inf` for the affected mode (no
probe ever reads below-floor), leaving the entire ω grid active and every
far-from-resonance α(ω) wrong by many orders of magnitude. It was found by
reading the threshold search's new per-probe output, where it showed up as
|α| flattening instead of decaying.

The critical-plunge pipeline had the same class of bug, for a related but
distinct reason: near the ISCO limit, the `Float64` pass's own `quadgk`
error estimate is unreliable (see above), so `compute_alpha_in_critical_plunge`
used to trust it when deciding *whether to escalate at all*, not just when
bounding the final answer. Found the same way, via `find_threshold_dichotomy`:
at `l=2, m=2, rs=6, ω=1.886`, the unescalated `Float64` value (`~5.09e-5`)
was self-certified and wrong by two orders of magnitude (true value
`~5.24e-3`, confirmed by `Double64` and `BigFloat` agreeing to ~12 digits).
Fixed by forcing escalation past `Float64` whenever `rs >= 5999/1000`,
regardless of its self-reported error. The cross-tier check above is
deliberately *not* applied in this regime: `Float64` is the tier already
known unreliable there, so requiring `Double64` to match it would reject
correct `Double64` results (confirmed: they differed by two orders of
magnitude, not a near-miss) and force a needless `BigFloat` escalation on
every ISCO-adjacent point instead. See `AlphaCriticalPlunge.jl`'s module
docstring for the full account.

Correctness was checked, not assumed: `compute_alpha_in`, with
exact-rational `rs`/`ω`, was compared directly against 97 independent
wolframscript reference points spanning `l=2, m=2` and `l=2, m=1` at
`e=1/10` (the full active grid `find_threshold` would tabulate for
`ω_cutoff=2`, not a handful of cherry-picked cases -- see
`ModesIn2e010000Homo_wolfram.csv` (at the root of this package), generated directly by the
original `.wls` scripts). This is what caught the `Double64`-tier
trustworthiness gap documented in `_compute_alpha`'s docstring: the
first pass at this comparison found 12 of the 97 points at `relative
error > 1e-3`, six of which (near `ω=0.21`-`0.24` for `m=2`, `ω=0.14`-
`0.15` for `m=1`) resolved via the *plain Float64 pass alone* in
milliseconds, self-reporting as trustworthy while being wrong by up to
20% -- a real gap in the between-piece cancellation diagnostic, traced to
Float64 rounding error accumulated *inside* a single quadrature piece's
own integrand evaluations (confirmed not an ODE-accuracy issue: the
homogeneous solution matched a `Double64` solve to ~15-16 digits at the
same `ω`), invisible to a diagnostic that only compares four
already-summed pieces to each other. Fixed by trusting that diagnostic
much less (`cancellation_digits_trigger` lowered from `9` to `3`, see
`_compute_alpha`'s docstring for the full account) -- re-running the same
97-point comparison after the fix: only 6 points now exceed `relative
error 1e-3`, and all six are the *expected*, previously-known kind of
gap (genuinely deep cancellation needing more than `max_precision=40`,
not a silently-accepted wrong answer) -- worst case `ω=-17/100, l=2,m=2`
(α itself `~1e-20`, the deepest cancellation in the set) at relative
error `~0.02`, following exactly the same pattern as the single-case
`ω=-1/10` result below (a rung's own plausibility check correctly
recognizing it hasn't fully resolved a value, matching -- not
contradicting -- the physics; see `_compute_alpha_extended`'s docstring).

Three of those points, tracked individually before the broader 97-point
comparison existed, illustrate the pattern: `l=2, m=2, e=1/10`, with
exact-rational `rs`/`ω` and `max_precision=30` (no escalation needed):
`ω=1/4` matched to a relative error of ~2e-9, `ω=1/1000` to ~3e-12, both
in a few seconds. `ω=-1/10` -- deep cancellation, α itself `~1e-15` --
only reached ~3 significant digits (relative error ~1e-3) at
`precision=30`, the most that rung's working tolerance
(`quad_tol=10^-15`) can certify for a result that small; forcing
`precision=50` resolved it fully, relative error ~3e-14. See the
IMPORTANT note in `src/AlphaHomoclinic.jl`'s module docstring for why
exact-rational `rs`/`ω` are required for escalation to actually help.

**Cost**: dominated, in practice, by how many points in a grid fall
through the fast `Double64` tier to the `BigFloat` ladder, and by how
deep that ladder then has to go -- not by any fixed per-point number (see
"Design notes" for the tier architecture and why, and the correctness
paragraph above for why the trigger deciding this was recently made more
conservative). Concretely, from the (post-fix) 97-point comparison above:
median time per point `0.72s`, total `400.3s` for all 97 -- most points
resolved via `Double64` alone, in well under a second to a few seconds
each; points that needed to escalate to `BigFloat` took anywhere from
~9-14s (a single `precision=30` rung) to ~63s (two rungs, `precision=40`,
for the single hardest point in the set) -- far below the "tens of
minutes per rung" figures quoted in earlier work on the pre-`Double64`
pipeline, both because fewer points need `BigFloat` at all now, and
because the underlying integrator itself (plain `quadgk`, see "Design
notes") converges faster than the three-way Levin/QuadGK/tanh-sinh split
it replaced. `run_compute_alpha` accepts
exact-rational eccentricities/`ω_cutoff`/`Δω` directly (confirmed: passing
`Rational` values keeps `rs` and the ω grid exact all the way through, see
`compute_homoclinic_in_single_mode.jl`/`compute_homoclinic_in_all_modes.jl`),
so bulk pipeline runs *do* benefit from the extended-precision retry
automatically when built from those scripts -- `compute_homoclinic_in.jl`
(the original, `Float64`-eccentricity script) is the one that does not.

## Validation

Every module was cross-checked numerically against the original Wolfram
code via `wolframscript` during development (see the reference values
hardcoded as test cases in `test/`), down to the full `Compute\[Alpha]In`
pipeline output -- including a 97-point comparison against a CSV generated
directly by the original `.wls` scripts (`l=2, m∈{1,2}, e=1/10`, the full
active grid for `ω_cutoff=2`, not just near-resonance frequencies -- see
"Known limitations"). There is no dependency on Mathematica to *run* this
package -- `wolframscript` was only used as an oracle during development
and in the test suite's reference values.
