"""
Top-level α(ω) computation for the homoclinic orbit: the normalization/
order-of-magnitude estimator `alpha_s` and the two per-frequency pipelines
`compute_alpha_in`/`compute_alpha_up`.

Integration strategy: `_integrate_alpha_branches` integrates both `sr=±1`
branches with plain adaptive Gauss-Kronrod quadrature (`QuadGK.jl`) as the
default, split at `rs + integration_gap` into a near-`rs` piece and a far
piece out to `r_edge` (the apoapsis for "in", `rs` itself for "up"),
falling back to a hand-rolled Levin/double-exponential scheme on either
piece specifically when `quadgk` itself throws (rare, but not impossible
-- see `_integrate_alpha_branches` for why plain `quadgk` is both more
accurate *and* not unconditionally safe near these two singular
endpoints).

Extended-precision retry: plain machine (`Float64`) precision is not
enough on its own to resolve α down to the `1e-15`-and-smaller values the
physics requires, because deep cancellation between the `sr=±1` branches
eats into Float64's ~16 significant digits long before that. So every
call first tries `Float64` (fast), and only escalates -- through the fast
`Double64` tier and then, if needed, the slow but arbitrary-precision
`BigFloat` ladder -- when a `Float64` result shows signs it can't be
trusted. `_compute_alpha_extended`'s ladder starts at a target precision
of 30 decimal digits and retries at `+10` per rung (capped at
`max_precision`) whenever a rung's result is either non-finite or
implausibly small given the working precision actually used that rung
(see `_precision_schedule` for the tolerance relationships each
rung derives from its target precision).

IMPORTANT -- input precision must match: `_compute_alpha_extended`
converts `rs`/`ω` to `BigFloat` (`BigFloat(rs)`, `BigFloat(ω)`) at each
rung's working precision. This is only as good as what it starts from --
if the caller already rounded `rs`/`ω` to `Float64` (e.g. `rs = (6+2e)/(1+e)`
computed with `e::Float64`), `BigFloat(rs)` merely zero-pads that
already-rounded ~16-digit value; it does not recover any lost precision.
For the retry ladder to genuinely benefit from working past Float64's own
precision, callers that care about the deep-cancellation, far-from-
resonance regime should pass `rs`/`ω` (and, upstream, the eccentricity/ω-
grid spacing they were built from) as *exact* values -- `Rational`,
`Integer`, or an already-sufficiently-precise `BigFloat` -- not `Float64`.

Speed: a `Double64` tier between Float64 and `BigFloat`. `BigFloat` is
correct but slow for a reason that has nothing to do with how many digits
it is asked for: every scalar operation allocates its underlying digits on
the heap (`GMP`/`MPFR`), and profiling shows this dominates -- a single
`precision=30` evaluation costs *~5.5s in quadrature alone* (a few hundred
integrand evaluations, each doing several `BigFloat` `sqrt`/`cis`/autodiff
operations) against *~0.3s* for the homogeneous-solution ODE solve at the
same precision, even though the ODE solve takes far more individual steps
-- allocation, not arithmetic volume, is the cost. `DoubleFloats.jl`'s
`Double64` (double-double: two `Float64`s per value, ~31-32 decimal
digits, no heap allocation, stack/register-resident) is a generic drop-in
for the same code (confirmed: the ODE solver, boundary series, and
`_integrate_alpha_branches` all work with it unchanged, since they were
already written generically over `T<:Real`) and was measured to cut warm
per-point cost by roughly 6x (e.g. `ω=1/4`: `~5.6s` `BigFloat` -> `~0.9s`
`Double64`) -- see `_compute_alpha_double64`.

That speed does not come with `BigFloat`'s precision, though: direct
comparison against 97 exact, independently-computed reference points (`l=2, m=2` and
`l=2, m=1`, `e=1/10`, spanning the same `ω` range a real run tabulates)
found `Double64`'s *effective* reliable precision, in this cancellation-
dominated calculation, is much less than its nominal ~31-32 digits --
double-double arithmetic accumulates error over a long chain of operations
(thousands of steps across the ODE solve, boundary series, and
quadrature) faster than genuine arbitrary-precision arithmetic does, so
results degrade smoothly from a few correct digits toward complete
garbage as cancellation between the `sr=±1` branches (`I1_near`,
`I1_far`, `I2_near`, `I2_far`, see `_integrate_alpha_branches`) grows past
roughly `10^11`-`10^12`, and are simply wrong (relative error > 1, i.e.
not even the right order of magnitude) once cancellation exceeds
`~10^14`. `_compute_alpha_double64`'s own trustworthiness check is
calibrated directly against this measured falloff -- see its docstring --
and `_compute_alpha` only accepts its result when that check passes,
falling back to genuine `BigFloat` (`_compute_alpha_extended`) otherwise.
Because deep cancellation is concentrated in specific far-from-resonance
regions rather than spread uniformly across a grid (confirmed by the same
97-point comparison), most grid points are expected to be resolved by the
fast `Double64` tier, with the expensive `BigFloat` ladder reserved for
the minority that actually need it.
"""

using DoubleFloats

"""
Truncation tolerance for the horizon/infinity Frobenius series at the
`Double64` tier.

`1e-25`, not the `1e-35` used before, and the reason is that `1e-35` was
never achievable: `Double64` carries ~31.9 decimal digits, so a residual
of `1e-35` is below what the type can even represent. Asking for it does
not produce a better series -- these are *asymptotic* (divergent) series,
so the truncation loop cannot reach an arbitrary residual by adding terms.
What it does instead is trip the loop's fallback of pushing the matching
radius outward (doubling every 15 terms, up to the 150-term cap it shares
with the reference implementation), and that has real costs:

  * `rout` blows up. At `l=5, ω=1/4`, `1e-13` gives `rout ≈ 106` after 2
    doublings; `1e-30`/`1e-35` give `rout ≈ 27000` after the full 10.
  * The series coefficients grow with it -- `~1e40` in the first case
    against `~3e305` in the second, i.e. right at `Float64`'s ceiling.
    That is what made the `(i-1)·cᵢ` products in `series_infinity_functions`
    overflow to `Inf` and abort a production run (`l=5, m=5`, small `ω`);
    the evaluation there is now written to avoid forming those products,
    but operating that close to the exponent limit is worth avoiding at
    the source too.
  * The `"up"` solvers integrate the ODE *from* `rout` inward, so the span
    grows with it (measured ~2x slower end to end, not the ~260x the
    radius ratio might suggest -- the solution is smooth out there).

None of which buys accuracy: across `series_tol` from `1e-13` to `1e-35`,
the resulting α was identical to all printed digits (checked on both an
`:In` case, `l=2, m=2, rs=5.2`, and an `:Up` case, `l=5, m=5, e=3/10`).
`1e-25` keeps a comfortable margin below `Double64`'s own precision while
mirroring the reference implementation's convention of tying this
tolerance to the working precision rather than exceeding it.
"""
const DOUBLE64_SERIES_TOL = Double64(10)^(-25)

"""
    alpha_s(l, m, rs, part::Symbol, invW)

Order-of-magnitude / normalization estimate of α, evaluated with the
homogeneous solution's kernel exactly at `rp = rs` (not integrated over
r) at the exact orbital frequency `ωs = |m| Ωs`. `part` is `:In` or `:Up`.
"""
function alpha_s(l, m, rs, part::Symbol, invW)
    r0In = 6.0
    r0Up = 4.0
    am = abs(m)
    Ωs = Omega_p(rs, rs)
    ωs = am * Ωs
    invWs = invW(ωs)

    local Ks1, Ks2
    if part === :In
        if iseven(l + am)
            ψ, dψ, _, _ = zerilli_in(l, ωs, r0In)
            Ks1 = K_even(l, am, rs, rs, 1, ψ(rs), dψ(rs))
            Ks2 = K_even(l, am, rs, rs, -1, ψ(rs), dψ(rs))
        else
            ψ, dψ, _, _ = regge_wheeler_in(l, ωs, r0In)
            Ks1 = K_odd(l, am, rs, rs, 1, ψ(rs), dψ(rs))
            Ks2 = K_odd(l, am, rs, rs, -1, ψ(rs), dψ(rs))
        end
    elseif part === :Up
        if iseven(l + am)
            ψ, dψ, _, _ = zerilli_up(l, ωs, r0Up)
            Ks1 = K_even(l, am, rs, rs, 1, ψ(rs), dψ(rs))
            Ks2 = K_even(l, am, rs, rs, -1, ψ(rs), dψ(rs))
        else
            ψ, dψ, _, _ = regge_wheeler_up(l, ωs, r0Up)
            Ks1 = K_odd(l, am, rs, rs, 1, ψ(rs), dψ(rs))
            Ks2 = K_odd(l, am, rs, rs, -1, ψ(rs), dψ(rs))
        end
    else
        throw(ArgumentError("part must be :In or :Up, got $part"))
    end

    PHI01 = phi0(rs, 1)
    PHI02 = phi0(rs, -1)
    return invWs * (-Ks1 * cis(-am * PHI01) + Ks2 * cis(-am * PHI02))
end

"""
    _integrate_alpha_branches(l, m, rs, ψ, dψ, ω, r_edge, invW; integration_gap, atol, rtol)

Shared integration core of `compute_alpha_in`/`compute_alpha_up`: both
`sr = ±1` branches (`f1` for `sr=+1`, `f2` for `sr=-1`), each glued from
`rs` to `r_edge` (`ra`, the apoapsis, for both "in" and "up" -- the α(ω)
integral is always over the same `[rs, ra]` physical domain) as two
pieces: `[rs, gap]` (the near-`rs` piece, where the phase has a
logarithmic divergence at `r = rs`) and `[gap, r_edge]` (the rest of the
domain, including the near-apoapsis algebraic amplitude blow-up
`~1/√(ra-r)` at `r = ra`). Both pieces are attempted first with plain
adaptive Gauss-Kronrod quadrature (`QuadGK.jl`, via `_quadgk_or_fallback`),
falling back to a specialized method suited to that piece's boundary
behaviour only if `quadgk` throws.

This replaced an earlier design that unconditionally used a three-way
split (Levin collocation near `rs`, `quadgk` in the bulk, tanh-sinh/
double-exponential near `ra`), built on the assumption that `quadgk`'s
adaptive Gauss-Kronrod nodes could land close enough to either singular
endpoint to overflow (`cis`/`sincos` receiving a non-finite argument).
Direct testing, first by controlled comparison against exact per-piece
reference values (independently computed, l=2, m=2, e=1/10, ω ∈ {1/4,
1/1000, -1/10}) and then against a much wider ω sweep (probing out to
|ω| ~ 2, as `find_threshold` does for a full pipeline run), established
both halves of that assumption:

  * `quadgk` genuinely *is* more accurate than this package's own Levin/
    tanh-sinh code when it succeeds: at `BigFloat` precision (200 bits),
    it matches the exact per-piece references to ~2e-16 relative error on
    both `[rs, gap]` (tying this package's own Levin implementation) and
    `[gap, ra]` (beating this package's own `tanh_sinh_quadrature`, stuck
    at ~1e-7 to 3e-7, by roughly 9 orders of magnitude) -- so it is worth
    using as the default on both pieces, not just the bulk region.
  * But `quadgk` genuinely *can* crash there too: the three original test
    cases are all close to resonance (`ωs ≈ 0.15` for this l=2,m=2,e=1/10
    system) and never actually exercised the regime where this matters --
    confirmed by a full pipeline run's `find_threshold` probing, which hit
    a hard `DomainError` (`sincos(x)` given `-Inf`) from `quadgk` on
    `[rs, gap]` at a larger, still entirely ordinary probe frequency. The
    near-`rs` log-divergent phase oscillates faster as `|ω|` grows, and
    `quadgk`'s adaptive nodes -- unlike Levin's, which are strictly
    interior by construction and encode the true `r → rs` limit
    analytically (`zero_at_a`, see `levin_collocate`) -- have no such
    protection.

So `quadgk` is the default on both pieces (faster and, when it works, more
accurate), with a fallback to the specialized method -- Levin
(`_levin_near_rs`) for `[rs, gap]`, `tanh_sinh_quadrature` for `[gap,
r_edge]` -- exercised only on the (`ω`-dependent, not reliably
predictable in advance) minority of calls where `quadgk` itself throws.

`atol`/`rtol` are passed through to every quadrature call (as `tol` for
the fallback methods), and control (with `ω`/`rs`/`ra`'s own precision --
see `_compute_alpha_extended`) how many correct digits `I1 = f1_near +
f1_far` and `I2 = f2_near + f2_far` have. Deep cancellation between `I1`
and `I2` (confirmed down to ~22-23 decimal digits for one far-from-
resonance case) means both need to be resolved far beyond Float64's ~16
digits before `I1 + I2`'s leading digits can be trusted -- see
`_compute_alpha_extended`'s retry ladder, which is what actually supplies
a tight enough tolerance (and correspondingly precise `ω`/`rs`/`ra`) once
the Float64 pass is judged untrustworthy.
"""
_levin_near_rs(l, m, rs, sr, ψ, dψ, ω, gap, tol) =
    levin_integrate_global_adaptive(integrand_alpha_amplitude_phase(l, m, rs, sr, ψ, dψ, ω)..., rs, gap; zero_at_a=true, tol=tol)

"""
    _quadgk_or_fallback(f, a, b; atol, rtol, fallback)

Tries `quadgk(f, a, b; atol, rtol)` first, returning just the value (not
the error estimate, unlike `quadgk` itself). Falls back to calling
`fallback()` only if `quadgk` throws a `DomainError` -- the failure mode
observed when its adaptive nodes land too close to a literal endpoint
singularity (see `_integrate_alpha_branches`) -- any other exception
propagates unchanged.
"""
function _quadgk_or_fallback(f, a, b; atol::Real, rtol::Real, fallback)
    try
        val, _ = quadgk(f, a, b; atol=atol, rtol=rtol)
        return val
    catch e
        e isa DomainError || rethrow()
        return fallback()
    end
end
function _integrate_alpha_branches(l, m, rs, ψ, dψ, ω, r_edge, invW;
    integration_gap::Real=0.1, atol::Real=0, rtol::Real=1e-10)
    integrandp = integrand_alpha(l, m, rs, 1, ψ, dψ)
    integrandm = integrand_alpha(l, m, rs, -1, ψ, dψ)

    gap = rs + integration_gap

    I1_near = _quadgk_or_fallback(r -> integrandp(ω, r), rs, gap;
        atol=atol, rtol=rtol, fallback=() -> _levin_near_rs(l, m, rs, 1, ψ, dψ, ω, gap, rtol))
    I1_far = _quadgk_or_fallback(r -> integrandp(ω, r), gap, r_edge;
        atol=atol, rtol=rtol, fallback=() -> tanh_sinh_quadrature(r -> integrandp(ω, r), gap, r_edge; tol=rtol)[1])
    I2_near = _quadgk_or_fallback(r -> integrandm(ω, r), rs, gap;
        atol=atol, rtol=rtol, fallback=() -> _levin_near_rs(l, m, rs, -1, ψ, dψ, ω, gap, rtol))
    I2_far = _quadgk_or_fallback(r -> integrandm(ω, r), gap, r_edge;
        atol=atol, rtol=rtol, fallback=() -> tanh_sinh_quadrature(r -> integrandm(ω, r), gap, r_edge; tol=rtol)[1])

    I1 = I1_near + I1_far
    I2 = I2_near + I2_far
    total = I1 + I2
    pieces_sum = abs(I1_near) + abs(I1_far) + abs(I2_near) + abs(I2_far)
    cancellation = abs(total) == 0 ? Inf : pieces_sum / abs(total)

    return invW(ω) * total, cancellation
end

"""
    _homogeneous_solution(part, l, m, ω, rs, ra; kwargs...)

Dispatches to the correct homogeneous solver: Zerilli for `l+m` even, RW
otherwise; `regge_wheeler_in`/`zerilli_in` (evaluated out to the apoapsis
`ra`) for `part = :In`, `regge_wheeler_up`/`zerilli_up` (evaluated down to
`rs`) for `part = :Up`. `kwargs` are passed through to the solver (e.g.
tighter tolerances for the extended-precision retry below).
"""
function _homogeneous_solution(part::Symbol, l, m, ω, rs, ra; kwargs...)
    if part === :In
        return iseven(l + m) ? zerilli_in(l, ω, ra; kwargs...) : regge_wheeler_in(l, ω, ra; kwargs...)
    elseif part === :Up
        return iseven(l + m) ? zerilli_up(l, ω, rs; kwargs...) : regge_wheeler_up(l, ω, rs; kwargs...)
    else
        throw(ArgumentError("part must be :In or :Up, got $part"))
    end
end

"""
    _precision_schedule(precision::Integer)

Sub-tolerances for one rung of the extended-precision retry ladder at
target decimal precision `precision` (`BigFloat`), each stage of the
computation given more headroom than the stage that consumes its output
needs, so that errors don't compound past the final target:

  * `series_tol = 10^-(precision+5)`: truncation tolerance for the
    horizon/infinity Frobenius series (`bchor_*`/`bcinf_*`,
    `series_horizon_functions`/`series_infinity_functions`). These seed
    the ODE integration's initial condition, so they carry 5 extra digits
    of headroom above the working precision -- an under-converged series
    would otherwise be the tightest bottleneck in the whole chain, since
    every later stage inherits its error.
  * `ode_tol = 10^-(precision-5)`: the homogeneous-solution ODE's
    relative/absolute tolerance -- 5 digits *below* nominal working
    precision, the standard cushion for an adaptive ODE solver's own step-
    to-step error accumulation to not silently erode the last few
    requested digits.
  * `quad_tol = 10^-(precision÷2)`: the quadrature tolerance, deliberately
    only *half* the nominal working precision. This is not a mistake --
    it is what the underlying integrand can actually deliver once the
    `sr=±1` branches partially cancel against each other (see
    `_integrate_alpha_branches`): asking for more than half the digits
    back from the quadrature step would demand accuracy the cancellation
    has already destroyed.

Returns `(series_tol, ode_tol, quad_tol)`.
"""
function _precision_schedule(precision::Integer)
    series_tol = BigFloat(10)^(-(precision + 5))
    ode_tol = BigFloat(10)^(-(precision - 5))
    quad_tol = BigFloat(10)^(-(precision ÷ 2))
    return series_tol, ode_tol, quad_tol
end

"""
    _compute_alpha_double64(part, l, m, rs, ω, invW; integration_gap=0.1,
                             ode_maxiters=10^7, cancellation_digits_trigger=11.0)

Fast intermediate tier between the plain-`Float64` pass and the `BigFloat`
extended-precision ladder (`_compute_alpha_extended`): re-runs the
homogeneous-solution ODE, boundary series, and quadrature in `Double64`
(`DoubleFloats.jl`), using the same tolerance *numbers* as
`_precision_schedule(30)` (`series_tol=1e-35`, `ode_tol=1e-25`,
`quad_tol=1e-15`) but as `Double64` values -- `Double64` cannot actually
resolve 35 decimal digits (it has a fixed ~31-32-digit ceiling), so this
just means "as tight as the type allows", the same effect these tolerances
have on `BigFloat` at deep escalation being capped by `max_precision`
rather than the nominal target. See this file's module docstring for why
`Double64` is worth using at all (no heap allocation, ~6x faster in warm
per-point cost than `BigFloat` at a comparable nominal precision) and why
it cannot simply replace `BigFloat` everywhere (its *effective* reliable
precision, in this cancellation-dominated calculation, degrades well
before its nominal ~31-32 digits).

Returns `(val::ComplexF64, trustworthy::Bool)`. `trustworthy` is `false`
(the caller should fall back to `_compute_alpha_extended`) when either:

  * `cancellation` (from `_integrate_alpha_branches`, the same diagnostic
    the `Float64` pass already uses) exceeds `10^cancellation_digits_trigger`.
    The default, `11.0`, comes directly from the 97-point reference
    comparison in the module docstring: relative error was still small
    (`<1e-3`, i.e. every point with cancellation up to `~10^12` kept at
    least 2-3 correct significant digits) below this threshold, and grew
    rapidly (to `>1`, i.e. not even the right order of magnitude) above
    `~10^14` -- `10^11` keeps a full 3 orders of magnitude of margin below
    where results actually become untrustworthy, at the cost of routing
    some still-recoverable-by-`Double64` points to the slower `BigFloat`
    ladder unnecessarily (a false-negative, not a correctness risk).
  * `|val|` is smaller than `Double64` could plausibly certify: mirrors
    `_compute_alpha`'s own `magnitude_untrustworthy` check with
    `double64_precision≈31.9` (`Double64`'s actual decimal precision, by
    the same `-log10(eps)` measure `float64_precision=15.95` uses for
    `Float64`) standing in for `float64_precision`, and the same `-10`
    margin -- a secondary safety net independent of the cancellation
    diagnostic above, in case some other failure mode makes a tiny `|val|`
    without the cancellation ratio itself flagging it.
"""
function _compute_alpha_double64(part::Symbol, l, m, rs, ω, invW;
    integration_gap::Real=0.1, ode_maxiters::Integer=10^7,
    cancellation_digits_trigger::Real=11.0, double64_precision::Real=31.9)
    rsD, ωD = Double64(rs), Double64(ω)
    raD = apoapsis(rsD)
    series_tol = DOUBLE64_SERIES_TOL
    ode_tol = Double64(10)^(-25)
    quad_tol = Double64(10)^(-15)

    ψ, dψ, _, _ = _homogeneous_solution(part, l, m, ωD, rsD, raD;
        horizon_tol=series_tol, infinity_tol=series_tol,
        ode_reltol=ode_tol, ode_abstol=ode_tol, ode_maxiters=ode_maxiters)

    val, cancellation = _integrate_alpha_branches(l, m, rsD, ψ, dψ, ωD, raD, invW;
        integration_gap=Double64(integration_gap), atol=zero(quad_tol), rtol=quad_tol)
    val = ComplexF64(val)

    cancellation_untrustworthy = isfinite(cancellation) && cancellation > 0 && log10(cancellation) > cancellation_digits_trigger
    magnitude_untrustworthy = isfinite(val) && val != 0 && abs(log10(abs(val))) > double64_precision - 10
    trustworthy = isfinite(val) && !cancellation_untrustworthy && !magnitude_untrustworthy

    return val, trustworthy
end

"""
    _compute_alpha_extended(part, l, m, rs, ω, invW; integration_gap=0.1,
                             start_precision=30, max_precision=60, precision_step=10)

Escalating-precision retry ladder mirroring `Compute\\[Alpha]In`/
`Compute\\[Alpha]Up` (`precision`, then `precision+10`, ..., capped at
`max_precision`), re-running the homogeneous-solution ODE, boundary
series, and quadrature in `BigFloat` at each rung using the tolerances
from `_precision_schedule`.

A rung is accepted once its result is finite *and* plausible given the
working precision used at that rung: `|log10|val|| <= precision ÷ 2`, i.e.
`|val|` must not be smaller than `quad_tol` (see `_precision_schedule` --
the *actual* achieved absolute precision of the quadrature pieces
`I1`/`I2`, half of `precision`, not `precision` itself). A looser
`|log10|val|| <= precision - 10` check was tried first and found not
tight enough in practice: confirmed by direct testing on `l=2, m=2,
e=1/10, ω=-1/4` (with exact-rational `rs`/`ω`, see the IMPORTANT note
above), `precision=30` gives a result wrong by 7 orders of magnitude yet
numerically small enough to pass a `precision-10` check, while
`precision=50` (needed to actually match an independent reference
computation to 3-4 significant digits) only passes the tighter
`precision ÷ 2` threshold used here -- a value that is itself no bigger
than the quadrature's own achieved absolute accuracy cannot be
distinguished from that accuracy's own noise floor, regardless of how it
compares to the *nominal* working precision. If `max_precision` is
reached without a plausible result, the last (finite) value is still
returned rather than erroring -- resolving what precision it can and
reporting that, rather than failing outright, is preferable for a batch
run tabulating many frequencies unattended.

`ode_maxiters` is raised well above `OrdinaryDiffEq`'s default: at these
tolerances `Vern9` genuinely needs many more (still legitimately
shrinking) adaptive steps, and hitting the default cap makes it return an
under-resolved, sometimes wildly-diverging-looking solution instead of
throwing -- indistinguishable from true instability unless `maxiters` is
given enough headroom first (confirmed empirically: this package's own
`_precision_schedule` at `precision=50` genuinely converges once
`maxiters` is raised, where it previously appeared to blow up).
"""
function _compute_alpha_extended(part::Symbol, l, m, rs, ω, invW;
    integration_gap::Real=0.1, start_precision::Integer=30, max_precision::Integer=60,
    precision_step::Integer=10, ode_maxiters::Integer=10^7, verbose::Bool=false)
    precision = start_precision
    val = zero(ComplexF64)

    while true
        t0 = time()
        bits = ceil(Int, (precision + 25) * log2(10))
        val = setprecision(BigFloat, bits) do
            rsT, ωT = BigFloat(rs), BigFloat(ω)
            raT = apoapsis(rsT)
            series_tol, ode_tol, quad_tol = _precision_schedule(precision)

            ψ, dψ, _, _ = _homogeneous_solution(part, l, m, ωT, rsT, raT;
                horizon_tol=series_tol, infinity_tol=series_tol,
                ode_reltol=ode_tol, ode_abstol=ode_tol, ode_maxiters=ode_maxiters)

            v, _ = _integrate_alpha_branches(l, m, rsT, ψ, dψ, ωT, raT, invW;
                integration_gap=BigFloat(integration_gap), atol=zero(quad_tol), rtol=quad_tol)
            return ComplexF64(v)
        end

        plausible = isfinite(val) && (val == 0 || abs(log10(abs(val))) <= precision ÷ 2)
        if verbose
            println("[precision=$precision] val=$val  plausible=$plausible  ($(round(time() - t0, digits=1))s)")
            flush(stdout)
        end
        (plausible || precision >= max_precision) && break
        precision += precision_step
    end

    isfinite(val) || error("compute_alpha_$(part) extended-precision retry produced a non-finite value for (l,m,rs,ω)=($l,$m,$rs,$ω) even at precision=$precision")
    return val
end

"""
    _compute_alpha(part, l, m, rs, ω, invW, order_of_magnitude; kwargs...)

Shared implementation of `compute_alpha_in`/`compute_alpha_up`. Returns
`0` if `ω == 0`, `|ω| > ω_threshold`, or the computed value's magnitude
does not exceed `order_of_magnitude` (a noise-floor cutoff used to
sparsify the ω grid in `OmegaGrid.jl`/`Pipeline/`, not a numerical
failure indicator).

`extended_precision_retry` (default `true`) automatically escalates past
the Float64 pass when it trips either of two triggers:

  * `cancellation_digits_trigger` (default **3**, deliberately low -- see
    below): more than this many decimal digits were lost to cancellation
    *between* the four quadrature pieces (`I1_near`, `I1_far`, `I2_near`,
    `I2_far`, see `_integrate_alpha_branches`). A much looser default (9)
    was used until a 97-point comparison against exact reference values
    caught it silently missing real errors: at `l=2, m=2,
    e=1/10, ω=6/25`, this diagnostic saw only `~10^5.85` (5.85 digits) of
    between-piece cancellation -- comfortably under a `10^9` trigger -- yet
    the Float64 result was wrong by 20% (rel. error `0.2`, not the
    `~10^-10.85` a clean "lost 5.85 of 16 digits" model would predict).
    Direct comparison localized the true cause: the homogeneous-solution
    ODE matched a `Double64` solve to ~15-16 digits everywhere (so *that*
    piece was fine), and tightening `_integrate_alpha_branches`' own
    `rtol` changed nothing (so `quadgk`'s adaptive refinement had already
    converged by its own lights) -- meaning the loss is plain Float64
    rounding error accumulated *inside* one quadrature piece's own
    integrand evaluations (a real, oscillatory-cancellation-heavy sum),
    invisible to a diagnostic that only compares the four *already-summed*
    pieces to each other. There is no cheap way to detect *that* directly
    without redoing the sum at higher precision -- so the fix is not a
    smarter diagnostic, it is simply trusting the existing one much less:
    at `cancellation_digits_trigger=3`, this case (and the `ω=0.22`/`0.23`
    cases found alongside it, `~10^5.07`/`10^5.34`) all correctly
    escalate. This costs more `Double64` cross-checks on points that
    would have been fine anyway (a few extra seconds each, not a
    correctness risk), which is an acceptable trade against silently
    wrong results -- and `Double64` itself still meets typical latency
    targets (see this file's module docstring), so the fast tier does not
    stop being fast in any way a caller would notice.
  * an analogous magnitude check (`|log10|val|| > wp - 10`, with
    `float64_precision` standing in for `wp` at ~15.95, Float64's actual
    decimal precision): fires whenever `|val|` is smaller than roughly
    `1e-6` -- i.e. small enough that Float64's own precision floor cannot
    certify it. This is what actually lets this pipeline reach the
    `alpha ~ 1e-15`-and-below regime the physics requires: such values are
    *always* escalated, not just when cancellation happens to also be
    detected.

Escalation itself is two-tiered, fast tier first: `_compute_alpha_double64`
(`Double64`, no heap allocation, ~6x faster than `BigFloat` in warm
per-point cost -- see this file's module docstring) is tried first, and is
accepted only if **both** its own (differently-calibrated, see its
docstring) trustworthiness check passes *and* its value agrees with the
Float64 pass to `tier_agreement_rtol` (default `1e-6`); otherwise the call
falls through to `_compute_alpha_extended` (the genuine `BigFloat` ladder,
slow but correct at any depth of cancellation). Most points are expected to
resolve at the `Double64` tier; `BigFloat` is reserved for the minority
with genuinely deep cancellation.

`tier_agreement_rtol` exists because `Double64`'s self-assessment alone was
confirmed insufficient -- and in a way its own cancellation diagnostic
structurally cannot catch. At `l=2, m=2, rs=5.2 (e=1/4), ω=0.6054`, the
`Double64` tier returned `|α| ≈ 1.69e-7` and certified it (its cancellation
ratio read only `~10^6.17`, far under the `10^11` trigger), while the true
value -- from the forced `BigFloat` ladder, stable across `precision=30`
and `45` -- is `|α| ≈ 2.9e-17`: **wrong by ten orders of magnitude, self-
reported as trustworthy.** The diagnostic fails here for a self-referential
reason, not a calibration one: `cancellation = pieces_sum/|total|` divides
by the *computed* total, so a total that is spuriously far too large makes
the ratio come out correspondingly too small. Reconstructing it with the
true total (`pieces_sum ≈ 0.25`, true `|α| ≈ 2.9e-17`) gives `~10^15.9` --
comfortably over the trigger, i.e. the diagnostic would have fired had it
been able to see the answer it was trying to certify. No threshold on this
quantity can fix that circularity, so the cross-tier comparison is used
instead: Float64 gave `1.06e-7` against `Double64`'s `1.69e-7`, disagreeing
in the *first* significant digit (rel. diff `~0.37`), which is decisive
evidence neither had converged even though `Double64` believed otherwise.
This was found via `find_threshold`'s new per-probe progress output (see
`OmegaGrid.jl`), where it showed up as |α| flattening at `~1.6e-7` across
consecutive probes instead of decaying -- and it directly broke that search
(no probe ever reads as below-floor, so it returns `±Inf` and the entire ω
grid stays "active").

Accepting a false disagreement costs only time (an unnecessary `BigFloat`
escalation), never accuracy -- the same asymmetry that justified lowering
`cancellation_digits_trigger` from `9` to `3`.

None of these triggers is a substitute for independent correctness
validation -- they guard against *precision* loss, not formula bugs.
"""
function _compute_alpha(part::Symbol, l, m, rs, ω, invW, order_of_magnitude::Real=0.0;
    ω_threshold::Real=Inf, integration_gap::Real=0.1, rtol::Real=1e-10, atol::Real=0,
    extended_precision_retry::Bool=true, cancellation_digits_trigger::Real=3.0,
    float64_precision::Real=15.95, double64_cancellation_digits_trigger::Real=11.0,
    tier_agreement_rtol::Real=1e-6,
    start_precision::Integer=30, max_precision::Integer=60, precision_step::Integer=10,
    ode_maxiters::Integer=10^7, verbose::Bool=false)
    ω == 0 && return zero(ComplexF64)
    abs(ω) > ω_threshold && return zero(ComplexF64)

    # The Float64 pass below is only ever a fast, ordinary-precision first
    # look (real accuracy past Float64's ~16 digits comes from
    # `_compute_alpha_extended`, which reconverts the *original* `rs`/`ω`
    # arguments to `BigFloat` itself, see below) -- so it always runs in
    # plain Float64, regardless of what type `rs`/`ω` were passed in as.
    # This matters because callers may legitimately pass `rs`/`ω` of mixed
    # types (e.g. `find_threshold`'s probe frequencies are Float64 even
    # when `rs` is an exact `Rational`, since the probe step itself is
    # derived from an irrational `Ωs`): letting such a mix flow unconverted
    # into the ODE solve and quadrature has been observed to produce NaN
    # right at the (otherwise carefully cancellation-avoiding) apoapsis
    # boundary, apparently from the exact `Rational` endpoint and the
    # Float64-built dense ODE solution disagreeing at the bit level on
    # where that boundary actually is.
    rs64, ω64 = Float64(rs), Float64(ω)
    ra64 = apoapsis(rs64)
    ψ, dψ, _, _ = _homogeneous_solution(part, l, m, ω64, rs64, ra64)

    val, cancellation = _integrate_alpha_branches(l, m, rs64, ψ, dψ, ω64, ra64, invW;
        integration_gap=integration_gap, atol=atol, rtol=rtol)
    isfinite(val) || error("compute_alpha_$(part) produced a non-finite value for (l,m,rs,ω)=($l,$m,$rs,$ω): $val")

    cancellation_untrustworthy = isfinite(cancellation) && cancellation > 0 && log10(cancellation) > cancellation_digits_trigger
    magnitude_untrustworthy = val != 0 && abs(log10(abs(val))) > float64_precision - 10

    if verbose
        println("[Float64] val=$val  cancellation_untrustworthy=$cancellation_untrustworthy  magnitude_untrustworthy=$magnitude_untrustworthy")
        flush(stdout)
    end

    if extended_precision_retry && (cancellation_untrustworthy || magnitude_untrustworthy)
        val_dd, dd_trustworthy = _compute_alpha_double64(part, l, m, rs, ω, invW;
            integration_gap=integration_gap, ode_maxiters=ode_maxiters,
            cancellation_digits_trigger=double64_cancellation_digits_trigger)

        # Cross-tier agreement check: `Double64`'s own self-assessment is
        # not sufficient on its own (see below), so its result is only
        # accepted when it also *agrees* with the Float64 pass to
        # `tier_agreement_rtol`. Two independent precisions landing on the
        # same value is strong evidence of convergence; disagreeing in the
        # leading digits means at least one of them has not converged, and
        # only the `BigFloat` ladder can settle which.
        dd_agrees = isfinite(val_dd) && isfinite(val) &&
                    (val_dd == val || abs(val_dd - val) <= tier_agreement_rtol * max(abs(val_dd), abs(val)))
        if verbose
            reldiff = (val == 0 && val_dd == 0) ? 0.0 : abs(val_dd - val) / max(abs(val_dd), abs(val))
            println("[Double64] val=$val_dd  self-trustworthy=$dd_trustworthy  agrees_with_Float64=$dd_agrees (rel. diff $(round(reldiff; sigdigits=3)))")
            flush(stdout)
        end
        if dd_trustworthy && dd_agrees
            val = val_dd
        else
            val = _compute_alpha_extended(part, l, m, rs, ω, invW; integration_gap=integration_gap,
                start_precision=start_precision, max_precision=max_precision,
                precision_step=precision_step, ode_maxiters=ode_maxiters, verbose=verbose)
        end
    end

    return abs(val) > order_of_magnitude ? val : zero(ComplexF64)
end

"""
    compute_alpha_in(l, m, rs, ω, invW, order_of_magnitude; ω_threshold=Inf, kwargs...)

α^in(ω) for one (l, m) mode of the homoclinic orbit at frequency `ω`. See
`_compute_alpha` for the shared implementation and the extended-precision
retry it performs automatically.

`max_precision` bounds the `BigFloat` ladder (`_compute_alpha_extended`)
specifically, *not* the overall call: most frequencies never reach it at
all, resolved instead by the much faster `Double64` tier
(`_compute_alpha_double64`, tried first -- see this file's module
docstring) once the plain-`Float64` pass is judged untrustworthy. The
default here, `40`, only matters for the minority of calls that fall
through *both* faster tiers -- genuinely deep cancellation that even
`Double64`'s own trustworthiness check rejects. Each rung above `40` still
costs on the order of tens of minutes per `(l, m, ω)` with `Vern9`
(confirmed empirically -- `precision=50` took ~11-24 minutes for
far-from-resonance cases, depending on the integrator generation tested).
For that regime, raising `max_precision` (e.g. `50`, confirmed sufficient
for `l=2, m=2, e=1/10, ω=-1/4`, matching an independent reference
computation to 3-4 significant digits) does resolve it correctly, but only
if `rs`/`ω` are themselves passed as *exact* values (`Rational`, not
`Float64`) -- see the IMPORTANT note in this file's module docstring.
Callers that need this regime should pass both `max_precision` (e.g. `50`)
and exact-rational `rs`/`ω` explicitly, and expect the cost.
"""
compute_alpha_in(l, m, rs, ω, invW, order_of_magnitude::Real=0.0; max_precision::Integer=40, kwargs...) =
    _compute_alpha(:In, l, m, rs, ω, invW, order_of_magnitude; max_precision=max_precision, kwargs...)

"""
    compute_alpha_up(l, m, rs, ω, invW, order_of_magnitude; ω_threshold=Inf, kwargs...)

α^up(ω) for one (l, m) mode of the homoclinic orbit at frequency `ω`. See
`_compute_alpha` for the shared implementation and the extended-precision
retry it performs automatically.

`max_precision` defaults to `40` for the same cost reason as
`compute_alpha_in` (see there).
"""
compute_alpha_up(l, m, rs, ω, invW, order_of_magnitude::Real=0.0; max_precision::Integer=40, kwargs...) =
    _compute_alpha(:Up, l, m, rs, ω, invW, order_of_magnitude; max_precision=max_precision, kwargs...)
