"""
Construction of the ω grid and of the per-mode frequency cutoffs beyond
which α(ω) is negligible (used to avoid computing the full grid for every
mode).

Both cutoff searches (`find_threshold`, linear, used by the homoclinic
pipeline; `find_threshold_dichotomy`, bisection, used by the
critical-plunge one) report progress per probe and can evaluate probes on
multiple threads -- see `_probe_batch` for the parallelization strategy and
why it does not change either search's result.
"""

"""
    omega_table(ω_cutoff, ω_spacing)

Builds the ω grid `[0, Δω, 2Δω, ..., ω_cutoff, -Δω, -2Δω, ..., -ω_cutoff]`
-- positive branch ascending from 0, then negative branch descending from
`-Δω`. This specific (non-monotonic) ordering is relied on by the
threshold-based sparsification in `Pipeline/RunHomoclinic.jl`.
"""
function omega_table(ω_cutoff::Real, ω_spacing::Real)
    positive = collect(0:ω_spacing:ω_cutoff)
    negative = reverse(collect(-ω_cutoff:ω_spacing:-ω_spacing))
    return vcat(positive, negative)
end

"Round `x` to at most 5 significant digits for progress display."
_sig(x) = round(float(x); sigdigits=5)

"""
    _probe_batch(probe, ωs, threaded)

Evaluates `probe` at every ω in `ωs`, returning `[(value, seconds), ...]`
in the same order. With `threaded=true` and more than one available
thread, the batch runs concurrently via `Threads.@spawn` (one task per ω);
otherwise it runs sequentially. Each element's reported time is that
probe's own wall-clock duration, so per-probe costs stay meaningful even
when several ran at once (the batch's wall-clock is roughly the *maximum*
of them, not the sum).

**Parallelizing here does not change any search's answer.** Both callers
consume batches strictly in order and stop at the lowest-index probe
meeting their stopping condition, so the frequency they return is
identical to what a purely sequential scan would find. The only difference
is wasted work: probes after the stopping one within the same batch were
computed speculatively and are discarded.

Thread-safety was checked, not assumed, for everything a probe touches:
`BigFloat`'s working precision (which `_compute_alpha_extended` sets per
rung via `setprecision`) is task-local, not global, in the Julia versions
this package supports (confirmed empirically -- eight concurrent tasks at
eight different precisions each observed their own); each probe builds and
solves its own ODE problem with no shared solver state; and the tabulated
Wronskian interpolant is read-only. The one mutable structure in the path,
the memoization cache in `wronskian_inverse_interpolant`'s missing-data
fallback, is explicitly lock-guarded (see there).
"""
function _probe_batch(probe, ωs, threaded::Bool)
    timed(ω) = (t0 = time(); v = probe(ω); (v, time() - t0))
    if threaded && Threads.nthreads() > 1 && length(ωs) > 1
        tasks = [Threads.@spawn timed(ω) for ω in ωs]
        return [fetch(t) for t in tasks]
    end
    return [timed(ω) for ω in ωs]
end

"""
    _threshold_probe(compute_fn, l, m, rs, invW, probe_precision)

Builds the single-argument probe closure both searches use: evaluates
`compute_fn` at one ω with a single `BigFloat` rung at
`precision=probe_precision`.

Note the `0` passed as `compute_fn`'s `order_of_magnitude`: the probe asks
for the *raw* α(ω) and the caller compares its magnitude against the noise
floor itself, rather than letting `compute_fn` do that comparison and
return a bare `0`. This is exactly equivalent as a stopping test
(`compute_fn` returns `0` precisely when `abs(val) <= order_of_magnitude`,
its only use of that argument) but strictly more informative for progress
reporting: it lets each probe line show how far |α| still is from the
floor, so a long search visibly converges instead of printing a featureless
run of "not yet".
"""
function _threshold_probe(compute_fn, l, m, rs, invW, probe_precision::Integer)
    return ω -> compute_fn(l, m, rs, ω, invW, 0;
        extended_precision_retry=true, start_precision=probe_precision, max_precision=probe_precision)
end

"Progress line for one evaluated probe."
function _probe_line(tag, idx, total, ω, val, floor_val, secs)
    mag = abs(val)
    status = mag <= floor_val ? "BELOW FLOOR -> cutoff here" : "active"
    counter = total === nothing ? string(idx) : string(idx, "/", total)
    return string(tag, " probe ", counter,
        "  ω=", _sig(ω), "  |α|=", _sig(mag), "  floor=", _sig(floor_val),
        "  ", status, "  (", round(secs; digits=1), "s)")
end

"""
    _PlateauWatch()

Running state for `_check_plateau!`: the above-floor |α| magnitudes seen so
far in one search, and whether its note has already been printed (it is
emitted at most once per search).
"""
mutable struct _PlateauWatch
    mags::Vector{Float64}
    warned::Bool
end
_PlateauWatch() = _PlateauWatch(Float64[], false)

"""
    _check_plateau!(watch, tag, mag, floor_val, probe_precision; window=4, ratio_threshold=1.5)

Prints a one-time note when the probed |α| values stop decaying -- varying
by less than a factor of `ratio_threshold` in total across the last
`window` above-floor probes.

`ratio_threshold` is deliberately tight (a 50% total spread, not an order
of magnitude), calibrated against both a true positive and a near-miss
false positive from real runs. The true plateau this was built for --
`l=2, m=2, rs=5.2`, the `Double64` bug -- held |α| within a factor of
`1.04`-`1.15` across any four consecutive probes. But a legitimate,
genuinely-decaying search can also look slow when the probed ω window is
narrow: `l=2, m=1, rs=5.2, ω_cutoff=0.15` (this package's own pipeline
test) decays steadily but only by a factor of `~2.6` across four probes,
and an earlier `10.0` threshold flagged it -- a false positive on a search
that was working perfectly. Monotonicity is *not* usable as the
discriminator instead: the real plateau was also monotonically decreasing
over parts of its run (`1.694e-7, 1.679e-7, 1.643e-7, 1.627e-7`), just
negligibly so. The total spread is what separates the two cases.

This is worth calling out because it has a specific, diagnosable cause,
distinct from "α(ω) genuinely decays slowly here". Past resonance the true
α(ω) falls off steeply (confirmed against exact references: many orders of
magnitude over the range a search covers), so a *flat* profile means the
probe is no longer resolving α(ω) at all -- it has bottomed out on some
precision floor rather than tracking the physics. The practical
consequence is concrete: every subsequent probe reads "active" regardless
of how negligible α truly is, so the search runs to `ω_cutoff` and reports
no cutoff (`±Inf`), leaving the entire grid active.

This note is not hypothetical -- it is how a real bug was caught. At
`l=2, m=2, rs=5.2`, |α| flattened at `~1.6e-7` from the third probe onward
and the search did return `Inf`; the true values decay to `~3e-17` across
that same range. The cause turned out *not* to be a too-shallow
`probe_precision` (raising it changed nothing) but the `Double64`
escalation tier wrongly certifying its own result -- see
`_compute_alpha`'s docstring in `AlphaHomoclinic.jl` for the full account
and the cross-tier fix. That case now decays cleanly and finds its cutoff.
A plateau surviving *after* that fix most likely does mean the probe rung
is too shallow for the cancellation depth at that ω, which is what the
printed note suggests acting on.

Advisory only -- it never changes the search's result, and a plateau is
not *proof* of a precision limit (α(ω) can legitimately flatten across a
zero-crossing, for instance), which is why this prints a note rather than
raising.
"""
function _check_plateau!(watch::_PlateauWatch, tag, mag::Real, floor_val::Real, probe_precision::Integer;
    window::Integer=4, ratio_threshold::Real=1.5)
    (watch.warned || !isfinite(mag) || mag <= floor_val || mag == 0) && return nothing
    push!(watch.mags, float(mag))
    length(watch.mags) < window && return nothing

    recent = @view watch.mags[(end-window+1):end]
    lo, hi = extrema(recent)
    lo > 0 || return nothing
    hi / lo < ratio_threshold || return nothing

    watch.warned = true
    println(tag, " NOTE: |α| has stayed within a factor of ", _sig(hi / lo), " over the last ", window,
        " probes (~", _sig(hi), "), far above the floor (", _sig(floor_val), ").")
    println(tag, "       A flat profile here usually means the probe has bottomed out on a precision floor")
    println(tag, "       rather than tracking α(ω)'s true decay; if so, every later probe reads \"active\"")
    println(tag, "       and the search will report no cutoff at all. Consider raising probe_precision")
    println(tag, "       (currently ", probe_precision, "). See _check_plateau!'s docstring in OmegaGrid.jl.")
    flush(stdout)
    return nothing
end

"Header line announcing a threshold search's plan."
function _threshold_header(tag, kind, l, m, npoints, ω_lo, ω_hi, floor_val, probe_precision, threaded)
    nthr = threaded ? Threads.nthreads() : 1
    workers = nthr > 1 ? string(nthr, " threads") : "serial"
    return string(tag, " ", kind, " for (l=", l, ", m=", m, "): up to ", npoints,
        " probes over ω ∈ [", _sig(ω_lo), ", ", _sig(ω_hi), "]",
        ", floor=", _sig(floor_val), ", BigFloat precision=", probe_precision,
        ", ", workers)
end

"""
    find_threshold(compute_fn, l, m, rs, sign_ω, invW, order_of_magnitude, ω_cutoff;
                   n_probe=8, n_refine=3, probe_precision=30, verbose=true, threaded=true)

Locates the frequency past which α(ω) has fallen to or below
`order_of_magnitude` (the noise floor), on the branch selected by
`sign_ω = ±1`, between `|m|Ωs` (excluded) and `ω_cutoff`. Returns that
frequency -- the highest `|ω|` still worth computing -- or `sign_ω * Inf`
if the search never finds one. `compute_fn` must have the signature of
`compute_alpha_in`/`compute_alpha_up`:
`compute_fn(l, m, rs, ω, invW, order_of_magnitude)`.

Used by the homoclinic pipeline. The critical-plunge pipeline uses
`find_threshold_dichotomy` instead.

**Two phases, because probe cost and probe information pull in opposite
directions.** α(ω) falls off steeply past resonance -- roughly a decade
per probe on a uniform grid (measured at `l=5, m=5, e=3/10`: `5.3e-5`,
`7.1e-6`, `5.5e-7`, `4.6e-9`, ... down to `1.6e-17`) -- while the cost of
evaluating it *rises* just as steeply with distance from resonance, since
that is where cancellation deepens and the extended-precision tiers engage
(same run: `~1s` for the first two probes, `~60-75s` for each of the next
ten). A uniform fine grid is therefore the worst of both: it spends the
most expensive probes on the most redundant information.

  1. **Coarse scan** (`n_probe` probes, default `8`): steps outward from
     resonance, stopping at the first probe at or below the floor. This
     keeps the linear scan's safety property -- the search never jumps
     past an unexamined stretch of ω.
  2. **Refinement** (`n_refine` bisections, default `3`): halves *only*
     the one coarse interval now known to bracket the crossing.

Net effect on the run above: `~7` probes instead of `12`, while *improving*
the located cutoff's resolution from `0.039` to `0.024` (coarse step
`(ω_cutoff-|m|Ωs)/n_probe`, halved `n_refine` times). Raise `n_probe` for
a safer coarse sweep, `n_refine` for a tighter cutoff; both cost one probe
each.

**Why not bisection outright** (as `find_threshold_dichotomy` does for the
critical plunge): α(ω) is *not* monotonic here. It genuinely crosses zero
-- observed at `l=2, m=1`, where |α| dipped to `1.036e-9` and then climbed
back through `1.164e-8`, `2.213e-8`, `3.215e-8` -- so a global bisection
can latch onto the wrong side of a dip and truncate real signal. The
coarse scan bounds that risk to a single interval, and the refinement
partially self-corrects within it: if the below-floor reading was a dip,
the bisection finds active values inside the bracket and walks `left` back
toward it rather than accepting a spuriously early cutoff.

Probes use a *single* `BigFloat` rung at `precision=probe_precision`
(`extended_precision_retry=true, start_precision=max_precision=
probe_precision`), not plain `Float64` -- an earlier version used
`extended_precision_retry=false` here, which is a real correctness bug,
not just a speed/accuracy trade-off: far from resonance, `I1`/`I2` (the
`sr=±1` branch integrals -- see `_integrate_alpha_branches` in
`AlphaHomoclinic.jl`) cancel far beyond Float64's ~16 digits (confirmed
down to ~22-23 decimal digits of cancellation for one case), so a plain
`Float64` evaluation does not converge to the true, much smaller α(ω) at
all -- it converges to a *cancellation noise floor* dictated by Float64
rounding error in `I1 - (-I2)`, typically `~1e-7`-`1e-8` here, which does
not keep shrinking as `|ω|` grows past resonance the way the true α(ω)
does. With `extended_precision_retry=false`, `compute_fn` has no way to
signal this and just returns the untrustworthy noise-floor value directly
-- so for any `order_of_magnitude` below that floor (the common case), the
probe *never* reads as "zero" and `find_threshold` always returns `±Inf`,
silently keeping the *entire* `[-ω_cutoff, ω_cutoff]` grid "active"
regardless of how negligible α(ω) truly becomes.

Probes with a *single* `BigFloat` rung at `precision=probe_precision`
(`extended_precision_retry=true, start_precision=max_precision=
probe_precision`), not plain `Float64` -- an earlier version used
`extended_precision_retry=false` here, which is a real correctness bug,
not just a speed/accuracy trade-off: far from resonance, `I1`/`I2` (the
`sr=±1` branch integrals -- see `_integrate_alpha_branches` in
`AlphaHomoclinic.jl`) cancel far beyond Float64's ~16 digits (confirmed
down to ~22-23 decimal digits of cancellation for one case), so a plain
`Float64` evaluation does not converge to the true, much smaller α(ω) at
all -- it converges to a *cancellation noise floor* dictated by Float64
rounding error in `I1 - (-I2)`, typically `~1e-7`-`1e-8` here, which does
not keep shrinking as `|ω|` grows past resonance the way the true α(ω)
does (confirmed against exact reference values: α(ω) for
`l=2,m=2,e=1/10` is genuinely `~1e-15` by `ω=-1/10` and `~1e-8` by
`ω=1/4`, while a `Float64`-only probe plateaus around `~1e-7` for *all*
`|ω| ≳ 0.25`, never dropping further). With `extended_precision_retry=
false`, `compute_fn` has no way to signal this and just returns the
untrustworthy noise-floor value directly -- so for any `order_of_magnitude`
below that floor (the common case), the probe *never* reads as "zero" and
`find_threshold` always returns `±Inf`, silently keeping the *entire*
`[-ω_cutoff, ω_cutoff]` grid "active" regardless of how negligible α(ω)
truly becomes. A single `BigFloat` rung resolves this: `precision=30`
alone was independently confirmed accurate to 3-12 significant digits
(worst case to best case) against exact references at `|α|` down to
`~1e-15`, comfortably below any noise floor that matters for a sane
`order_of_magnitude`.

That accuracy is what makes each probe *slow*: it is a full
extended-precision α(ω) evaluation. The two-phase strategy above keeps
their number down; the two options below, both on by default, make what
remains visible and parallel:

  * `verbose=true` prints one line per probe -- its ω, the |α| found
    there, the floor it is being compared against, and how long it took --
    plus a header and a closing summary. A search that is working looks
    like |α| shrinking steadily toward the floor; this is what makes a
    multi-minute search legible rather than an unexplained silence.
    Everything is `flush`ed immediately, so it stays legible when
    redirected to a log file.
  * `threaded=true` evaluates probes in concurrent batches of
    `Threads.nthreads()` (see `_probe_batch`; automatically sequential
    when Julia was started without extra threads, so this default is safe
    either way). **The returned cutoff is unchanged** -- batches are
    consumed in order and the lowest-index below-floor probe wins, exactly
    as a sequential scan would resolve it. Start Julia with `-t auto` (or
    `JULIA_NUM_THREADS`) to actually get the speedup; it applies to this
    search only, which runs on the master process while any `Distributed`
    workers sit idle, so it does not contend with the grid computation's
    own `pmap` parallelism.
"""
function find_threshold(compute_fn, l, m, rs, sign_ω::Integer, invW, order_of_magnitude::Real, ω_cutoff::Real;
    n_probe::Integer=8, n_refine::Integer=2, probe_precision::Integer=30, verbose::Bool=true, threaded::Bool=true)
    Ωs_shifted = abs(m) * Omega_p(rs, rs)

    # ω_cutoff at or inside resonance leaves no room to probe beyond it
    # (the naive probe_table below would have its start past its stop,
    # an empty/reversed range that errors rather than iterating zero
    # times) -- the cutoff itself is then the only sane boundary to report.
    ω_cutoff <= Ωs_shifted && return sign_ω * ω_cutoff

    step = (ω_cutoff - Ωs_shifted) / n_probe

    probe_table = sign_ω > 0 ?
                  collect((Ωs_shifted + Ωs_shifted / n_probe):step:ω_cutoff) :
                  reverse(collect(-ω_cutoff:step:-Ωs_shifted))

    tag = string("[threshold l=", l, " m=", m, " ", sign_ω > 0 ? "+" : "-", "]")
    n = length(probe_table)
    probe = _threshold_probe(compute_fn, l, m, rs, invW, probe_precision)
    below_floor(v) = abs(v) <= order_of_magnitude
    batch = (threaded && Threads.nthreads() > 1) ? Threads.nthreads() : 1

    if verbose
        println(_threshold_header(tag, "coarse scan", l, m, n,
            first(probe_table), last(probe_table), order_of_magnitude, probe_precision, threaded))
        flush(stdout)
    end

    t_start = time()
    evaluated = 0
    idx = 1
    watch = _PlateauWatch()
    crossed = 0
    while idx <= n && crossed == 0
        hi = min(idx + batch - 1, n)
        results = _probe_batch(probe, view(probe_table, idx:hi), threaded)
        evaluated += length(results)

        for (k, (val, secs)) in enumerate(results)
            j = idx + k - 1
            ω = probe_table[j]
            if verbose
                println(_probe_line(tag, j, n, ω, val, order_of_magnitude, secs))
                flush(stdout)
                _check_plateau!(watch, tag, abs(val), order_of_magnitude, probe_precision)
            end
            if below_floor(val)
                crossed = j
                break
            end
        end
        idx = hi + 1
    end

    if crossed > 0
        # Bisect only inside the one coarse interval that brackets the
        # crossing: `left` was measured active, `right` below floor.
        left = crossed > 1 ? probe_table[crossed-1] : sign_ω * Ωs_shifted
        right = probe_table[crossed]
        if verbose
            speculative = evaluated - crossed
            extra = speculative > 0 ? string(", ", speculative, " speculative discarded") : ""
            println(tag, " bracket found: ω ∈ [", _sig(left), ", ", _sig(right), "]", extra,
                " -- refining: ", n_refine, " round(s) x ", batch, " point(s), narrowing ",
                (batch + 1)^n_refine, "x")
            flush(stdout)
        end
        # Refinement is n-ary, not bisection: each round places `batch`
        # equally-spaced interior points and evaluates them in one parallel
        # batch, narrowing the bracket by `batch+1` for the wall-clock cost
        # of a single probe. Bisection would narrow by 2 per *sequential*
        # probe -- measured on `l=5, m=5, e=3/10`, three such probes cost
        # `173s` of pure serial time and were the dominant cost of the whole
        # search, outweighing the saving from the coarse phase. With one
        # thread this degrades to exactly bisection.
        for k in 1:n_refine
            interior = [left + (right - left) * i / (batch + 1) for i in 1:batch]
            results = _probe_batch(probe, interior, threaded)
            hit = 0
            for (i, (val, secs)) in enumerate(results)
                if verbose
                    println(_probe_line(tag, string("refine ", k, ".", i), nothing, interior[i],
                        val, order_of_magnitude, secs))
                    flush(stdout)
                end
                if hit == 0 && below_floor(val)
                    hit = i
                end
            end
            if hit == 0
                left = interior[end]
            else
                right = interior[hit]
                left = hit > 1 ? interior[hit-1] : left
            end
        end
        if verbose
            println(tag, " done: cutoff ω=", _sig(right), " after ", crossed, " coarse + ",
                n_refine * batch, " refinement probe(s), ", round(time() - t_start; digits=1), "s total")
            flush(stdout)
        end
        return right
    end

    if verbose
        println(tag, " done: no probe fell below the floor in ", n, " probe(s) -- cutoff unbounded (±Inf), ",
            round(time() - t_start; digits=1), "s total")
        flush(stdout)
    end
    return sign_ω * Inf
end

"""
    find_threshold_dichotomy(compute_fn, l, m, rs, sign_ω, invW, order_of_magnitude, ω_cutoff;
                             tol=1//10, probe_precision=30, verbose=true, threaded=true)

Coarse-walk-then-bisection cutoff search, used for the critical-plunge
pipeline (`Pipeline/RunCriticalPlunge.jl`) in place of `find_threshold`'s
linear scan -- faster there because it does not need to probe every
`n_probe`-th frequency across the whole range, only enough points to
bracket the threshold and then halve that bracket down to `tol`.
Deliberately *not* used for the homoclinic pipeline, which keeps
`find_threshold`: this search assumes α(ω) transitions monotonically from
"active" to "below the noise floor" as `|ω|` grows past resonance, once
past the first probed point -- true for the critical-plunge integral (a
single, smooth integrand over the bounded domain `[2M, rs]`, see
`AlphaCriticalPlunge.jl`), but not safely assumed for the homoclinic
integral, whose near-`rs` and near-apoapsis log/algebraic features make it
more prone to a transient near-zero crossing that would make a bisection
search latch onto the wrong bracket.

Coarse phase: starting one full ω unit past resonance (`|m|Ωs + 1`), steps
toward `ω_cutoff` in fixed increments of `3/4`, looking for the first step
from active to below-floor. Bisection phase: halves that bracket until its
width is `<= tol` (default `1/10`), returning the below-floor endpoint
(mirroring `find_threshold`'s own return convention: the frequency just
past where α(ω) drops below `order_of_magnitude`). Returns `sign_ω * Inf`
if the coarse walk reaches `ω_cutoff` without ever finding a transition.

`compute_fn` must have the signature of `compute_alpha_in_critical_plunge`.
Probes at a single `BigFloat` rung (`probe_precision`, default `30`), not
plain `Float64`, for the same correctness reason documented in
`find_threshold`'s docstring: a plain-`Float64` evaluation converges to a
cancellation noise floor rather than the true (much smaller) α(ω), so it
would never read as below-floor and the search would never terminate short
of `ω_cutoff`.

`verbose` (default `true`) prints one line per probe plus per-phase
headers -- see `find_threshold`'s docstring for the rationale and format.
`threaded` (default `true`) parallelizes the *coarse walk* only, whose
candidate steps can be enumerated up front and evaluated speculatively in
batches (`_probe_batch`; the first active→below-floor transition still
wins, so the bracket found is identical to the sequential one). The
bisection phase stays sequential by nature -- each midpoint depends on the
previous comparison -- and is also the cheap half (a handful of probes to
reach the default `tol`).

Unlike the reference pipeline's own `findThresholddicho`, probe calls here
are not individually time-boxed (`TimeConstrained` in the original):
`compute_fn`'s own `max_precision` already bounds worst-case per-call cost.
"""
function find_threshold_dichotomy(compute_fn, l, m, rs, sign_ω::Integer, invW, order_of_magnitude::Real, ω_cutoff::Real;
    tol::Real=1 // 10, probe_precision::Integer=30, verbose::Bool=true, threaded::Bool=true)
    probe = _threshold_probe(compute_fn, l, m, rs, invW, probe_precision)
    below_floor(v) = abs(v) <= order_of_magnitude

    w0 = abs(m) * Omega_p(rs, rs) + 1
    start = sign_ω > 0 ? w0 : -w0
    ω_end = sign_ω * ω_cutoff
    step = sign_ω

    tag = string("[threshold l=", l, " m=", m, " ", sign_ω > 0 ? "+" : "-", "]")

    # Enumerate the whole coarse walk up front so it can be probed in
    # speculative batches; sequentially, this is the same sequence of
    # candidate points the walk would visit one at a time.
    walk = [start]
    cur = start
    while step * (ω_end - cur) > 0
        cur = step > 0 ? min(cur + 3 // 4, ω_end) : max(cur - 3 // 4, ω_end)
        push!(walk, cur)
    end

    nwalk = length(walk)
    batch = (threaded && Threads.nthreads() > 1) ? Threads.nthreads() : 1

    if verbose
        println(_threshold_header(tag, "dichotomy search (coarse walk)", l, m, nwalk,
            first(walk), last(walk), order_of_magnitude, probe_precision, threaded))
        flush(stdout)
    end

    t_start = time()
    values = Vector{Any}(undef, nwalk)
    transition = 0
    idx = 1
    watch = _PlateauWatch()
    while idx <= nwalk && transition == 0
        hi = min(idx + batch - 1, nwalk)
        results = _probe_batch(probe, view(walk, idx:hi), threaded)

        for (k, (val, secs)) in enumerate(results)
            j = idx + k - 1
            values[j] = val
            if verbose
                println(_probe_line(tag, j, nwalk, walk[j], val, order_of_magnitude, secs))
                flush(stdout)
                _check_plateau!(watch, tag, abs(val), order_of_magnitude, probe_precision)
            end
            if j > 1 && !below_floor(values[j-1]) && below_floor(val)
                transition = j
                break
            end
        end
        idx = hi + 1
    end

    if transition == 0
        if verbose
            println(tag, " done: coarse walk found no active→below-floor transition -- cutoff unbounded (±Inf), ",
                round(time() - t_start; digits=1), "s total")
            flush(stdout)
        end
        return sign_ω * Inf
    end

    left, right = walk[transition-1], walk[transition]
    if verbose
        println(tag, " bracket found: ω ∈ [", _sig(left), ", ", _sig(right),
            "], bisecting to tol=", _sig(tol), " (sequential)")
        flush(stdout)
    end

    nbisect = 0
    while abs(right - left) > tol
        mid = (left + right) / 2
        t0 = time()
        val = probe(mid)
        nbisect += 1
        if verbose
            println(_probe_line(tag, string("bisect ", nbisect), nothing, mid, val, order_of_magnitude, time() - t0))
            flush(stdout)
        end
        if below_floor(val)
            right = mid
        else
            left = mid
        end
    end

    if verbose
        println(tag, " done: cutoff ω=", _sig(right), " after ", transition, " walk + ", nbisect,
            " bisection probe(s), ", round(time() - t_start; digits=1), "s total")
        flush(stdout)
    end
    return right
end
