"""
NOTE: `_integrate_alpha_branches` in `AlphaHomoclinic.jl` no longer calls
`levin_integrate_global_adaptive` -- it was superseded there by plain
`quadgk` (`QuadGK.jl`) on the combined (non-amplitude/phase-split)
integrand, which direct testing found resolves the near-`rs` region
(including right up to the literal boundary `r = rs`, where the phase
diverges) just as well, without needing this module's machinery at all.
Kept as an alternative/reference implementation, not because it was found
more accurate or faster -- see the IMPORTANT note in `AlphaHomoclinic.jl`'s
module docstring for what actually mattered (input precision).

Globally-adaptive, error-driven variant of the Levin collocation method in
`LevinOscillatory.jl`, kept in a separate module so the original
(uniform-bisection) implementation remains available as a fallback.

Motivation (found while chasing a systematic, order-of-magnitude
discrepancy for α(ω) far from resonance): `levin_integrate_adaptive` in
`LevinOscillatory.jl` bisects its interval *uniformly* -- at recursion
depth `d`, every sub-panel has the same width `(b-a)/2^d`, regardless of
where the integrand is actually hard to resolve. For the α(ω) integrand
near the periapsis `r = rs`, the phase `phase(r) = ω·tp(r,rs,sr) -
m·φp(r,rs,sr)` diverges *logarithmically* as `r → rs`, so `phase'(r)`
diverges too -- the difficulty is concentrated at one edge of the Levin
sub-interval `[rs, gap]`, not spread uniformly across it. Uniform
bisection wastes almost all of its refinement budget on the well-behaved
half of the interval while under-resolving the one panel that actually
needs it; pushing `N`/`Nmax`/`maxdepth` higher to compensate was confirmed
(by direct testing) to become prohibitively slow long before it converges.

This module instead does *worst-first* (globally adaptive) refinement:
it keeps a working set of panels, each with its own value and error
estimate, and repeatedly splits whichever panel currently has the largest
error -- concentrating effort exactly where `phase'` is largest, letting
panels away from the singular edge stay coarse, rather than a fixed-depth
uniform bisection scheme.
"""

"""
    _levin_panel(amplitude, phase, dphase, a, b; tol, N0, Nmax, zero_at_a, zero_at_b)

Value and error estimate for one panel `[a, b]`: `whole` is the panel's own
(internally N-doubled) Levin estimate, `split` is the sum of its two
half-panel estimates (generally more accurate -- this is the value
actually returned once a panel is accepted), and `err = |whole - split|`.

`err` is forced to `+Inf` whenever `whole`, `left`, or `right` did not
themselves converge within `Nmax` (see `levin_integrate` in
`LevinOscillatory.jl`, which now reports this): two under-resolved
estimates can plateau at a similar-looking-but-wrong value purely because
both hit the same `Nmax` ceiling, which must never be mistaken for a
small error -- this exact false-convergence failure mode is what motivated
both this module and the `converged` flag it relies on.

`zero_at_a`/`zero_at_b` are forwarded to `levin_collocate` (via
`levin_integrate`) *only* for the edge(s) of `[a, b]` that coincide with
the panel's own `a`/`b` -- the midpoint split is always an ordinary point.
"""
function _levin_panel(amplitude, phase, dphase, a, b; tol, N0::Integer, Nmax::Integer,
    zero_at_a::Bool=false, zero_at_b::Bool=false)
    whole, whole_ok = levin_integrate(amplitude, phase, dphase, a, b; tol=tol, N0=N0, Nmax=Nmax,
        zero_at_a=zero_at_a, zero_at_b=zero_at_b)
    mid = (a + b) / 2
    left, left_ok = levin_integrate(amplitude, phase, dphase, a, mid; tol=tol, N0=N0, Nmax=Nmax, zero_at_a=zero_at_a)
    right, right_ok = levin_integrate(amplitude, phase, dphase, mid, b; tol=tol, N0=N0, Nmax=Nmax, zero_at_b=zero_at_b)
    split = left + right
    err = (whole_ok && left_ok && right_ok) ? abs(whole - split) : oftype(abs(whole - split), Inf)
    return split, err
end

"""
    levin_integrate_global_adaptive(amplitude, phase, dphase, a, b;
        tol=1e-10, N=24, Nmax=200, max_panels=4000, zero_at_a=false, zero_at_b=false)

Worst-first globally-adaptive Levin quadrature of `∫_a^b amplitude(x)
exp(i phase(x)) dx`. Starts from the single panel `[a, b]`; at each step,
splits the panel with the largest current error estimate (see
`_levin_panel`) into two halves, each independently re-evaluated, until
the sum of all panel error estimates drops below `tol` (relative to the
running total value) or `max_panels` panels have been created (a safety
cap, not expected to bind in practice -- reaching it signals the
integrand needs a genuinely higher `Nmax` per panel, not just more
panels).

`N`/`Nmax` are the same per-panel Chebyshev-degree knobs as
`levin_integrate`/`levin_integrate_adaptive` in `LevinOscillatory.jl`.

`zero_at_a`/`zero_at_b` (see `levin_collocate`) declare that the boundary
term at the true edge `a` (respectively `b`) of the *original* domain is
analytically zero rather than numerically evaluated -- e.g. the periapsis
`r = rs` of the homoclinic orbit, where the phase diverges logarithmically
but the Levin antiderivative envelope vanishes fast enough that the
boundary contribution is exactly `0` in the limit (see
`AlphaHomoclinic.jl`). This lets the *literal* domain edge be passed as
`a`/`b` -- no inward `ε`-offset truncation needed, since the integral is
analytically convergent there. As panels are split, this flag only ever
propagates to the child that still touches the true original edge; the
newly created interior split point is always ordinary.
"""
function levin_integrate_global_adaptive(amplitude, phase, dphase, a, b;
    tol=1e-10, N::Integer=24, Nmax::Integer=200, max_panels::Integer=4000,
    zero_at_a::Bool=false, zero_at_b::Bool=false)

    value0, err0 = _levin_panel(amplitude, phase, dphase, a, b; tol=tol, N0=N, Nmax=Nmax,
        zero_at_a=zero_at_a, zero_at_b=zero_at_b)
    panels = [(a=a, b=b, value=value0, err=err0, zero_at_a=zero_at_a, zero_at_b=zero_at_b)]

    while length(panels) < max_panels
        total_value = sum(p.value for p in panels)
        total_err = sum(p.err for p in panels)
        total_err <= tol * max(abs(total_value), 1e-300) && break

        _, worst_idx = findmax(p -> p.err, panels)
        worst = panels[worst_idx]
        deleteat!(panels, worst_idx)

        mid = (worst.a + worst.b) / 2
        v1, e1 = _levin_panel(amplitude, phase, dphase, worst.a, mid; tol=tol, N0=N, Nmax=Nmax, zero_at_a=worst.zero_at_a)
        v2, e2 = _levin_panel(amplitude, phase, dphase, mid, worst.b; tol=tol, N0=N, Nmax=Nmax, zero_at_b=worst.zero_at_b)
        push!(panels, (a=worst.a, b=mid, value=v1, err=e1, zero_at_a=worst.zero_at_a, zero_at_b=false))
        push!(panels, (a=mid, b=worst.b, value=v2, err=e2, zero_at_a=false, zero_at_b=worst.zero_at_b))
    end

    return sum(p.value for p in panels)
end

"""
    levin_integrate_global_adaptive(amplitude, phase, a, b; kwargs...)

Convenience method computing `dphase` by automatic differentiation when an
analytic derivative of `phase` is not supplied.
"""
function levin_integrate_global_adaptive(amplitude, phase, a, b; kwargs...)
    dphase(x) = ForwardDiff.derivative(phase, x)
    return levin_integrate_global_adaptive(amplitude, phase, dphase, a, b; kwargs...)
end
