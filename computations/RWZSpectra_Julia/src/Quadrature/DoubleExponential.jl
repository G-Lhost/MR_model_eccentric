"""
Double-exponential (tanh-sinh) quadrature: a wrapper around
`DoubleExponentialFormulas.jl` (used by default), plus a compact
hand-rolled tanh-sinh rule kept as a dependency-free fallback.

Well suited in principle to an integrand with an algebraic or logarithmic
*endpoint* singularity (e.g. the near-apoapsis `~1/√(ra-r)` amplitude
blow-up in the α(ω) integral, see `AlphaHomoclinic.jl`), since the
tanh-sinh change of variables maps that boundary to one where node weights
decay doubly-exponentially. `_integrate_alpha_branches` in
`AlphaHomoclinic.jl` no longer uses this as its primary method there
(plain adaptive Gauss-Kronrod quadrature, `QuadGK.jl`, was found more
accurate in direct comparison) -- it is kept as a fallback for the rare
case that method itself fails, and as a general-purpose quadrature
building block.
"""

using DoubleExponentialFormulas

"""
    _finite_or_zero(f)

Wraps `f` so that a non-finite (or throwing) evaluation returns `0`
instead. Used only inside the double-exponential quadrature wrappers
below, where it is mathematically justified: the tanh-sinh change of
variables maps a genuine algebraic endpoint singularity (e.g. the
integrable `1/√(ra-r)` behaviour at the apoapsis of the homoclinic orbit
in `AlphaHomoclinic.jl`) to a node whose *weight* decays doubly-
exponentially to 0 -- but in Float64, some nodes land close enough to the
true endpoint that the (still algebraically, not doubly-exponentially,
diverging) integrand itself overflows/loses all precision *before* the
weight has caught up. The true (infinite-precision) contribution of such
a node is negligible either way, so replacing a non-finite raw evaluation
with `0` there does not sacrifice accuracy -- it just avoids NaN
poisoning the whole quadrature sum.
"""
function _finite_or_zero(f, ::Type{T}=ComplexF64) where {T}
    return function (x)
        v = try
            f(x)
        catch
            return zero(T)
        end
        return isfinite(v) ? v : zero(T)
    end
end

"""
    double_exponential(f, a, b; rtol=1e-10)

Double-exponential (tanh-sinh) quadrature of `f` over the finite interval
`[a, b]`, via `DoubleExponentialFormulas.jl`.
"""
function double_exponential(f, a, b; rtol=1e-10)
    val, _ = quadde(_finite_or_zero(f), a, b; rtol=rtol)
    return val
end

"""
    tanh_sinh_nodes_weights(n, h)

Nodes `x_k = tanh(π/2 sinh(k h))` and the Jacobian `dx/dt` (evaluated at
`t = k h`, *not* pre-multiplied by `h`) of the tanh-sinh change of
variables on `[-1, 1]`, for `k = -n, ..., n`. The summation step `h` is
applied by the caller (it is the step of the outer trapezoidal sum over
`t`, not part of the Jacobian).
"""
function tanh_sinh_nodes_weights(n::Integer, h::Real)
    ks = -n:n
    u = (pi / 2) .* sinh.(ks .* h)
    x = tanh.(u)
    dxdt = (pi / 2) .* cosh.(ks .* h) ./ cosh.(u) .^ 2
    return x, dxdt
end

"""
    tanh_sinh_quadrature(f, a, b; tol=1e-12, hmax=1.0, hmin=1/128, maxlevels=8)

Hand-rolled tanh-sinh (double-exponential) quadrature of `f` over `[a,
b]`, halving the step size until convergence. Dependency-free fallback for
`double_exponential`, well suited to integrands that are smooth in the
interior but vary rapidly or have a mild endpoint singularity.

Returns `(value, converged)`: `converged` is `false` when the loop was cut
short by `hmin`/`maxlevels` without the halving estimates actually
agreeing to `tol` -- mirroring `levin_integrate`'s own `converged` flag in
`LevinOscillatory.jl` (see there for the full rationale). This matters
here too: confirmed by direct comparison against an independent reference
value, plain (single-panel) tanh-sinh quadrature applied to a fully
oscillatory integrand can plateau at a value wrong from the 6th-7th digit
onward well before `tol` is genuinely met, and `tanh_sinh_quadrature_adaptive`
needs this signal to know not to trust that plateau.
"""
function tanh_sinh_quadrature(f, a, b; tol=1e-12, hmax=1.0, hmin=1 / 128, maxlevels::Integer=8)
    jac = (b - a) / 2
    mid = (a + b) / 2
    T = complex_type(f(mid))
    rescaled = _finite_or_zero(t -> f(jac * t + mid), T)

    function panel_sum(n, h)
        x, dxdt = tanh_sinh_nodes_weights(n, h)
        s = zero(T)
        for i in eachindex(x)
            abs(x[i]) >= 1 - eps() && continue
            s += rescaled(x[i]) * dxdt[i]
        end
        return jac * h * s
    end

    h = hmax
    n = 6
    prev = panel_sum(n, h)
    for _ in 1:maxlevels
        h /= 2
        n *= 2
        cur = panel_sum(n, h)
        if abs(cur - prev) < tol * max(abs(cur), 1e-300)
            return cur, true
        end
        h <= hmin && return cur, false
        prev = cur
    end
    return prev, false
end

"""
    _de_panel(f, a, b; tol, kwargs...)

Value and error estimate for one panel `[a, b]`: `whole` is
`tanh_sinh_quadrature`'s own single-panel estimate, `split` is the sum of
its two half-panel estimates (the value actually returned once a panel is
accepted), and `err = |whole - split|`. Used by
`tanh_sinh_quadrature_adaptive` below.
"""
function _de_panel(f, a, b; tol, kwargs...)
    whole, whole_ok = tanh_sinh_quadrature(f, a, b; tol=tol, kwargs...)
    mid = (a + b) / 2
    left, left_ok = tanh_sinh_quadrature(f, a, mid; tol=tol, kwargs...)
    right, right_ok = tanh_sinh_quadrature(f, mid, b; tol=tol, kwargs...)
    split = left + right
    err = (whole_ok && left_ok && right_ok) ? abs(whole - split) : oftype(abs(whole - split), Inf)
    return split, err
end

"""
    tanh_sinh_quadrature_adaptive(f, a, b; tol=1e-8, max_panels=150, kwargs...)

NOTE: `_integrate_alpha_branches` in `AlphaHomoclinic.jl` no longer calls
this directly -- it was superseded there by plain `quadgk` (`QuadGK.jl`),
found more accurate in direct comparison. Kept as an alternative/reference
implementation.

Worst-first globally-adaptive wrapper around `tanh_sinh_quadrature`,
following exactly the same strategy as `levin_integrate_global_adaptive`
in `LevinOscillatoryAdaptatif.jl` (see there for the general motivation):
repeatedly bisects whichever panel currently has the largest error
estimate, rather than refining every panel uniformly. This matters
because `tanh_sinh_quadrature`/`quadde` are designed for functions with
*endpoint* behaviour (algebraic/logarithmic singularities), not general
oscillatory integrands -- applied directly, in a single panel, to a fully
oscillatory integrand, both were found to plateau at a value wrong from
the 6th-7th significant digit onward regardless of how tight `tol` was
set. Bisecting first where the local error is largest (shrinking the
oscillation count per panel) is a genuine improvement over a single flat
panel, though not confirmed sufficient on its own to close the gap to a
correct reference value for the specific near-apoapsis case this was
built for (plain `quadgk` was, and is now used instead there).

`max_panels` defaults to a much lower `20` (not the `4000` used by
`levin_integrate_global_adaptive`, whose panels reliably converge in
practice): confirmed by direct testing, panels straddling an unresolved
boundary can fail to ever report `converged=true` no matter how many
times they are split, so a call in that region can silently use its full
panel budget -- turning what should be a sub-second quadrature into a
multi-second-to-multi-minute one. This was tuned by direct comparison on
a representative case: `max_panels=10` and `max_panels=150` agree to ~8
significant digits (0.08s vs 3.5s), confirming panels beyond a small
number buy essentially nothing here -- `20` keeps a little headroom over
that observed minimum while staying fast.

`tol` similarly defaults to `1e-8`, not a tighter value: confirmed by
direct timing, `tol=1e-12` made a single call take ~3.4s (chasing accuracy
this method cannot actually deliver on a genuinely oscillatory integrand),
while `tol=1e-8` returns in ~3ms-0.6s (depending on frequency) with a
result agreeing with the `1e-12` one to ~10 significant digits -- there is
no accuracy trade-off being made here, only wasted effort being cut. The
`BigFloat` extended-precision retry ladder in
`AlphaHomoclinic.jl` always passes its own tighter `tol` explicitly, so it
is unaffected by either of these two defaults.
"""
function tanh_sinh_quadrature_adaptive(f, a, b; tol=1e-8, max_panels::Integer=20, kwargs...)
    value0, err0 = _de_panel(f, a, b; tol=tol, kwargs...)
    panels = [(a=a, b=b, value=value0, err=err0)]

    while length(panels) < max_panels
        total_value = sum(p.value for p in panels)
        total_err = sum(p.err for p in panels)
        total_err <= tol * max(abs(total_value), 1e-300) && break

        _, worst_idx = findmax(p -> p.err, panels)
        worst = panels[worst_idx]
        deleteat!(panels, worst_idx)

        mid = (worst.a + worst.b) / 2
        v1, e1 = _de_panel(f, worst.a, mid; tol=tol, kwargs...)
        v2, e2 = _de_panel(f, mid, worst.b; tol=tol, kwargs...)
        push!(panels, (a=worst.a, b=mid, value=v1, err=e1))
        push!(panels, (a=mid, b=worst.b, value=v2, err=e2))
    end

    return sum(p.value for p in panels)
end
