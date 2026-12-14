"""
Levin collocation method for integrals of the form

    ∫_a^b amplitude(x) exp(i phase(x)) dx

where `amplitude` varies slowly compared to `exp(i phase(x))`. Well suited
near the boundaries of the r-integration domain, where the physical phase
(built from the coordinate time and azimuthal angle along the geodesic)
grows without bound as the particle approaches the unstable circular
orbit -- an integral no fixed-order or plain adaptive quadrature rule can
resolve efficiently.

No actively-maintained Julia package implements this (`OscillatoryIntegrals.jl`
is unmaintained and cannot even be installed on current Julia: its
dependency chain via `ApproxFun`/`BinaryProvider` fails to resolve on
Julia 1.10+), so this is a from-scratch implementation of the classical
Levin collocation method, on a Chebyshev basis for numerical stability.

Method: seek p(x) (expanded on Chebyshev polynomials over [a,b]) solving
the ODE p'(x) + i phase'(x) p(x) = amplitude(x) by collocation at
Chebyshev-Gauss-Lobatto points; then

    ∫_a^b amplitude(x) e^{i phase(x)} dx = p(b) e^{i phase(b)} - p(a) e^{i phase(a)}.
"""

using ForwardDiff
using LinearAlgebra

"""
    chebyshev_T_dT(k, t)

Value and derivative of the Chebyshev polynomial T_k at `t ∈ [-1, 1]`,
with closed-form limits at the endpoints (where the `acos`-based formula
is a removable 0/0 singularity).
"""
function chebyshev_T_dT(k::Integer, t::Real)
    if t >= 1 - 1e-13
        return 1.0, float(k^2)
    elseif t <= -1 + 1e-13
        return (iseven(k) ? 1.0 : -1.0), (isodd(k) ? float(k^2) : -float(k^2))
    else
        θ = acos(t)
        s = sin(θ)
        return cos(k * θ), k * sin(k * θ) / s
    end
end

"""
    chebyshev_gauss_points(n)

Chebyshev-Gauss points on `(-1, 1)` (`n` points, *excluding* both
endpoints -- the roots of `T_n`), used by the Levin collocation method
below. Unlike the Chebyshev-Gauss-*Lobatto* points used for
Clenshaw-Curtis (`chebyshev_lobatto_points` in `ClassicalRules.jl`), these
never touch `a`/`b`: the α(ω) integrand this method is built for has a
removable (0/0) singularity exactly at the near boundary `r = rs`, and
collocating exactly there would divide by zero.
"""
chebyshev_gauss_points(n::Integer) = [cos((2k - 1) * pi / (2n)) for k in 1:n]

"""
    levin_collocate(amplitude, phase, dphase, a, b, N; zero_at_a=false, zero_at_b=false)

Single-panel Levin collocation estimate of `∫_a^b amplitude(x)
exp(i phase(x)) dx` using `N` Chebyshev-Gauss collocation points over
`(a, b)` (endpoints excluded -- see `chebyshev_gauss_points`). `dphase`
must be the derivative of `phase`.

`zero_at_a`/`zero_at_b` (default `false`) declare that the boundary term
`p(a) exp(i phase(a))` (respectively at `b`) is *analytically* zero and
should not be evaluated numerically. This is for genuine endpoints where
`phase` itself diverges (so `cis(phase(a))` is not just hard to evaluate,
it is mathematically undefined pointwise) but the true limit of the
*product* `p(x) exp(i phase(x))` is exactly `0` -- e.g. the periapsis
`r = rs` of the homoclinic orbit, where the coordinate-time phase diverges
logarithmically while `p(r) → 0` fast enough (see
`AlphaHomoclinic.jl`/`_integrate_alpha_branches`) that the boundary
contribution vanishes in the limit. Using this instead of numerically
approximating the limit (e.g. by starting the domain a small `ε` inside
the true endpoint) integrates the *literal* mathematical domain with no
truncation, as the integral is analytically convergent there.
"""
function levin_collocate(amplitude, phase, dphase, a, b, N::Integer; zero_at_a::Bool=false, zero_at_b::Bool=false)
    N >= 2 || throw(ArgumentError("N must be >= 2, got $N"))
    t = chebyshev_gauss_points(N)
    jac = (b - a) / 2
    mid = (a + b) / 2
    r = jac .* t .+ mid

    rhs1 = amplitude(r[1])
    T = complex_type(rhs1)
    A = Matrix{T}(undef, N, N)
    rhs = Vector{T}(undef, N)
    rhs[1] = rhs1
    for j in 1:N
        j > 1 && (rhs[j] = amplitude(r[j]))
        dph = dphase(r[j])
        for k in 0:(N-1)
            Tk, dTk = chebyshev_T_dT(k, t[j])
            A[j, k+1] = dTk / jac + im * dph * Tk
        end
    end

    c = A \ rhs

    boundary_b = zero_at_b ? zero(T) : begin
        pb = sum(c[k+1] * chebyshev_T_dT(k, 1.0)[1] for k in 0:(N-1))
        pb * cis(phase(b))
    end
    boundary_a = zero_at_a ? zero(T) : begin
        pa = sum(c[k+1] * chebyshev_T_dT(k, -1.0)[1] for k in 0:(N-1))
        pa * cis(phase(a))
    end

    return boundary_b - boundary_a
end

"""
    levin_integrate(amplitude, phase, dphase, a, b; tol=1e-10, N0=24, Nmax=160)

Single-panel Levin quadrature, doubling the number of collocation points
until successive estimates agree to `tol` (or `Nmax` is reached). Returns
`(value, converged)`: `converged` is `false` when the loop was cut short by
`Nmax` without the doubling estimates actually agreeing to `tol` -- callers
(`levin_integrate_adaptive`) must not treat that `value` as trustworthy
just because it happens to *look* stable, since Chebyshev collocation
error can plateau at a consistent-looking-but-wrong value once `Nmax`
under-resolves a highly oscillatory panel (`phase'·(b-a)` large): doubling
past that plateau is exactly what would reveal the true, much smaller,
error, but `Nmax` stops the loop first. See `levin_integrate_adaptive`.

`zero_at_a`/`zero_at_b` are forwarded to `levin_collocate` -- see there.
"""
function levin_integrate(amplitude, phase, dphase, a, b; tol=1e-10, N0::Integer=24, Nmax::Integer=160,
    zero_at_a::Bool=false, zero_at_b::Bool=false)
    N = N0
    prev = levin_collocate(amplitude, phase, dphase, a, b, N; zero_at_a=zero_at_a, zero_at_b=zero_at_b)
    while N < Nmax
        N2 = min(2N, Nmax)
        cur = levin_collocate(amplitude, phase, dphase, a, b, N2; zero_at_a=zero_at_a, zero_at_b=zero_at_b)
        if abs(cur - prev) < tol * max(abs(cur), 1e-300)
            return cur, true
        end
        prev = cur
        N = N2
    end
    return prev, false
end

"""
    levin_integrate_adaptive(amplitude, phase, dphase, a, b; tol=1e-10, N=24, Nmax=160, maxdepth=12)

Globally-adaptive Levin quadrature: bisects `[a, b]` until the whole-panel
and split-panel estimates agree to `tol`. This is the method of choice
right at the integration boundary, where the oscillation frequency
(`|dphase|`) diverges and a single Levin panel is not enough.

Bisection is also forced (regardless of whether `whole` and `split`
numerically agree) whenever any of the three underlying single-panel
`levin_integrate` calls did not itself genuinely converge (hit `Nmax`
instead) -- confirmed by direct testing to be necessary: two
*independently under-resolved* single-panel estimates can plateau at
closely-matching values purely because both are capped by the same `Nmax`,
which would otherwise be accepted as spurious "convergence" on a value
many orders of magnitude away from the true (much smaller) integral. This
matters specifically for the α(ω) pipeline's ability to resolve genuinely
tiny (e.g. `1e-20`-and-below) values: without this check, panels needing
more than `Nmax` points to resolve correctly silently return a
wrong-but-stable-looking plateau value instead of forcing the extra
bisection (which shrinks the per-panel oscillation count `phase'·panel
width` and lets a modest `N` resolve it properly) that would fix it.

`zero_at_a`/`zero_at_b` (see `levin_collocate`) apply only to the true
outer edges of the *original* `[a, b]` domain: on recursion, the left
child inherits `zero_at_a` but never `zero_at_b`, and the right child
inherits `zero_at_b` but never `zero_at_a` -- the midpoint split point is
always a perfectly ordinary point, never the analytically-special one.
"""
function levin_integrate_adaptive(amplitude, phase, dphase, a, b;
    tol=1e-10, N::Integer=24, Nmax::Integer=160, maxdepth::Integer=12, depth::Integer=0,
    zero_at_a::Bool=false, zero_at_b::Bool=false)
    whole, whole_converged = levin_integrate(amplitude, phase, dphase, a, b; tol=tol, N0=N, Nmax=Nmax,
        zero_at_a=zero_at_a, zero_at_b=zero_at_b)
    depth >= maxdepth && return whole

    m = (a + b) / 2
    left, left_converged = levin_integrate(amplitude, phase, dphase, a, m; tol=tol, N0=N, Nmax=Nmax, zero_at_a=zero_at_a)
    right, right_converged = levin_integrate(amplitude, phase, dphase, m, b; tol=tol, N0=N, Nmax=Nmax, zero_at_b=zero_at_b)
    split = left + right

    if whole_converged && left_converged && right_converged && abs(whole - split) < tol * max(abs(split), 1e-300)
        return split
    end

    return levin_integrate_adaptive(amplitude, phase, dphase, a, m; tol=tol / 2, N=N, Nmax=Nmax, maxdepth=maxdepth, depth=depth + 1, zero_at_a=zero_at_a) +
           levin_integrate_adaptive(amplitude, phase, dphase, m, b; tol=tol / 2, N=N, Nmax=Nmax, maxdepth=maxdepth, depth=depth + 1, zero_at_b=zero_at_b)
end

"""
    levin_integrate_adaptive(amplitude, phase, a, b; kwargs...)

Convenience method computing `dphase` by automatic differentiation when an
analytic derivative of `phase` is not supplied.
"""
function levin_integrate_adaptive(amplitude, phase, a, b; kwargs...)
    dphase(x) = ForwardDiff.derivative(phase, x)
    return levin_integrate_adaptive(amplitude, phase, dphase, a, b; kwargs...)
end
