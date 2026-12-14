"""
Small helpers shared by `ReggeWheelerSolver.jl` and `ZerilliSolver.jl`:
turning a Frobenius series (a coefficient vector from
`SeriesExpansions.jl`) into a callable field + derivative, turning an
asymptotic ψ-series into the physical R(r) via the e^{±iω x(r)} phase, and
a thin wrapper around `OrdinaryDiffEq.solve` fixing the algorithm/
tolerances used everywhere in this package.
"""

using OrdinaryDiffEq

"""
    _ode_quiet_verbosity()

The value to pass as `solve`'s `verbose` keyword to silence the solver's
own logging (see `solve_hs_ode` for why silencing it is necessary, not
cosmetic).

Computed once at load time because the spelling is version-dependent:
recent `OrdinaryDiffEq` v7 rejects `verbose=false` outright and wants a
`DEVerbosity(SciMLLogging.None())` object, while older versions only
understand the `Bool`. Probing for the type rather than pinning a version
keeps this working across both.
"""
function _ode_quiet_verbosity()
    if isdefined(OrdinaryDiffEq, :DEVerbosity) && isdefined(OrdinaryDiffEq, :SciMLLogging)
        try
            return OrdinaryDiffEq.DEVerbosity(OrdinaryDiffEq.SciMLLogging.None())
        catch
            return false
        end
    end
    return false
end

const ODE_QUIET_VERBOSITY = _ode_quiet_verbosity()

"""
    _horner(coeffs, z)

Evaluates `Σ_{k=0}^{n-1} coeffs[k+1] z^k` by Horner's rule, i.e. without
ever forming `z^k` explicitly.

Not a micro-optimization -- forming the powers directly is numerically
*wrong* for these series. Asymptotic Frobenius coefficients grow steeply
(for `l=6` at `Double64` tolerance the vector reaches 151 terms with
`|c₁₅₁| ~ 4e256`), and they are paired with a matching radius far out
(`rout ~ 1.4e4`), so a term like `rout^(-150)` is around `1e-627`: far
below the smallest representable magnitude. `Float64` underflows that to
`0.0` and the term silently vanishes, which happens to be the right
answer; `Double64` returns `NaN` instead, poisoning the whole sum and,
through it, the ODE's initial condition -- the observed failure was an
`init_NaN` from the solver at `l=6, m=6` (which then tripped an unrelated
upstream bug while logging the instability, see `solve_hs_ode`). Horner
keeps every partial sum bounded by the largest coefficient, so nothing
over- or underflows, and it is exact in the same arithmetic that produced
`NaN` before.
"""
function _horner(coeffs::AbstractVector, z)
    isempty(coeffs) && return zero(z) * zero(eltype(coeffs))
    acc = coeffs[end] * one(z)
    for i in (lastindex(coeffs)-1):-1:firstindex(coeffs)
        acc = acc * z + coeffs[i]
    end
    return acc
end

"""
    _horner_with_derivative(coeffs, x)

Evaluates `P(x) = Σ_{k=0}^{n-1} coeffs[k+1] x^k` **and** `P'(x)` in one
pass, by synthetic differentiation -- the derivative accumulator is
carried alongside Horner's, so the differentiated coefficients
`(k)·coeffs[k+1]` are never formed as standalone products.

That detail is the whole point, not an optimization. These asymptotic
coefficient vectors reach `|c| ~ 3e306` for small `ω` (the matching radius
grows as `ω → 0`, so the series needs to be carried further), which is
finite but within a factor of ~150 of `Float64`'s ceiling. Multiplying
such a coefficient by its index overflows to `Inf`, which then propagates
into the ODE's initial derivative and aborts the solve -- observed at
`l=5, m=5, ω ≈ 0.22` and `0.15` in `Double64`, where the coefficients
themselves were all finite and only the `(i-1)·cᵢ` products blew up.
Carrying the derivative through the recurrence keeps every intermediate
bounded by the largest coefficient itself, so nothing overflows that the
coefficient vector did not already.
"""
function _horner_with_derivative(coeffs::AbstractVector, x)
    n = length(coeffs)
    T = typeof(zero(eltype(coeffs)) * zero(x))
    n == 0 && return (zero(T), zero(T))
    n == 1 && return (T(coeffs[1]), zero(T))
    val = T(coeffs[end])
    der = zero(T)
    for i in (n-1):-1:1
        der = der * x + val
        val = val * x + coeffs[i]
    end
    return val, der
end

"""
    series_horizon_functions(coeffs, rp)

Builds `ψ(r) = Σ_{k=0}^{n-1} coeffs[k+1] (r-rp)^k` and its derivative from
a Frobenius horizon-series coefficient vector. Both come from
`_horner_with_derivative` (see there, and `_horner`, for why the obvious
term-by-term evaluations are not usable here).
"""
function series_horizon_functions(coeffs::AbstractVector, rp::Real)
    ψ(r) = _horner(coeffs, r - rp)
    dψ(r) = _horner_with_derivative(coeffs, r - rp)[2]
    return ψ, dψ
end

"""
    series_infinity_functions(coeffs)

Builds `ψ(r) = Σ_{k=0}^{n-1} coeffs[k+1] r^{-k}` and its derivative from a
Frobenius infinity-series coefficient vector, in `z = 1/r`.

`dψ/dr` follows from the chain rule: with `P(z)` the polynomial above,
`ψ(r) = P(1/r)` gives `dψ/dr = -z² P'(z)`. `P'` comes from
`_horner_with_derivative` rather than from an explicitly differentiated
coefficient vector -- see there; this is the case where both the naive
power evaluation (`NaN` in `Double64`) and the naive differentiated
coefficients (`Inf` for small `ω`) were observed to fail.
"""
function series_infinity_functions(coeffs::AbstractVector)
    ψ(r) = _horner(coeffs, inv(r))
    function dψ(r)
        z = inv(r)
        return -z^2 * _horner_with_derivative(coeffs, z)[2]
    end
    return ψ, dψ
end

"""
    asymptotic_R_functions(ψ, dψ, ω, branch_sign, rp)

Physical field `R(r) = e^{branch_sign i ω x(r)} ψ(r)` and its derivative,
built from a rescaled (hyperboloidal-slicing) field `ψ` and its
derivative `dψ`. `branch_sign = +1` gives the outgoing-at-infinity form
(used for the "plus"/outgoing series), `-1` the ingoing form.
"""
function asymptotic_R_functions(ψ, dψ, ω, branch_sign::Integer, rp::Real)
    R(r) = cis(branch_sign * ω * tortoise(r)) * ψ(r)
    dR(r) = R(r) * (branch_sign * im * ω * r / (r - rp)) + cis(branch_sign * ω * tortoise(r)) * dψ(r)
    return R, dR
end

"""
    solve_hs_ode(rhs!, u0, rspan; alg=Vern9(), reltol=1e-12, abstol=1e-12, maxiters=10^5)

Solves the hyperboloidal-slicing first-order system `X' = Y, Y' = -pY -
qX` (packed into `rhs!`) over `rspan`.

A composite explicit/implicit stiffness-switching algorithm (the natural
choice for a general boundary-value ODE) has no equivalent that works out
of the box on `Complex`-valued state here: the implicit half of such a
scheme, e.g. Julia's `AutoTsit5(Rosenbrock23())`, needs a Jacobian and by
default gets it via `ForwardDiff`, which requires *real*-valued outputs
and therefore rejects our `Vector{ComplexF64}` state outright. There is
also no real need for an implicit solver: `ψ` here is the hyperboloidal-slicing
field with the fast `e^{±iωx(r)}` phase factored out, so by construction
it is smooth and slowly varying over `[rin, rout]` (the truly singular
behaviour at the horizon is already handled analytically by the Frobenius
series) -- an explicit high-order adaptive method is both simpler and
sufficient. `Vern9()` (9th order, native `Complex` support, no Jacobian)
is used by default; pass `alg` to override if a particular case turns out
to need something else.

`maxiters` (default `10^5`, `OrdinaryDiffEq`'s own default) needs raising
for the extended-precision retry in `AlphaHomoclinic.jl`: at very tight
`BigFloat` tolerances, `Vern9` needs far more (still legitimate, shrinking)
adaptive steps to resolve the requested accuracy, and hitting the default
cap makes it return early with an under-resolved -- and sometimes
wildly-diverging-looking -- solution instead of throwing.

Two guards around the solve itself, both added after real failures:

  * `u0` is checked for finiteness first. A `NaN` there comes from the
    boundary series, not the solver, and the solver's own report of it
    (`init_NaN`) points at "initial conditions, parameters, or timespan"
    generically -- naming the actual culprit saves re-deriving it.
  * `verbose=false`. When this solver *does* hit genuine numerical
    instability, `OrdinaryDiffEqCore`'s instability *logger* crashes on
    non-`Float64` state (`log_numerical_instability` calls
    `max(::Double64, ::Complex{Double64})`, and `isless` has no such
    method), turning a recoverable solver failure into an unrelated
    `MethodError` from inside the logging path. Observed at `l=6, m=6` in
    `Double64` and, separately, at extreme `l` in `Float64`. Silencing the
    logger sidesteps the upstream bug; the solver still reports failure
    through its return code, which is the channel this package acts on.
"""
function solve_hs_ode(rhs!, u0, rspan; alg=Vern9(), reltol::Real=1e-12, abstol::Real=1e-12, maxiters::Integer=10^5)
    all(isfinite, u0) || error(
        "solve_hs_ode: non-finite initial condition u0=$u0 over rspan=$rspan -- " *
        "the boundary series feeding this solve produced NaN/Inf before the solver ran")
    prob = ODEProblem(rhs!, u0, rspan)
    return solve(prob, alg; reltol=reltol, abstol=abstol, maxiters=maxiters, verbose=ODE_QUIET_VERBOSITY)
end
