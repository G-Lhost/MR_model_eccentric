"""
Generic Frobenius-series machinery shared by all four boundary-condition
series (horizon/infinity, Regge-Wheeler/Zerilli): builds the local power
series solution of

    ψ'' + p(r, H) ψ' + q(r) ψ = 0

near the horizon (r → 2M, an irregular singular point after removing the
leading `exp(∓iωx(r))` behaviour -- ψ is the regular hyperboloidal-slicing
field) or near infinity (r → ∞, in the variable 1/r).

`p(r, H)` does not depend on which wave equation (RW or Zerilli) is being
solved, only `q(r)` does -- so the Taylor coefficients of `p` around the
expansion point (`dp_horizon_minus`, `dp_horizon_plus`, `dp_infinity_plus`,
`dp_infinity_minus` below) are shared between `BoundaryConditionsRW.jl`
and `BoundaryConditionsZerilli.jl`, which only need to supply their own
`dq` Taylor coefficients.
"""

# ------------------------------------------------------------------
# Taylor coefficients of p(r, H) = 2(1 + iHr²ω)/((r-2)r), shared between
# the Regge-Wheeler and Zerilli boundary conditions.
# ------------------------------------------------------------------

"Taylor coefficients of p(r,-1) around the horizon r = 2 (ingoing branch)."
dp_horizon_minus(n, ω) = n == 0 ? 1 - 4im * ω : n == 1 ? -0.5 - 2im * ω : (-1)^n / 2^n

"Taylor coefficients of p(r,+1) around the horizon r = 2 (outgoing branch)."
dp_horizon_plus(n, ω) = n == 0 ? 1 + 4im * ω : n == 1 ? -0.5 + 2im * ω : (-1)^n / 2^n

"Taylor coefficients of p(r,+1) in 1/r around infinity (outgoing branch)."
dp_infinity_plus(n, ω) = n == 0 ? 2im * ω : n == 1 ? 4im * ω : 0.5 * (1 + 4im * ω) * 2.0^n

"Taylor coefficients of p(r,-1) in 1/r around infinity (ingoing branch)."
dp_infinity_minus(n, ω) = n == 0 ? -2im * ω : n == 1 ? -4im * ω : 0.5 * (1 - 4im * ω) * 2.0^n

# ------------------------------------------------------------------
# Horizon series: ψ(r) = Σ_{k=0}^{i} a_k (r - r_p)^k, a_0 = 1.
# ------------------------------------------------------------------

"""
    frobenius_series_horizon(p_closed, q_closed, dp, dq, chor; rp=RP, tol=1e-14, maxiter=100)

Local power series solution near the horizon, matching `bchorminRW`,
`bchorplusRW`, `bchorminZ`, `bchorplusZ`. `dp`/`dq` are the Taylor
coefficient functions `n -> coefficient` of `p(r,H)`/`q(r)` around `r =
rp`; `chor` is the root of the indicial equation fixing the recursion
denominator `n(n - chor)`; `p_closed`/`q_closed` are the actual (not
Taylor-expanded) coefficient functions, used only to evaluate the
ODE residual at the current truncation point.

The series is truncated adaptively: terms are added until the ODE
residual stops decreasing (`errold <= err`) rather than until it drops
below a fixed tolerance -- this series is asymptotic/divergent, so more
terms do not always mean a better local solution, and a classical
convergence criterion would not correctly detect where truncation is
actually optimal. Returns `(coeffs, rin)` where `rin`
is the radius at which the series was evaluated and `coeffs[k+1]` is
`a_k`.
"""
function frobenius_series_horizon(p_closed, q_closed, dp, dq, chor;
    rp::Real=RP, tol::Real=1e-14, maxiter::Integer=100)
    T = complex_type(chor)
    deltarp = rp / 50
    rin = rp + deltarp
    a = T[one(T)]

    pval = p_closed(rin)
    qval = q_closed(rin)

    err = 1.0
    errold = 1.0
    i = 1
    while err > tol
        if i % 30 == 0
            deltarp /= 2
            rin = rp + deltarp
            pval = p_closed(rin)
            qval = q_closed(rin)
        end

        s = sum((j * dp(i - j) + dq(i - j)) * a[j+1] for j in 0:(i-1))
        val = -s / (i * (i - chor))
        push!(a, abs(val) < tol ? zero(T) : val)

        dr = rin - rp
        ψ = sum(a[k+1] * dr^k for k in 0:i)
        dψ = sum(a[k+1] * k * dr^(k - 1) for k in 1:i)
        ddψ = i >= 2 ? sum(a[k+1] * k * (k - 1) * dr^(k - 2) for k in 2:i) : zero(T)
        err = abs(ddψ + pval * dψ + qval * ψ)

        if errold <= err && errold > tol && i > 5
            break
        else
            errold = err
        end
        i += 1
        i > maxiter && break
    end

    return a[1:i], rin
end

# ------------------------------------------------------------------
# Infinity series: ψ(r) = 1 + Σ_{k=1}^{i} b_k r^{-k}.
# ------------------------------------------------------------------

"""
    frobenius_series_infinity(p_closed, q_closed, dp, dq, ω, branch_sign; tol=1e-14, maxiter=150)

Asymptotic series solution near infinity, matching `bcinfplusRW`,
`bcinfminRW`, `bcinfplusZ`, `bcinfminZ`. `branch_sign = +1` for the
outgoing ("plus") branch, `-1` for the ingoing ("minus") branch (`dp`
already differs between the two branches; `dq` is shared). Unlike the
horizon series, there is no divergence-detection heuristic here (matching
the original code): iteration simply stops once the ODE residual drops
below `tol`, or after `maxiter` terms (the asymptotic series is not
convergent, only useful up to some optimal truncation controlled by how
far out `rout` is pushed).
"""
function frobenius_series_infinity(p_closed, q_closed, dp, dq, ω, branch_sign::Integer;
    tol::Real=1e-14, maxiter::Integer=150)
    T = complex_type(ω)
    rout = 2π * (1 / abs(ω) + abs(ω) / (1 + abs(ω)))
    b = T[one(T)]

    pval = p_closed(rout)
    qval = q_closed(rout)

    err = 1.0
    i = 1
    while err > tol
        if i % 15 == 0
            rout *= 2
            pval = p_closed(rout)
            qval = q_closed(rout)
        end

        s = sum((dq(j + 1) - (i - j) * dp(j)) * b[i-j+1] for j in 1:i)
        val = branch_sign * ((i - 1) / (2im * ω) * b[i] + s / (2im * ω * i))
        push!(b, val)

        rinv = 1 / rout
        ψ = sum(b[k+1] * rinv^k for k in 0:i)
        dψ = -sum(b[k+1] * k * rinv^(k + 1) for k in 1:i)
        ddψ = sum(b[k+1] * k * (k + 1) * rinv^(k + 2) for k in 1:i)
        err = abs(ddψ + pval * dψ + qval * ψ)

        i += 1
        i > maxiter && break
    end

    return b[1:i], rout
end
