"""
Zerilli boundary-condition series, built on the generic Frobenius engines
in `SeriesExpansions.jl`.
"""

"""
    hyp2f1_terminating(n, x)

Closed-form (finite-sum) evaluation of the Gauss hypergeometric function
₂F₁(2, 2-n, 1-n, x) for integer `n ≥ 2`. The second parameter `2-n` is a
non-positive integer, so the hypergeometric series terminates after `n-1`
terms (`k = 0, ..., n-2`): it is a polynomial in `x`, not a transcendental
function. Computed via a running term-to-term ratio for numerical
stability, rather than pulling in `HypergeometricFunctions.jl` for what is
really just a finite sum.
"""
function hyp2f1_terminating(n::Integer, x)
    n >= 2 || throw(ArgumentError("n must be >= 2, got $n"))
    a, b, c = 2, 2 - n, 1 - n
    term = one(float(x))
    total = term
    for k in 0:(n-3)
        term *= (a + k) * (b + k) / ((c + k) * (k + 1)) * x
        total += term
    end
    return total
end

"Taylor coefficients of q_zerilli(l,r) around the horizon r = 2."
function dq_horizon_zerilli(n::Integer, l)
    λ = gamma_l(l)
    if n == 0
        return 0.0 + 0im
    elseif n == 1
        return (-3 - 4λ * (1 + λ)) / (6 + 4λ)
    else
        term1 = 2.0^(-n) * (
            (-1)^n * (2 - 3n + 2λ) +
            2 * (1 / (3 + 2λ))^n * (2.0^(1 + n) * (-λ)^n * (1 + λ) + (-3 - 2λ)^n * (3n - 2 * (1 + λ)))
        )
        term2 = (18 * (-1)^n * (n - 1)) / (2.0^n * (3 + 2λ)^2) * hyp2f1_terminating(n, (2λ) / (3 + 2λ))
        return term1 - term2
    end
end

"Taylor coefficients of q_zerilli(l,r) in 1/r around infinity."
function dq_infinity_zerilli(n::Integer, l)
    λ = gamma_l(l)
    if n == 0 || n == 1
        return 0.0 + 0im
    elseif n == 2
        return -2 * (1 + λ)
    elseif n == 3
        return 2 + 12 / λ - 4λ
    else
        num = (-λ)^(-n) * (
            -27 * 2.0^n * (-λ)^n +
            9 * 2.0^(2 + n) * (-λ)^(n + 1) -
            12 * (-2 * 3.0^n + 2 * 3.0^n * n + 3 * 2.0^n * (-λ)^n) * λ^2 -
            16 * 3.0^n * n * λ^3
        )
        return num / (36 * (3 + 2λ))
    end
end

"""
    bchor_minus_zerilli(l, ω; kwargs...)

Ingoing (minus) horizon series for the Zerilli equation.
"""
function bchor_minus_zerilli(l, ω; kwargs...)
    p_closed(r) = hs_p(r, -1, ω)
    q_closed(r) = q_zerilli(l, r)
    return frobenius_series_horizon(p_closed, q_closed, n -> dp_horizon_minus(n, ω), n -> dq_horizon_zerilli(n, l), 4im * ω; kwargs...)
end

"""
    bchor_plus_zerilli(l, ω; kwargs...)

Outgoing (plus) horizon series for the Zerilli equation.
"""
function bchor_plus_zerilli(l, ω; kwargs...)
    p_closed(r) = hs_p(r, 1, ω)
    q_closed(r) = q_zerilli(l, r)
    return frobenius_series_horizon(p_closed, q_closed, n -> dp_horizon_plus(n, ω), n -> dq_horizon_zerilli(n, l), -4im * ω; kwargs...)
end

"""
    bcinf_plus_zerilli(l, ω; kwargs...)

Outgoing (plus) infinity series for the Zerilli equation.
"""
function bcinf_plus_zerilli(l, ω; kwargs...)
    p_closed(r) = hs_p(r, 1, ω)
    q_closed(r) = q_zerilli(l, r)
    return frobenius_series_infinity(p_closed, q_closed, n -> dp_infinity_plus(n, ω), n -> dq_infinity_zerilli(n, l), ω, 1; kwargs...)
end

"""
    bcinf_minus_zerilli(l, ω; kwargs...)

Ingoing (minus) infinity series for the Zerilli equation.
"""
function bcinf_minus_zerilli(l, ω; kwargs...)
    p_closed(r) = hs_p(r, -1, ω)
    q_closed(r) = q_zerilli(l, r)
    return frobenius_series_infinity(p_closed, q_closed, n -> dp_infinity_minus(n, ω), n -> dq_infinity_zerilli(n, l), ω, -1; kwargs...)
end
