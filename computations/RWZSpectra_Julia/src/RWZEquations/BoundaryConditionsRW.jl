"""
Regge-Wheeler boundary-condition series, built on the generic Frobenius
engines in `SeriesExpansions.jl`.
"""

"Taylor coefficients of q_regge_wheeler(l,r) around the horizon r = 2."
dq_horizon_rw(n, l) = n == 0 ? 0.0 : (-1)^n / 2^n * (l + l^2 - 3n)

"Taylor coefficients of q_regge_wheeler(l,r) in 1/r around infinity."
dq_infinity_rw(n, l) = n == 0 || n == 1 ? 0.0 : n == 2 ? -l * (1 + l) : -(2.0^n / 4) * (-3 + l + l^2)

"""
    bchor_minus_rw(l, ω; kwargs...)

Ingoing (minus) horizon series for the Regge-Wheeler equation.
Returns `(coeffs, rin)`.
"""
function bchor_minus_rw(l, ω; kwargs...)
    p_closed(r) = hs_p(r, -1, ω)
    q_closed(r) = q_regge_wheeler(l, r)
    return frobenius_series_horizon(p_closed, q_closed, n -> dp_horizon_minus(n, ω), n -> dq_horizon_rw(n, l), 4im * ω; kwargs...)
end

"""
    bchor_plus_rw(l, ω; kwargs...)

Outgoing (plus) horizon series for the Regge-Wheeler equation.
"""
function bchor_plus_rw(l, ω; kwargs...)
    p_closed(r) = hs_p(r, 1, ω)
    q_closed(r) = q_regge_wheeler(l, r)
    return frobenius_series_horizon(p_closed, q_closed, n -> dp_horizon_plus(n, ω), n -> dq_horizon_rw(n, l), -4im * ω; kwargs...)
end

"""
    bcinf_plus_rw(l, ω; kwargs...)

Outgoing (plus) infinity series for the Regge-Wheeler equation.
"""
function bcinf_plus_rw(l, ω; kwargs...)
    p_closed(r) = hs_p(r, 1, ω)
    q_closed(r) = q_regge_wheeler(l, r)
    return frobenius_series_infinity(p_closed, q_closed, n -> dp_infinity_plus(n, ω), n -> dq_infinity_rw(n, l), ω, 1; kwargs...)
end

"""
    bcinf_minus_rw(l, ω; kwargs...)

Ingoing (minus) infinity series for the Regge-Wheeler equation.
"""
function bcinf_minus_rw(l, ω; kwargs...)
    p_closed(r) = hs_p(r, -1, ω)
    q_closed(r) = q_regge_wheeler(l, r)
    return frobenius_series_infinity(p_closed, q_closed, n -> dp_infinity_minus(n, ω), n -> dq_infinity_rw(n, l), ω, -1; kwargs...)
end
