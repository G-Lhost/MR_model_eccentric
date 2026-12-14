"""
Spherical harmonics Y_l^m(θ, φ) (Condon-Shortley phase included), plus the
θ-derivative used by the odd-parity source terms.

The associated Legendre function is implemented directly via the standard
upward recurrence (rather than relying on an external package's unstated
sign convention) so the Condon-Shortley phase is unambiguous and easy to
verify against independently-known reference values.
"""

using SpecialFunctions: loggamma
using ForwardDiff

"""
    assoc_legendre(l, m, x)

Associated Legendre function P_l^m(x) for integer l ≥ 0, -l ≤ m ≤ l,
including the Condon-Shortley phase (-1)^m.
"""
function assoc_legendre(l::Integer, m::Integer, x::Real)
    l < 0 && throw(ArgumentError("l must be nonnegative, got l=$l"))
    abs(m) > l && return zero(float(x))

    if m < 0
        mm = -m
        plm = assoc_legendre(l, mm, x)
        sgn = isodd(mm) ? -1.0 : 1.0
        ratio = exp(loggamma(l - mm + 1) - loggamma(l + mm + 1))
        return sgn * ratio * plm
    end

    # Seed of the recurrence: P_m^m(x) = (-1)^m (2m-1)!! (1-x^2)^(m/2)
    somx2 = sqrt(1 - x^2)
    pmm = one(float(x))
    fact = 1.0
    for _ in 1:m
        pmm *= -fact * somx2
        fact += 2
    end
    l == m && return pmm

    pmmp1 = x * (2m + 1) * pmm
    l == m + 1 && return pmmp1

    pll = pmmp1
    for ll in (m + 2):l
        pll = (x * (2ll - 1) * pmmp1 - (ll + m - 1) * pmm) / (ll - m)
        pmm, pmmp1 = pmmp1, pll
    end
    return pll
end

"""
    spherical_harmonic(l, m, θ, φ)

Complex spherical harmonic Y_l^m(θ, φ), normalized as

    Y_l^m(θ,φ) = sqrt((2l+1)/(4π) (l-m)!/(l+m)!) P_l^m(cosθ) e^{imφ}
"""
function spherical_harmonic(l::Integer, m::Integer, θ::Real, φ::Real)
    norm = sqrt((2l + 1) / (4π)) * exp(0.5 * (loggamma(l - m + 1) - loggamma(l + m + 1)))
    return norm * assoc_legendre(l, m, cos(θ)) * cis(m * φ)
end

"""
    spherical_harmonic_dtheta(l, m, θ, φ)

Partial derivative ∂Y_l^m/∂θ, computed by automatic differentiation (real
and imaginary parts separately, so the underlying `Complex` return type of
`spherical_harmonic` never has to flow through `ForwardDiff.Dual`).
"""
function spherical_harmonic_dtheta(l::Integer, m::Integer, θ::Real, φ::Real)
    dre = ForwardDiff.derivative(t -> real(spherical_harmonic(l, m, t, φ)), θ)
    dim = ForwardDiff.derivative(t -> imag(spherical_harmonic(l, m, t, φ)), θ)
    return dre + im * dim
end

"""
    Ylm(l, m)

Convenience wrapper evaluating Y_l^m at (θ, φ) = (π/2, 0), the value used
throughout the source-term expressions (the point-particle is taken in the
equatorial plane).
"""
Ylm(l::Integer, m::Integer) = spherical_harmonic(l, m, π / 2, 0.0)

"""
    dYlm_dtheta(l, m)

Convenience wrapper evaluating ∂Y_l^m/∂θ at (θ, φ) = (π/2, 0).
"""
dYlm_dtheta(l::Integer, m::Integer) = spherical_harmonic_dtheta(l, m, π / 2, 0.0)
