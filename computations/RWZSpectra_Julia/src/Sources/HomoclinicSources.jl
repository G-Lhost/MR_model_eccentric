"""
Odd/even-parity source terms A, B (and their radial derivatives:
`DAodd`, `DAeven`, `DBodd`, `DBeven`) for a point particle on the
homoclinic orbit, non-rescaled.

The radial derivatives are computed here by automatic differentiation of
`Aodd`/`Aeven`/`Bodd`/`Beven` with respect to `rp`, rather than
transcribed from a hand-derived closed form (`DAeven` in particular would
run to several hundred terms written out explicitly). This is exact (they
*are*, by definition, the derivatives of those same functions) and
removes a large transcription-error surface; it is cross-checked in
`test/` against independently hand-derived closed forms.
"""

using ForwardDiff
using SpecialFunctions: gamma

"""
    Bodd(l, m, rs, rp)

Odd-parity source term B, non-rescaled.
"""
function Bodd(l, m, rs, rp)
    γ = gamma_l(l)
    return (16π * (rp - 2)^3 * rs^2 * (rp^2 * (rs - 3) + rs^2) * dYlm_dtheta(l, m)) /
           (l * (1 + l) * rp^6 * sqrt(rs - 3) * (rs - 2)^2 * γ)
end

"""
    Beven(l, m, rs, rp)

Even-parity source term B, non-rescaled.
"""
function Beven(l, m, rs, rp)
    γ = gamma_l(l)
    return (8π * (rp - 2)^3 * rs * (rp^2 * (rs - 3) + rs^2) * Ylm(l, m)) /
           (rp^4 * (rs - 2) * sqrt((rs - 3) * rs) * (1 + γ) * (3 + rp * γ))
end

"""
    Aodd(l, m, rs, rp, sr)

Odd-parity source term A, non-rescaled.
"""
function Aodd(l, m, rs, rp, sr)
    γ = gamma_l(l)
    real_like = (-8rp^3 + 5rp^2 * (3 + rp) * rs - rp^2 * (5 + rp) * rs^2 + (2rp - 7) * rs^3) / sqrt(rs - 3)
    imag_like = im * m * sqrt(Complex(-(rp * (rp * (rs - 4) - 2rs)) / (rs - 3))) * rs^(3 / 2) * (rs - rp) * sr
    return (16π * (rp - 2)^2 * rs * (real_like + imag_like) * dYlm_dtheta(l, m)) /
           (l * (1 + l) * rp^7 * (rs - 2)^2 * γ)
end

"""
    Aeven(l, m, rs, rp, sr)

Even-parity source term A, non-rescaled.
"""
function Aeven(l, m, rs, rp, sr)
    γ = gamma_l(l)
    term1 = (4im * m * sqrt(rp) * rs * (rs - rp) * sqrt(Complex((-rp * (rs - 4) + 2rs) / (rs - 3))) * sr) / (l * (1 + l) * (3 + rp * γ))
    bracket = -((2 * (l + l^2 - 2m^2) * rs^2 * gamma(l - 1)) / ((rs - 3) * gamma(l + 3))) -
              ((3 * (2rp^3 * (rs - 4) + rp^2 * (rs - 3) * rs + 3rs^3 + rp * rs^3)) / ((rs - 3) * rs) +
               rp * γ * (rp^2 * (6 + rp) + (8rs^2) / (rs - 3) + (rp^3 + (rp * rs^2) / (rs - 3)) * γ)) / ((1 + γ) * (3 + rp * γ)^2)
    term2 = sqrt((rs - 3) * rs) * bracket
    return (1 / (rp^5 * (rs - 2))) * 8π * (rp - 2)^2 * Ylm(l, m) * (term1 + term2)
end

"Derivative w.r.t. rp of a complex-valued function of a real variable, via ForwardDiff on the real and imaginary parts separately."
function _radial_derivative(f, rp)
    dre = ForwardDiff.derivative(x -> real(f(x)), rp)
    dim = ForwardDiff.derivative(x -> imag(f(x)), rp)
    return complex(dre, dim)
end

"dB_odd/drp, non-rescaled."
DBodd(l, m, rs, rp) = _radial_derivative(x -> Bodd(l, m, rs, x), rp)

"dB_even/drp, non-rescaled."
DBeven(l, m, rs, rp) = _radial_derivative(x -> Beven(l, m, rs, x), rp)

"dA_odd/drp, non-rescaled."
DAodd(l, m, rs, rp, sr) = _radial_derivative(x -> Aodd(l, m, rs, x, sr), rp)

"dA_even/drp, non-rescaled."
DAeven(l, m, rs, rp, sr) = _radial_derivative(x -> Aeven(l, m, rs, x, sr), rp)
