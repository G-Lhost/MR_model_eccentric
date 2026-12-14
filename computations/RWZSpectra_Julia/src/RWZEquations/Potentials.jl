"""
Regge-Wheeler and Zerilli potentials, and the p(r,H)/q(r) coefficients of
the hyperboloidal-slicing (HS) first-order system solved throughout this
package:

    X' = Y
    Y' = -p(r, H) Y - q(r) X

for the rescaled field X = ψ. `H = -1` selects the ingoing-at-the-horizon
branch and `H = +1` the outgoing-at-infinity branch (the sign of the r²ω
term in p flips between the two).
"""

"""
    hs_p(r, H, ω)

First-order-system friction coefficient p(r, H) = 2(1 + iHr²ω)/((r-2)r),
common to both the Regge-Wheeler and Zerilli hyperboloidal-slicing
systems.
"""
hs_p(r, H, ω) = 2 * (1 + im * H * r^2 * ω) / ((r - 2) * r)

"""
    q_regge_wheeler(l, r)

Regge-Wheeler (odd-parity) coefficient of the hyperboloidal-slicing
first-order system.
"""
q_regge_wheeler(l, r) = (6 - l * (1 + l) * r) / ((r - 2) * r^2)

"""
    q_zerilli(l, r)

Zerilli (even-parity) coefficient of the hyperboloidal-slicing first-order
system.
"""
function q_zerilli(l, r)
    λ = gamma_l(l)
    return -(2 * (9 + r * λ * (9 + r * λ * (3 + r + r * λ)))) / ((r - 2) * r^2 * (3 + r * λ)^2)
end

"""
    V_odd(l, r)

Regge-Wheeler (odd-parity) potential, as it enters the source/kernel
assembly in `Kernels.jl` (as opposed to `q_regge_wheeler`, which is the
hyperboloidal-slicing first-order-system coefficient).
"""
V_odd(l, r) = ((r - 2) * (-6 + l * r + l^2 * r)) / r^4

"""
    V_even(l, r)

Zerilli (even-parity) potential.
"""
function V_even(l, r)
    γ = gamma_l(l)
    Λ = lambda_l(l, r)
    return (2 * (r - 2) * (9 + 9r * γ + r^3 * γ^2 * (1 + Λ))) / (r^6 * Λ^2)
end
