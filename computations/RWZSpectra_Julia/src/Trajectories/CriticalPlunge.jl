"""
Geodesic trajectory functions for the critical-plunge orbit: a point
particle released at rest (in the effective-potential sense) at the
unstable circular orbit radius `rs` and falling straight in to the
horizon, always moving inward (`sr = +1` throughout -- there is no
outgoing branch, unlike the homoclinic orbit's periapsis-apoapsis
oscillation in `Homoclinic.jl`). `rs` here plays the same role as the
homoclinic orbit's periapsis: `rs = (6+2es)/(1+es)` for eccentricity
`0 <= es < 1` at the separatrix, ranging over `4 < rs <= 6` -- `rs = 6`
is the ISCO limit `es = 0` (a marginally stable, not unstable, circular
orbit in the strict sense, but the limiting case of this orbit family and
explicitly supported here, not just `rs < 6` as an earlier version of this
file assumed).

`g_homoclinic`, `apoapsis`, `Omega_p`, `Upp`, `rpdot`, and `rpdotres` from
`Homoclinic.jl` are reused directly at `sr = 1` rather than duplicated:
`rp`-dependence of the plunge trajectory's radial velocity and the
orbital-frequency function `Ω_p(rp, rs)` are exactly the same algebraic
expressions as the homoclinic orbit's, evaluated on the same domain
(confirmed by direct algebraic comparison against an independent reference
derivation of this orbit's own `g`/`rpdot`/`Ωp`/`Upp` -- identical
formulas, `sr` simply fixed to `+1` there since it is always `+1` for this
orbit). Only the azimuthal phase `φ_p`
and coordinate time `t_p` differ in *functional form* (not just in `sr`)
from the homoclinic case, because the plunge zero-point convention is the
light-ring `r = 3M` rather than apoapsis -- those are ported fresh below,
each as two branches (`rs < 6` and the `rs = 6` ISCO limit): the `rs < 6`
formulas contain `1/(rs-6)`-type factors that are only removable
singularities in the limit `rs -> 6`, not algebraically continuous with
the ISCO branch's own (`rs`-independent) closed form, so the Mathematica
implementation gives the ISCO limit as a separate formula rather than a limiting
case of the general one, and this file does the same.
"""

"""
    phi_p_plunge(rp, rs)

Azimuthal phase along the critical-plunge geodesic, `φ_p = 0` at the
light-ring `r = 3M` (`φ_p < 0` before crossing, `φ_p > 0` after -- the
plunge always moves inward, so `rp` decreasing corresponds to increasing
`φ_p`). At the ISCO limit (`rs = 6`), reduces to an `rs`-independent
closed form (see this file's module docstring).
"""
function phi_p_plunge(rp, rs)
    rs <= 6 || throw(ArgumentError("phi_p_plunge only supports rs <= 6 (valid eccentricity range 0 <= es < 1); got rs=$rs"))
    if rs == 6
        return 2sqrt(3) - 2sqrt(3) * sqrt(rp / (6 - rp))
    end
    pre = sqrt(rs / (6 - rs))
    return 2pre * atanh(sqrt(3) * sqrt((rs - 6) / (rs - 12))) -
           2pre * atanh(sqrt((rs - 6) * rp / (rs * (rp - 2) - 4rp)))
end

"""
    tp_plunge(rp, rs)

Coordinate time along the critical-plunge geodesic, `t_p = 0` at the
light-ring `r = 3M`. For `rs < 6`, structurally the same combination of
terms as `tp` in `Homoclinic.jl` (`φ_p/Ω_p(rs,rs) + 4 acoth(2/g) + ... -
rp(rs-2)/(rs-4) g`, with the same `g_homoclinic` turning-point factor
reused directly -- the plunge never approaches the apoapsis
`g_homoclinic` guards against, but the same algebraic form appears here
from the shared underlying radial quadrature), shifted by an additive
constant `t0(rs)` so that `t_p = 0` at the light-ring rather than at
apoapsis (the homoclinic convention). At the ISCO limit (`rs = 6`), an
independent closed form applies instead, written here in an already
real-valued rearrangement of the Mathematica implementation's own formula: that
formula's literal `Sqrt[rp/(rp-6)]` is the square root of a negative real
(`rp < 6` throughout the physical domain), evaluating in the complex
plane to `i·sqrt(rp/(6-rp))`, which combines with its own `18i` prefactor
to give the real term `-18·sqrt(rp/(6-rp))` used below -- Julia's `sqrt`
does not auto-promote a negative `Real` to `Complex` the way this
formula's original evaluation does, so the cancellation is done here
algebraically, ahead of time, rather than by taking a complex square
root and discarding an imaginary part that should already be exactly
zero.
"""
function tp_plunge(rp, rs)
    rs <= 6 || throw(ArgumentError("tp_plunge only supports rs <= 6 (valid eccentricity range 0 <= es < 1); got rs=$rs"))
    if rs == 6
        bracket = 21 - 18 * sqrt(rp / (6 - rp)) - sqrt((6 - rp) * rp)
        return -11 * sqrt(2) * π + 2 * sqrt(2) * bracket - 4 * acoth(sqrt(2)) +
               44 * sqrt(2) * asin(sqrt(rp) / sqrt(6)) + 4 * atanh(sqrt(3 / rp - 1 // 2))
    end
    t0 = -sqrt(36 - 3rs) * (rs - 2) / (rs - 4) +
         4 * acoth(2 / sqrt(4 - rs / 3)) +
         (2 * (rs - 2) * (8 + rs - rs^2)) / (rs - 4)^(3 / 2) * atan(sqrt((4 - rs / 3) / (rs - 4)))
    g = g_homoclinic(rp, rs)
    return -t0 +
           phi_p_plunge(rp, rs) / Omega_p(rs, rs) +
           4 * acoth(2 / g) +
           (2 * (rs - 2) * (8 + rs - rs^2)) / (rs - 4)^(3 / 2) * atan(g / sqrt(rs - 4)) -
           rp * (rs - 2) / (rs - 4) * g
end

"""
    phi0_plunge(rs)

Constant azimuthal-phase offset `φ_0` for the critical-plunge orbit, used
in `alpha_s_critical_plunge` (see `AlphaCriticalPlunge.jl`) exactly as
`phi0` is used for the homoclinic orbit in `alpha_s`. Unlike `phi0`, takes
no `sr` argument: the plunge trajectory has only the single `sr = +1`
branch, so there is no second (ingoing/outgoing) offset to distinguish. At
the ISCO limit (`rs = 6`), this is a fixed number (no `rp`/`rs`
dependence left).
"""
function phi0_plunge(rs)
    rs <= 6 || throw(ArgumentError("phi0_plunge only supports rs <= 6 (valid eccentricity range 0 <= es < 1); got rs=$rs"))
    if rs == 6
        return -(6 + 11 * float(π) - 2 * sqrt(2) * acoth(sqrt(2))) / (6 * sqrt(3))
    end
    bracket = rs * sqrt((rs - 4) * (6 - rs)) - sqrt(3) * sqrt((rs - 4) * (12 - rs)) +
              2 * (rs^2 - rs - 8) * atan(sqrt((6 - rs) / (rs - 4))) -
              2 * (rs^2 - rs - 8) * atan(sqrt((4 - rs / 3) / (rs - 4)))
    return 1 / rs^(3 / 2) * (
        -4 * acoth(2 / sqrt(6 - rs)) +
        4 * acoth(2 / sqrt(4 - rs / 3)) +
        1 / (rs - 4)^(3 / 2) * (rs - 2) * bracket
    )
end
