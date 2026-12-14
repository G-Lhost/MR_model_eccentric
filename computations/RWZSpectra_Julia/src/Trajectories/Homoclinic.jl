"""
Geodesic trajectory functions for the homoclinic orbit: a point particle
oscillating between the double root `rs` (periapsis, the unstable
circular orbit radius at the separatrix) and the single root `ra`
(apoapsis), decomposed into an outgoing branch (`sr = +1`, periapsis to
apoapsis) and an ingoing branch (`sr = -1`, apoapsis to periapsis).

Sign conventions:
  * `φp(rp, rs, sr=+1) < 0`, `tp(rp, rs, sr=+1) < 0` on the outgoing branch;
  * `φp(rp, rs, sr=-1) > 0`, `tp(rp, rs, sr=-1) > 0` on the ingoing branch;
  * `Ωp(rp, rs) > 0` always.
"""

"Apoapsis (single root) corresponding to periapsis (double root) `rs`."
apoapsis(rs) = (2rs) / (rs - 4)

"""
    g_homoclinic(rp, rs)

`g(rp, rs) = sqrt(4 - rs(1 - 2/rp))`, algebraically factored as
`sqrt((rs-4)(ra-rp)/rp)` (with `ra` the apoapsis) rather than evaluated
literally. `g` has a square-root turning-point zero exactly at `rp = ra`
(`rpdot`, which is proportional to `g`, vanishes there -- apoapsis is
where `dr/dt = 0`), and `4 - rs(1-2/rp)` computes that zero as a
difference of two O(1) terms that cancel: right next to `ra`, this loses
essentially all precision in Float64 (verified to collapse to an
incorrect exact `0.0` within ~1e-14 of `ra`, versus the still-accurate
`~1e-8` from the factored form at the same distance). The factored form
computes `ra - rp` directly instead of as a subtractive cancellation,
which is most of what makes it possible for a quadrature rule to safely
approach the apoapsis integration boundary in `AlphaHomoclinic.jl`.

The `max(..., zero(rp))` clamp guards the remaining sliver: `ra - rp`
is mathematically `>= 0` for any `rp` a well-behaved quadrature rule
should ever pass in (`rp <= ra` always, by construction of the
integration domain), but an adaptive rule's node placement can still put
`rp` close enough to `ra` that ordinary floating-point rounding -- in
computing `rp` itself, or in `apoapsis(rs)` -- makes the *subtraction*
come out a tiny negative number even though the true difference is
exactly zero or positive. Confirmed to matter in practice, not just in
principle: without the clamp, `sqrt` of that tiny negative value throws
`DomainError`, which `_quadgk_or_fallback` in `AlphaHomoclinic.jl`
catches by falling back to a markedly less accurate quadrature method
for that piece -- for `l=5, m=4, e=7/10`, this was the actual root cause
of a large (many-orders-of-magnitude) silent error at the `Double64`
precision tier, only found because the fallback path itself was reached
and its low accuracy propagated through undetected (see this file's and
`_integrate_alpha_branches`'s docstrings for the general pattern). The
clamp removes the trigger at its source, for every precision tier, rather
than only mitigating its consequence at the quadrature level.
"""
g_homoclinic(rp, rs) = sqrt(max((rs - 4) * (apoapsis(rs) - rp) / rp, zero(rp)))

"Γ_s(rs) = sqrt((rs-3)/(rs(6-rs)))."
Gamma_s(rs) = sqrt((rs - 3) / (rs * (6 - rs)))

"""
    rpdot(rp, rs, sr)

Coordinate-time radial velocity `drp/dt` along the homoclinic geodesic.
`sr = +1` on the outgoing branch (periapsis → apoapsis, `rpdot > 0`),
`sr = -1` on the ingoing branch (apoapsis → periapsis, `rpdot < 0`).
"""
rpdot(rp, rs, sr) = (sr * (rp - rs) * (rp - 2) * g_homoclinic(rp, rs)) / ((rs - 2) * rp^2)

"""
    rpdotres(rp, rs, sr)

`rpdot` rescaled by `1/(rp - 2M)`, regular at the horizon.
"""
rpdotres(rp, rs, sr) = (sr * (rp - rs) * g_homoclinic(rp, rs)) / ((rs - 2) * rp^2)

"""
    lambda_p(rp, rs, sr)

Proper-time parameter λ_p(rp) along the geodesic.
"""
lambda_p(rp, rs, sr) = -sr * Gamma_s(rs) * acosh((5rp + rs - rp * rs) / (rp - rs))

"""
    Upp(rp, rs)

Contravariant time component of the four-velocity, u^t = dt/dτ.
"""
Upp(rp, rs) = (rp * (rs - 2)) / ((rp - 2) * sqrt(rs * (rs - 3)))

"""
    Omega_p(rp, rs)

Instantaneous orbital frequency Ω = dφ/dt (always positive).
"""
Omega_p(rp, rs) = (rs^(3 / 2) * (rp - 2)) / ((rs - 2) * rp^3)

"""
    phi_p(rp, rs, sr)

Azimuthal phase along the homoclinic geodesic (φ_p = 0 at apoapsis).

The argument of `atanh(sqrt(...))` is algebraically `g_homoclinic(rp,
rs)^2 / (6-rs)`: `4rp - (rp-2)rs = (rs-4)(ra-rp)` (`ra` the apoapsis, same
identity `g_homoclinic`'s own docstring derives), so
`(4rp-(rp-2)rs)/(rp(6-rs)) = (rs-4)(ra-rp)/(rp(6-rs)) =
g_homoclinic(rp,rs)^2/(6-rs)`. Written via `g_homoclinic` directly (which
already guards its own `ra-rp` factor against going tiny-negative right at
the apoapsis, see its docstring) rather than recomputing the same
turning-point difference from scratch: the unfactored form here suffered
the identical cancellation and, unguarded, was confirmed to make `sqrt`
receive a small negative argument for quadrature nodes adaptively placed
close enough to `rp=ra` (observed for `l=5, m=4, e=7/10` -- see
`g_homoclinic`'s docstring for the consequence this had once triggered).
"""
function phi_p(rp, rs, sr)
    return (-sr) * (2rs * atanh(g_homoclinic(rp, rs) / sqrt(6 - rs))) / sqrt((6 - rs) * rs)
end

"""
    tp(rp, rs, sr)

Coordinate time along the homoclinic geodesic (t_p = 0 at apoapsis).
"""
function tp(rp, rs, sr)
    g = g_homoclinic(rp, rs)
    return sr * (
        sr * phi_p(rp, rs, sr) / Omega_p(rs, rs) +
        4 * acoth(2 / g) +
        (2 * (rs - 2) * (8 + rs - rs^2)) / (rs - 4)^(3 / 2) * atan(g / sqrt(rs - 4)) -
        rp * (rs - 2) / (rs - 4) * g
    )
end

"""
    phi0(rs, sr)

Constant azimuthal-phase offset `φ_0` for the homoclinic orbit, used to
fix the branch-matching phase between the outgoing (`sr=+1`) and ingoing
(`sr=-1`) segments in `alpha_s` (see `AlphaHomoclinic.jl`). Matches
`\\[Phi]0[rs, sr, "homoclinic"]`.
"""
function phi0(rs, sr)
    return 1 / rs^(3 / 2) * sr * (
        -4 * acoth(2 / sqrt(6 - rs)) +
        ((rs - 2) * (sqrt(-(rs - 6) * (rs - 4)) * rs + 2 * (rs * (rs - 1) - 8) * asin(sqrt(6 - rs) / sqrt(2)))) / (rs - 4)^(3 / 2)
    )
end
