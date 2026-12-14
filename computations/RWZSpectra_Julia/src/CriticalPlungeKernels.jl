"""
Rescaled H' integrand kernel for the critical-plunge α(ω) pipeline.

Unlike the homoclinic pipeline's `Kernels.jl` (whose `Hp_amplitude`
operates on the *full*, non-rescaled homogeneous solution `ψ, dψ`, valid
because the homoclinic orbit never approaches the horizon), the
critical-plunge trajectory genuinely reaches `r = 2M`, where the
non-rescaled oscillatory phase `exp(±iω·tortoise(r))` diverges. The
critical-plunge kernel below is built instead on the *rescaled*
homogeneous solution (`ψ = R·exp(∓iω·tortoise(r))`, e.g. as returned by
`regge_wheeler_in_rescaled`/`zerilli_in_rescaled`), which stays finite at
the horizon by construction -- the whole point of using it here. Folding
the rescaling into the kernel itself (rather than just the solution)
brings explicit `iω`-dependent correction terms into the coefficients
below (absent from `Hp_amplitude`'s non-rescaled version), from the chain
rule applied to the rescaling factor.

The rescaled source terms `A_res = A/(rp-2)^2`, `B_res = B/(rp-2)^3` (and
correspondingly for their radial derivatives, `DA_res = A'/(rp-2)`,
`DB_res = B'/(rp-2)^2` -- note these are *not* literally `d/drp` of
`A_res`/`B_res`, but the plain derivative rescaled by one fewer power of
`(rp-2)`) are not re-derived or re-transcribed here: they are computed
directly from the already-implemented, already-validated non-rescaled
`Aodd`/`Aeven`/`Bodd`/`Beven` (and their `ForwardDiff`-based derivatives)
in `Sources/HomoclinicSources.jl`, evaluated at `sr = 1` (always, for the
critical-plunge orbit -- see `Trajectories/CriticalPlunge.jl`). Confirmed
by direct algebraic comparison against the Mathematica implementation's own
`Boddres`/`Bevenres`/etc. definitions to be exactly this rescaling of the
non-rescaled source terms, not an independent formula -- avoiding
transcribing several of the Mathematica implementation's messiest closed-form
expressions (`DAevenres` in particular runs to many nested terms) by hand.
"""

"""
    dH_rescaled(l, m, rs, ω, rp, ψ, dψ)

Rescaled H' integrand amplitude at radius `rp`, for a rescaled homogeneous
solution value `(ψ, dψ)` (e.g. `Rmres(rp), dRmres(rp)` from
`regge_wheeler_in_rescaled`/`zerilli_in_rescaled`), including its own
oscillatory phase factor `exp(im(Ωs·t_p - φ_p))`. `sr` is fixed to `+1`
throughout (the critical-plunge orbit has no outgoing branch).
"""
function dH_rescaled(l, m, rs, ω, rp, ψ, dψ)
    return dH_rescaled_amplitude(l, m, rs, ω, rp, ψ, dψ) *
           cis(m * (Omega_p(rs, rs) * tp_plunge(rp, rs) - phi_p_plunge(rp, rs)))
end

"""
    dH_rescaled_amplitude(l, m, rs, ω, rp, ψ, dψ)

`dH_rescaled` *without* its oscillatory phase factor -- the slowly-varying
part alone. Split out because the oscillation-aware quadrature the ISCO
limit needs (see `AlphaCriticalPlunge.jl`) requires the amplitude and the
phase as two separate callables, not their product: at `rs = 6` the phase
diverges like `1/√(6-rp)` as `rp → rs`, so no method that only sees the
combined, already-oscillating integrand can resolve it.
"""
function dH_rescaled_amplitude(l, m, rs, ω, rp, ψ, dψ)
    σ = 1
    if iseven(l + m)
        A = Aeven(l, m, rs, rp, 1) / (rp - 2)^2
        DA = DAeven(l, m, rs, rp, 1) / (rp - 2)
        B = Beven(l, m, rs, rp) / (rp - 2)^3
        DB = DBeven(l, m, rs, rp) / (rp - 2)^2
        V = V_even(l, rp)
    else
        A = Aodd(l, m, rs, rp, 1) / (rp - 2)^2
        DA = DAodd(l, m, rs, rp, 1) / (rp - 2)
        B = Bodd(l, m, rs, rp) / (rp - 2)^3
        DB = DBodd(l, m, rs, rp) / (rp - 2)^2
        V = V_odd(l, rp)
    end

    Cψ = (-2 - im * rp^2 * σ * ω) * A + rp * DA + 2DB + im * rp^2 * σ * ω * DB +
         B * (-4 - 6im * rp * σ * ω + rp^3 * ω^2 - rp^3 * V)
    Cψp = (rp - 2) * (rp * A + 6B - rp * DB)
    dKdr = Cψ * ψ + Cψp * dψ

    Cψ2 = (rp - 2) * (rp * A + (2 + im * σ * rp^2 * ω) * B)
    Cψp2 = -(rp - 2)^2 * rp * B
    KK = Cψ2 * ψ + Cψp2 * dψ

    return dKdr + (im * m * KK) / rpdot(rp, rs, 1) * (Omega_p(rs, rs) - Omega_p(rp, rs))
end

"""
    integrand_alpha_critical_plunge(l, m, rs, ψ, dψ)

Returns a callable `(ω, r) -> value`, the full (Wronskian-free) α(ω)
integrand for the critical-plunge "in" pipeline. `ψ`, `dψ` are the
*rescaled* homogeneous-solution callables (e.g. as returned by
`regge_wheeler_in_rescaled`/`zerilli_in_rescaled`) -- unlike
`integrand_alpha` in `Kernels.jl`, which takes the full, non-rescaled
solution.
"""
function integrand_alpha_critical_plunge(l, m, rs, ψ, dψ)
    return (ω, r) -> dH_rescaled(l, m, rs, ω, r, ψ(r), dψ(r)) * cis(-ω * tortoise(r)) *
                      cis(tp_plunge(r, rs) * (ω - m * Omega_p(rs, rs)))
end

"""
    integrand_alpha_critical_plunge_amplitude_phase(l, m, rs, ψ, dψ, ω)

Returns `(amplitude, phase)` callables of `r` whose product
`amplitude(r) * cis(phase(r))` equals
`integrand_alpha_critical_plunge(l, m, rs, ψ, dψ)(ω, r)`.

The three separate `cis` factors in `integrand_alpha_critical_plunge`
(`dH_rescaled`'s own `exp(im(Ωs·t_p - φ_p))`, the rescaling's
`exp(-iω·x(r))`, and the outer `exp(i·t_p(ω - mΩs))`) share an `m·Ωs·t_p`
cross-term that cancels exactly, leaving the single real phase

    phase(r) = ω (t_p(r) - x(r)) - m φ_p(r)

(`x` the tortoise coordinate). Verified numerically against the combined
integrand, not just derived on paper.

This factorization is what makes the ISCO limit tractable at all: at
`rs = 6` the amplitude diverges as `(6-r)^(-1/2)` while the phase diverges
as `~1/√(6-r)`, and `AlphaCriticalPlunge.jl`'s ISCO path needs both
separately -- the amplitude to substitute the singularity away, the phase
to evaluate an analytic endpoint correction. See there.
"""
function integrand_alpha_critical_plunge_amplitude_phase(l, m, rs, ψ, dψ, ω)
    amplitude(r) = dH_rescaled_amplitude(l, m, rs, ω, r, ψ(r), dψ(r))
    phase(r) = ω * (tp_plunge(r, rs) - tortoise(r)) - m * phi_p_plunge(r, rs)
    return amplitude, phase
end
