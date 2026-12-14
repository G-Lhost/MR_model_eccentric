"""
Kernels K (odd/even) and the H' integrand assembly for the homoclinic
α(ω) pipeline.
"""

"""
    K_odd(l, m, rs, rp, sr, ψ, dψ)

Odd-parity kernel, built from a homogeneous solution `(ψ, dψ)` (values,
not callables) evaluated at `rp`. The formula is identical for the "in"
and "up" pipelines -- only the homogeneous solution fed in differs -- so
a single function suffices for both.
"""
function K_odd(l, m, rs, rp, sr, ψ, dψ)
    A = Aodd(l, m, rs, rp, sr)
    B = Bodd(l, m, rs, rp)
    return (rp / (rp - 2)) * ψ * A + (-(dψ / (rp - 2)) * rp + (2ψ) / (rp - 2)^2) * B
end

"""
    K_even(l, m, rs, rp, sr, ψ, dψ)

Even-parity kernel, the even-parity counterpart of `K_odd`.
"""
function K_even(l, m, rs, rp, sr, ψ, dψ)
    A = Aeven(l, m, rs, rp, sr)
    B = Beven(l, m, rs, rp)
    return (rp / (rp - 2)) * ψ * A + (-(dψ / (rp - 2)) * rp + (2ψ) / (rp - 2)^2) * B
end

"""
    Hp_amplitude(l, m, rs, ω, rp, sr, ψ, dψ)

The H' integrand piece *before* the `exp(im(Ωs tp - φp))` phase factor is
applied (i.e. `Hp` below divided by that phase). Kept separate because
the Levin quadrature needs the slowly-varying amplitude and the
oscillatory phase as two separate callables (see
`integrand_alpha_amplitude_phase`).
"""
function Hp_amplitude(l, m, rs, ω, rp, sr, ψ, dψ)
    if iseven(l + m)
        A = Aeven(l, m, rs, rp, sr)
        B = Beven(l, m, rs, rp)
        DA = DAeven(l, m, rs, rp, sr)
        DB = DBeven(l, m, rs, rp)
        V = V_even(l, rp)
    else
        A = Aodd(l, m, rs, rp, sr)
        B = Bodd(l, m, rs, rp)
        DA = DAodd(l, m, rs, rp, sr)
        DB = DBodd(l, m, rs, rp)
        V = V_odd(l, rp)
    end

    Cψ = (-2 * (rp - 2) * A + (rp - 2) * ((rp - 2) * rp * DA + 2DB) + B * (-4 + rp^3 * ω^2 - rp^3 * V)) / (rp - 2)^3
    Cψp = ((rp - 2) * rp * A + 6B - (rp - 2) * rp * DB) / (rp - 2)^2
    dKdr = Cψ * ψ + Cψp * dψ

    Cψ2 = ((rp - 2) * rp * A + 2B) / (rp - 2)^2
    Cψp2 = -(rp * B) / (rp - 2)
    KK = Cψ2 * ψ + Cψp2 * dψ

    return dKdr + (im * m * KK) / rpdot(rp, rs, sr) * (Omega_p(rs, rs) - Omega_p(rp, rs))
end

"""
    Hp(l, m, rs, ω, rp, sr, ψ, dψ)

H' integrand piece, including its own oscillatory phase factor (the
"prime" in `Hp` denotes the r-derivative baked into `Hp_amplitude`, not a
transformation of the H below).
"""
function Hp(l, m, rs, ω, rp, sr, ψ, dψ)
    return Hp_amplitude(l, m, rs, ω, rp, sr, ψ, dψ) * cis(m * (Omega_p(rs, rs) * tp(rp, rs, sr) - phi_p(rp, rs, sr)))
end

"""
    integrand_alpha(l, m, rs, sr, ψ, dψ)

Returns a callable `(ω, r) -> value`, the full (Wronskian-free) α(ω)
integrand for one branch (`sr`) of the homoclinic orbit. `ψ`, `dψ` are the
homogeneous-solution callables (e.g. as returned by `regge_wheeler_in`/
`zerilli_in`/`regge_wheeler_up`/`zerilli_up`). "Wronskian-free" because the
`1/(2iω A_in)` normalization is applied separately by the caller, once per
ω, rather than inside the integrand evaluated at every quadrature node.
"""
function integrand_alpha(l, m, rs, sr, ψ, dψ)
    return (ω, r) -> sr * Hp(l, m, rs, ω, r, sr, ψ(r), dψ(r)) * cis(tp(r, rs, sr) * (ω - m * Omega_p(rs, rs)))
end

"""
    integrand_alpha_amplitude_phase(l, m, rs, sr, ψ, dψ, ω)

Returns `(amplitude, phase)` callables of `r` such that `amplitude(r) *
cis(phase(r))` equals `integrand_alpha(l, m, rs, sr, ψ, dψ)(ω, r)`.

`Hp`'s own phase factor `exp(im(Ωs tp - φp))` and the outer
`exp(i tp (ω - mΩs))` factor share an `Ωs tp` cross-term that cancels
exactly, leaving the combined phase

    phase(r) = ω tp(r,rs,sr) - m φp(r,rs,sr)

(real for real ω). This factorization -- amplitude times a single,
explicit real phase -- is what makes the Levin quadrature (which needs
the oscillatory kernel given explicitly, see `Quadrature/LevinOscillatory.jl`)
applicable here.
"""
function integrand_alpha_amplitude_phase(l, m, rs, sr, ψ, dψ, ω)
    amplitude(r) = sr * Hp_amplitude(l, m, rs, ω, r, sr, ψ(r), dψ(r))
    phase(r) = ω * tp(r, rs, sr) - m * phi_p(r, rs, sr)
    return amplitude, phase
end
