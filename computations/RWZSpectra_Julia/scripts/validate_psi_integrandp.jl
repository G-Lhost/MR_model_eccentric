#!/usr/bin/env julia
"""
Validation data generator for a fixed, physically-consistent test case:

    l=2, m=2, rs=5, ra=10, sr=1, rtest=7

`rs=5` exactly reproduces the physical apoapsis relation `ra =
apoapsis(rs) = 2rs/(rs-4) = 10`, so this is a genuine geodesic
configuration, not an arbitrary synthetic one -- chosen for its round
numbers, not because the physics is special.

For `omega` ranging over `-1:1/100:1`, this script computes and saves:

  * `psi(rtest)`, `dpsi(rtest)` -- the "in" homogeneous solution (Zerilli,
    since `l+m=4` is even) and its derivative, evaluated at `rtest=7`
    (comfortably inside `[rs, ra]`, away from both boundaries).
  * the integral of `integrandp` (the `sr=+1` branch of the α(ω)
    integrand, matching `RWZAlpha.integrand_alpha(l, m, rs, 1, psi, dpsi)`)
    over two disjoint sub-domains of `[rs, ra]`:
      - `[5, 5.1]`, touching the periapsis `rs` -- integrated the same way
        the main pipeline does (Levin quadrature with the analytic
        `zero_at_a` boundary limit, see `AlphaHomoclinic.jl`), since the
        phase diverges logarithmically there.
      - `[6, 7]`, a regular sub-domain touching neither boundary --
        integrated independently via adaptive Gauss-Kronrod (`QuadGK.jl`)
        directly on the combined integrand, as a cross-check against the
        Levin/amplitude-phase machinery used elsewhere.

The full integral of `integrandp` over `[rs, ra]` is analytically
convergent; these two sub-domains are a diagnostic subset of it, not the
full thing.

Output: `validation/psi_integrandp_l2m2_rs5_ra10_rtest7.csv`, columns
`omega,Re_psi,Im_psi,Re_dpsi,Im_dpsi,Re_integral_5_5p1,Im_integral_5_5p1,Re_integral_6_7,Im_integral_6_7`.
"""

using RWZAlpha
using CSV
using DataFrames

l, m = 2, 2
rs, ra = 5.0, 10.0
sr = 1
rtest = 7.0

apoapsis_check = RWZAlpha.apoapsis(rs)
isapprox(apoapsis_check, ra) ||
    error("rs=$rs does not give ra=apoapsis(rs)=$apoapsis_check; expected ra=$ra")

ωgrid = -1.0:0.01:1.0

rows = NamedTuple[]
for ω in ωgrid
    local ψ, dψ
    try
        ψ, dψ, _, _ = RWZAlpha.zerilli_in(l, ω, ra)
    catch e
        @warn "homogeneous solution failed at ω=$ω" exception = e
        continue
    end

    ψ_rtest = ψ(rtest)
    dψ_rtest = dψ(rtest)

    integrandp = RWZAlpha.integrand_alpha(l, m, rs, sr, ψ, dψ)
    ampp, phasep = RWZAlpha.integrand_alpha_amplitude_phase(l, m, rs, sr, ψ, dψ, ω)

    int_near_rs = RWZAlpha.levin_integrate_global_adaptive(ampp, phasep, rs, rs + 0.1; zero_at_a=true)
    int_6_7 = RWZAlpha.adaptive_gauss_kronrod(r -> integrandp(ω, r), 6.0, 7.0; rtol=1e-10)

    push!(rows, (
        omega=ω,
        Re_psi=real(ψ_rtest), Im_psi=imag(ψ_rtest),
        Re_dpsi=real(dψ_rtest), Im_dpsi=imag(dψ_rtest),
        Re_integral_5_5p1=real(int_near_rs), Im_integral_5_5p1=imag(int_near_rs),
        Re_integral_6_7=real(int_6_7), Im_integral_6_7=imag(int_6_7),
    ))
    println("ω=$(round(ω, digits=2)) done")
    flush(stdout)
end

df = DataFrame(rows)
out_path = joinpath(@__DIR__, "..", "validation", "psi_integrandp_l2m2_rs5_ra10_rtest7.csv")
mkpath(dirname(out_path))
CSV.write(out_path, df)
println("Wrote $(nrow(df)) rows to $out_path")
