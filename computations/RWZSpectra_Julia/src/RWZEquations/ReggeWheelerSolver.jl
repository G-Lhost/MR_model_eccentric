"""
Homogeneous Regge-Wheeler solvers in hyperboloidal-slicing (HS)
coordinates: near-horizon/near-infinity series glued to a numerical
solution of the first-order system in between, with asymptotic matching
when the requested evaluation radius extends past the series' domain of
validity.
"""

"""
    regge_wheeler_in_rescaled(l, ω, r1g; kwargs...)

Rescaled ("res") "in" solution ψ(r), dψ/dr(r) of the Regge-Wheeler
equation, from the horizon out to `r1g` (no far-field asymptotic
matching). Returns `(ψ, dψ, rin)`.
"""
function regge_wheeler_in_rescaled(l, ω, r1g; horizon_tol::Real=1e-13, ode_reltol::Real=1e-12, ode_abstol::Real=1e-12, ode_maxiters::Integer=10^5)
    rp = RP
    cInH, rin = bchor_minus_rw(l, ω; tol=horizon_tol)
    ψhor, dψhor = series_horizon_functions(cInH, rp)

    function rhs!(du, u, _p, r)
        du[1] = u[2]
        du[2] = -hs_p(r, -1, ω) * u[2] - q_regge_wheeler(l, r) * u[1]
    end
    u0 = [ψhor(rin), dψhor(rin)]
    sol = solve_hs_ode(rhs!, u0, (rin, r1g); reltol=ode_reltol, abstol=ode_abstol, maxiters=ode_maxiters)

    ψ = r -> r <= rin ? ψhor(r) : sol(r)[1]
    dψ = r -> r <= rin ? dψhor(r) : sol(r)[2]
    return ψ, dψ, rin
end

"""
    regge_wheeler_up_rescaled(l, ω, r2g; kwargs...)

Rescaled "up" solution ψ(r), dψ/dr(r) of the Regge-Wheeler equation, from
infinity down to `r2g`. Returns `(ψ, dψ, rout)`.
"""
function regge_wheeler_up_rescaled(l, ω, r2g; infinity_tol::Real=1e-13, ode_reltol::Real=1e-12, ode_abstol::Real=1e-12, ode_maxiters::Integer=10^5)
    cOutinf, rout = bcinf_plus_rw(l, ω; tol=infinity_tol)
    ψinf, dψinf = series_infinity_functions(cOutinf)

    function rhs!(du, u, _p, r)
        du[1] = u[2]
        du[2] = -hs_p(r, 1, ω) * u[2] - q_regge_wheeler(l, r) * u[1]
    end
    u0 = [ψinf(rout), dψinf(rout)]
    sol = solve_hs_ode(rhs!, u0, (rout, r2g); reltol=ode_reltol, abstol=ode_abstol, maxiters=ode_maxiters)

    ψ = r -> r >= rout ? ψinf(r) : sol(r)[1]
    dψ = r -> r >= rout ? dψinf(r) : sol(r)[2]
    return ψ, dψ, rout
end

"""
    regge_wheeler_in(l, ω, r1g; kwargs...)

Full (physical, non-rescaled) "in" solution R^in(r), dR^in/dr(r) of the
Regge-Wheeler equation. Valid from the horizon out to `r1g`; if `r1g`
extends past the outer boundary-condition radius `rout`, the solution is
matched there onto the outgoing/ingoing asymptotic expansions so it
remains valid arbitrarily far out.

Returns `(R, dR, rin, rout)`: `R`, `dR` are callables; if `r1g < rout`,
they are only meant to be evaluated up to `r1g` -- `rout` is returned
regardless for diagnostic purposes, but no asymptotic matching is
performed in that case.
"""
function regge_wheeler_in(l, ω, r1g; horizon_tol::Real=1e-13, infinity_tol::Real=1e-13, ode_reltol::Real=1e-12, ode_abstol::Real=1e-12, ode_maxiters::Integer=10^5)
    rp = RP

    cInH, rin = bchor_minus_rw(l, ω; tol=horizon_tol)
    ψhor, dψhor = series_horizon_functions(cInH, rp)

    cOutPlus, routplus = bcinf_plus_rw(l, ω; tol=infinity_tol)
    cOutMin, routmin = bcinf_minus_rw(l, ω; tol=infinity_tol)
    rout = max(routplus, routmin)

    ψinfplus, dψinfplus = series_infinity_functions(cOutPlus)
    ψinfmin, dψinfmin = series_infinity_functions(cOutMin)
    Rinfplus, dRinfplus = asymptotic_R_functions(ψinfplus, dψinfplus, ω, 1, rp)
    Rinfmin, dRinfmin = asymptotic_R_functions(ψinfmin, dψinfmin, ω, -1, rp)

    function rhs!(du, u, _p, r)
        du[1] = u[2]
        du[2] = -hs_p(r, -1, ω) * u[2] - q_regge_wheeler(l, r) * u[1]
    end
    u0 = [ψhor(rin), dψhor(rin)]

    if r1g >= rout
        sol = solve_hs_ode(rhs!, u0, (rin, rout); reltol=ode_reltol, abstol=ode_abstol, maxiters=ode_maxiters)
        ψin = r -> sol(r)[1]
        dψin = r -> sol(r)[2]

        A = [Rinfplus(rout) Rinfmin(rout); dRinfplus(rout) dRinfmin(rout)]
        rhsvec = [
            cis(-ω * tortoise(rout)) * ψin(rout),
            cis(-ω * tortoise(rout)) * ((-im * ω * rout / (rout - rp)) * ψin(rout) + dψin(rout)),
        ]
        Bref, Binc = A \ rhsvec

        R = function (r)
            if r <= rout
                r >= rin ? cis(-ω * tortoise(r)) * ψin(r) : cis(-ω * tortoise(r)) * ψhor(r)
            else
                Bref * Rinfplus(r) + Binc * Rinfmin(r)
            end
        end
        dR = function (r)
            if r <= rout
                if r >= rin
                    cis(-ω * tortoise(r)) * ((-im * ω * r / (r - rp)) * ψin(r) + dψin(r))
                else
                    cis(-ω * tortoise(r)) * ((-im * ω * r / (r - rp)) * ψhor(r) + dψhor(r))
                end
            else
                Bref * dRinfplus(r) + Binc * dRinfmin(r)
            end
        end
        return R, dR, rin, rout
    else
        sol = solve_hs_ode(rhs!, u0, (rin, r1g); reltol=ode_reltol, abstol=ode_abstol, maxiters=ode_maxiters)
        ψin = r -> sol(r)[1]
        dψin = r -> sol(r)[2]

        R = r -> r <= rin ? cis(-ω * tortoise(r)) * ψhor(r) : cis(-ω * tortoise(r)) * ψin(r)
        dR = function (r)
            r <= rin ? cis(-ω * tortoise(r)) * ((-im * ω * r / (r - rp)) * ψhor(r) + dψhor(r)) :
            cis(-ω * tortoise(r)) * ((-im * ω * r / (r - rp)) * ψin(r) + dψin(r))
        end
        return R, dR, rin, rout
    end
end

"""
    regge_wheeler_up(l, ω, r2g; kwargs...)

Full (physical, non-rescaled) "up" solution R^up(r), dR^up/dr(r) of the
Regge-Wheeler equation. Returns `(R, dR, rin, rout)`.
"""
function regge_wheeler_up(l, ω, r2g; horizon_tol::Real=1e-13, infinity_tol::Real=1e-13, ode_reltol::Real=1e-12, ode_abstol::Real=1e-12, ode_maxiters::Integer=10^5)
    rp = RP

    cOutinf, rout = bcinf_plus_rw(l, ω; tol=infinity_tol)
    ψinf, dψinf = series_infinity_functions(cOutinf)

    cInHplus, rinplus = bchor_plus_rw(l, ω; tol=horizon_tol)
    cInHmin, rinmin = bchor_minus_rw(l, ω; tol=horizon_tol)
    rin = max(rinplus, rinmin)

    ψhorplus, dψhorplus = series_horizon_functions(cInHplus, rp)
    ψhormin, dψhormin = series_horizon_functions(cInHmin, rp)
    Rhorplus, dRhorplus = asymptotic_R_functions(ψhorplus, dψhorplus, ω, 1, rp)
    Rhormin, dRhormin = asymptotic_R_functions(ψhormin, dψhormin, ω, -1, rp)

    function rhs!(du, u, _p, r)
        du[1] = u[2]
        du[2] = -hs_p(r, 1, ω) * u[2] - q_regge_wheeler(l, r) * u[1]
    end
    u0inf = [ψinf(rout), dψinf(rout)]

    if r2g >= rout
        R = r -> cis(ω * tortoise(r)) * ψinf(r)
        dR = r -> cis(ω * tortoise(r)) * ((im * ω * r / (r - rp)) * ψinf(r) + dψinf(r))
        return R, dR, rin, rout
    elseif r2g <= rin
        sol = solve_hs_ode(rhs!, u0inf, (rout, rin); reltol=ode_reltol, abstol=ode_abstol, maxiters=ode_maxiters)
        ψup = r -> sol(r)[1]
        dψup = r -> sol(r)[2]

        A = [Rhorplus(rin) Rhormin(rin); dRhorplus(rin) dRhormin(rin)]
        rhsvec = [
            cis(ω * tortoise(rin)) * ψup(rin),
            cis(ω * tortoise(rin)) * ((im * ω * rin / (rin - rp)) * ψup(rin) + dψup(rin)),
        ]
        Cinc, Cref = A \ rhsvec

        R = function (r)
            if r >= rin
                r <= rout ? cis(ω * tortoise(r)) * ψup(r) : cis(ω * tortoise(r)) * ψinf(r)
            else
                Cinc * Rhorplus(r) + Cref * Rhormin(r)
            end
        end
        dR = function (r)
            if r >= rin
                if r <= rout
                    cis(ω * tortoise(r)) * ((im * ω * r / (r - rp)) * ψup(r) + dψup(r))
                else
                    cis(ω * tortoise(r)) * ((im * ω * r / (r - rp)) * ψinf(r) + dψinf(r))
                end
            else
                Cinc * dRhorplus(r) + Cref * dRhormin(r)
            end
        end
        return R, dR, rin, rout
    else
        sol = solve_hs_ode(rhs!, u0inf, (rout, r2g); reltol=ode_reltol, abstol=ode_abstol, maxiters=ode_maxiters)
        ψup = r -> sol(r)[1]
        dψup = r -> sol(r)[2]

        R = r -> r > rout ? cis(ω * tortoise(r)) * ψinf(r) : cis(ω * tortoise(r)) * ψup(r)
        dR = function (r)
            r > rout ? cis(ω * tortoise(r)) * ((im * ω * r / (r - rp)) * ψinf(r) + dψinf(r)) :
            cis(ω * tortoise(r)) * ((im * ω * r / (r - rp)) * ψup(r) + dψup(r))
        end
        return R, dR, rin, rout
    end
end

"""
    regge_wheeler_up_near_horizon(l, ω, ψup, dψup)

Given an already-computed "up" rescaled solution `(ψup, dψup)`, decomposes
it near the horizon into its outgoing/ingoing (incident/reflected)
components. Returns `((Rinc, dRinc), (Rref, dRref), (rin, rout), (Cinc,
Cref))`.
"""
function regge_wheeler_up_near_horizon(l, ω, ψup, dψup; horizon_tol::Real=1e-13, infinity_tol::Real=1e-13)
    rp = RP

    cOutinf, rout = bcinf_plus_rw(l, ω; tol=infinity_tol)

    cInHplus, rinplus = bchor_plus_rw(l, ω; tol=horizon_tol)
    cInHmin, rinmin = bchor_minus_rw(l, ω; tol=horizon_tol)
    rin = max(rinplus, rinmin)

    ψhorplus, dψhorplus = series_horizon_functions(cInHplus, rp)
    ψhormin, dψhormin = series_horizon_functions(cInHmin, rp)
    Rhorplus, dRhorplus = asymptotic_R_functions(ψhorplus, dψhorplus, ω, 1, rp)
    Rhormin, dRhormin = asymptotic_R_functions(ψhormin, dψhormin, ω, -1, rp)

    A = [Rhorplus(rin) Rhormin(rin); dRhorplus(rin) dRhormin(rin)]
    rhsvec = [
        cis(ω * tortoise(rin)) * ψup(rin),
        cis(ω * tortoise(rin)) * ((im * ω * rin / (rin - rp)) * ψup(rin) + dψup(rin)),
    ]
    Cinc, Cref = A \ rhsvec

    return (r -> Cinc * Rhorplus(r), r -> Cinc * dRhorplus(r)),
    (r -> Cref * Rhormin(r), r -> Cref * dRhormin(r)),
    (rin, rout), (Cinc, Cref)
end
