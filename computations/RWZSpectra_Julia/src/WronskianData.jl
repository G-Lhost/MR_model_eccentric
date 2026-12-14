"""
The factor 1/(2iω A_in(ω)) that rescales the integrated α(ω) piece into
its final value (see `_integrate_alpha_branches` in `AlphaHomoclinic.jl`).
`A_in(ω)` is the standard transmission amplitude of the "in" homogeneous
solution: normalized to unit amplitude purely ingoing at the horizon
(`R^in ~ e^{-iωr*}` as `r* -> -∞`), `R^in`'s asymptotic form at infinity is
`R^in ~ B_ref e^{iωr*} + B_inc e^{-iωr*}`, and `A_in ≡ B_inc`. It depends
only on the angular number `l` (not on `m`, the eccentricity, or the
orbit), so it is worth caching -- either as a lookup against a
pre-tabulated grid (fast: no ODE solve per query, see
`wronskian_inverse_interpolant`) or, when no such table is available for a
given `l`, computed directly and memoized per `ω` (see
`compute_wronskian_inverse`).
"""

using CSV
using Interpolations

"""
    default_wronskian_data_dir()

Directory bundled with the package containing `OneOver2iwAinData<l>.csv`
files.
"""
default_wronskian_data_dir() = joinpath(@__DIR__, "..", "data")

"""
    parse_wolfram_real(s, ::Type{T}=Float64)

Parse a real number written in one of the formats found in the
Wolfram-exported CSV files, into the target type `T`:

  * an exact rational literal, e.g. `"-11999/2000"` -- parsed via `BigInt`
    numerator/denominator so the division to `T` is correctly rounded
    even when `T` is `BigFloat` (not pre-rounded through `Float64`).
  * an arbitrary-precision real literal with an explicit precision suffix
    separated by a backtick, e.g. `` "-0.0155...`172.85..." `` (the digits
    after the backtick are the *precision* of the literal, not part of its
    value). The tabulated data is genuinely accurate to ~170 decimal
    digits -- this is a lossless re-parse of the original
    arbitrary-precision Wolfram export, not a re-derivation -- so calling
    this with `T=BigFloat` (at a sufficiently high ambient `precision`,
    see `wronskian_inverse_interpolant`) recovers far more than the
    `T=Float64` default's ~16 digits.
  * either of the above with a trailing `*^N` scientific-notation exponent
    (Wolfram's `InputForm` for `×10^N`), e.g.
    `` "5.349...`294.05*^-7" `` for a value of order `1e-7`. This suffix
    appears specifically for tabulated values far from typical O(1)-O(0.1)
    magnitude -- confirmed to matter in practice: `1/(2iω A_in(ω))` is
    itself ~1e-7 near `ω=0`, and silently dropping this exponent (treating
    the mantissa as the whole value) was found to make `invW(ω)` wrong by
    the corresponding power of 10 for exactly such ω, propagating directly
    into a many-orders-of-magnitude-wrong α(ω) despite every other part of
    the pipeline being individually correct.
"""
function parse_wolfram_real(s::AbstractString, ::Type{T}=Float64) where {T<:Real}
    exp_range = findfirst("*^", s)
    body, exponent = if exp_range === nothing
        s, 0
    else
        SubString(s, 1, first(exp_range) - 1), parse(Int, SubString(s, last(exp_range) + 1, lastindex(s)))
    end

    tick = findfirst('`', body)
    mantissa = tick === nothing ? body : SubString(body, 1, tick - 1)
    slash = findfirst('/', mantissa)
    value = if slash === nothing
        parse(T, mantissa)
    else
        num = parse(BigInt, SubString(mantissa, 1, slash - 1))
        den = parse(BigInt, SubString(mantissa, slash + 1, lastindex(mantissa)))
        T(num) / T(den)
    end

    return exponent == 0 ? value : value * T(10)^exponent
end

"""
    load_wronskian_table(l; directory, T=Float64)

Reads `OneOver2iwAinData<l>.csv` and returns `(omega, value)` with `omega`
sorted ascending and `value[i] = Re + im*Im` the tabulated
1/(2iω A_in(ω)) at `omega[i]`, parsed into `T`/`Complex{T}` (see
`parse_wolfram_real`).
"""
function load_wronskian_table(l::Integer; directory::AbstractString=default_wronskian_data_dir(), T::Type=Float64)
    path = joinpath(directory, "OneOver2iwAinData$(l).csv")
    isfile(path) || throw(ArgumentError("Wronskian data file not found: $path"))

    tbl = CSV.File(path; types=String)
    colnames = String.(propertynames(tbl))
    recol = Symbol("Re(1/(2IwAin_$(l)))")
    imcol = Symbol("Im(1/(2IwAin_$(l)))")
    (:omega in propertynames(tbl) && String(recol) in colnames && String(imcol) in colnames) ||
        throw(ArgumentError("Unexpected columns in $path: $colnames"))

    n = length(tbl)
    n == 0 && throw(ArgumentError("No data rows in $path"))

    omega = Vector{T}(undef, n)
    value = Vector{Complex{T}}(undef, n)
    for (i, row) in enumerate(tbl)
        omega[i] = parse_wolfram_real(row.omega, T)
        re = parse_wolfram_real(getproperty(row, recol), T)
        im_ = parse_wolfram_real(getproperty(row, imcol), T)
        value[i] = complex(re, im_)
    end

    order = sortperm(omega)
    return omega[order], value[order]
end

"""
    compute_wronskian_inverse(l, ω; horizon_tol=1e-13, infinity_tol=1e-13,
                               ode_reltol=1e-12, ode_abstol=1e-12, ode_maxiters=10^5)

Computes 1/(2iω A_in(ω)) directly, without any tabulated data: solves the
homogeneous "in" Regge-Wheeler equation from the horizon outward and reads
`B_inc` -- the coefficient of the ingoing-at-infinity asymptotic piece --
off its match onto the infinity expansion. This is the same asymptotic
match `regge_wheeler_in` performs internally when its own requested
evaluation radius extends past the outer boundary-condition radius; this
function does only that part, without also building the `R(r)`/`dR(r)`
callables `regge_wheeler_in` returns.

Regge-Wheeler (odd-parity) is used regardless of which parity the caller
actually needs α(ω) for: `A_in(ω)` is a property of the physical
transmission/reflection problem, not of which of the two
(Chandrasekhar-related) equations happens to describe it, so it is the
same for Regge-Wheeler and Zerilli at a given `l` -- confirmed by this
function matching the tabulated data (which serves both parities at a
given `l` from a single file) to ~1e-12 relative error or better, see
`test/test_wronskian.jl`.

Costs about as much as one `regge_wheeler_in` call (a full ODE solve) --
i.e. this is not remotely as cheap as a table lookup, which is why
`wronskian_inverse_interpolant` only falls back to it (with memoization)
when no tabulated file is available for `l`.
"""
function compute_wronskian_inverse(l::Integer, ω::Real;
    horizon_tol::Real=1e-13, infinity_tol::Real=1e-13,
    ode_reltol::Real=1e-12, ode_abstol::Real=1e-12, ode_maxiters::Integer=10^5)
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
    sol = solve_hs_ode(rhs!, u0, (rin, rout); reltol=ode_reltol, abstol=ode_abstol, maxiters=ode_maxiters)
    ψin = r -> sol(r)[1]
    dψin = r -> sol(r)[2]

    A = [Rinfplus(rout) Rinfmin(rout); dRinfplus(rout) dRinfmin(rout)]
    rhsvec = [
        cis(-ω * tortoise(rout)) * ψin(rout),
        cis(-ω * tortoise(rout)) * ((-im * ω * rout / (rout - rp)) * ψin(rout) + dψin(rout)),
    ]
    _, Binc = A \ rhsvec
    return 1 / (2im * ω * Binc)
end

"""
    wronskian_inverse_interpolant(l; directory=default_wronskian_data_dir())

Returns a function `ω -> 1/(2iω A_in(ω))` (complex) for angular number `l`.

When `OneOver2iwAinData<l>.csv` exists in `directory`, interpolates it: a
cubic spline when the tabulated ω grid is, to numerical tolerance,
uniformly spaced (the case for the shipped data), piecewise-linear
otherwise, with linear extrapolation (and a rate-limited warning) for
queries outside the tabulated range.

When no such file exists for `l` (e.g. an angular number the shipped data
doesn't cover), falls back to `compute_wronskian_inverse` -- a direct
per-`ω` computation, memoized in a `Dict` closed over by the returned
function so repeated queries at the same `ω` (common: threshold-probing,
retries across precision tiers) are not recomputed. A warning is emitted
once, since this fallback is far more expensive per new `ω` than the
tabulated lookup (a full ODE solve each time, not a table read).

Always evaluated in `Float64`, regardless of the type of `ω` passed in
(converted internally): this factor does not appear inside the α(ω)
integrand -- it only rescales the already-integrated result once at the
end (see `_integrate_alpha_branches` in `AlphaHomoclinic.jl`) -- so its own
precision does not need to track the extended-precision retry ladder's
target precision, and a `BigFloat` version of it would only cost time for
no accuracy benefit.
"""
function wronskian_inverse_interpolant(l::Integer; directory::AbstractString=default_wronskian_data_dir())
    path = joinpath(directory, "OneOver2iwAinData$(l).csv")
    if !isfile(path)
        @warn "No tabulated Wronskian data for l=$l at $path; falling back to direct per-ω computation (memoized, but each new ω costs a full ODE solve)"
        cache = Dict{Float64,ComplexF64}()
        # Guarded by a lock because the returned closure is called from
        # multiple threads by the threaded threshold search
        # (`find_threshold`/`find_threshold_dichotomy` in `OmegaGrid.jl`):
        # concurrent `get!` insertions into a plain `Dict` can interleave
        # with its rehashing and corrupt it. The lock is held across the
        # `compute_wronskian_inverse` call rather than only around the
        # lookup/insert, so concurrent probes at the *same* new ω compute
        # it once instead of racing to duplicate a full ODE solve; probes
        # at distinct ω do serialize on this, but the tabulated path above
        # (the normal case) never reaches here, and serializing a
        # once-per-ω ODE solve is far cheaper than the alternative of
        # corrupting the cache.
        lock = ReentrantLock()
        return function (ω::Real)
            ω64 = Float64(ω)
            Base.@lock lock begin
                get!(cache, ω64) do
                    compute_wronskian_inverse(l, ω64)
                end
            end
        end
    end

    omega, value = load_wronskian_table(l; directory=directory, T=Float64)

    steps = diff(omega)
    is_uniform = maximum(abs, steps .- steps[1]) < 1e-9 * abs(steps[1])

    re_vals = real.(value)
    im_vals = imag.(value)

    if is_uniform
        grid = range(first(omega), last(omega); length=length(omega))
        itp_re = extrapolate(scale(interpolate(re_vals, BSpline(Cubic(Line(OnGrid())))), grid), Line())
        itp_im = extrapolate(scale(interpolate(im_vals, BSpline(Cubic(Line(OnGrid())))), grid), Line())
    else
        @warn "Non-uniform ω grid for l=$l Wronskian table; falling back to linear interpolation"
        itp_re = extrapolate(interpolate((omega,), re_vals, Gridded(Linear())), Line())
        itp_im = extrapolate(interpolate((omega,), im_vals, Gridded(Linear())), Line())
    end

    ωmin, ωmax = first(omega), last(omega)
    return function (ω::Real)
        ω64 = Float64(ω)
        if ω64 < ωmin || ω64 > ωmax
            @warn "ω=$ω64 outside tabulated Wronskian range [$ωmin, $ωmax] for l=$l; extrapolating linearly" maxlog = 5
        end
        return complex(itp_re(ω64), itp_im(ω64))
    end
end
