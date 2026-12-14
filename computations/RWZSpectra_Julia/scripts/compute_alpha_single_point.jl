#!/usr/bin/env julia
"""
CLI entry point for computing α(ω) at a *single* (l, m, e, ω) point with
full control over precision -- the tool to use when you specifically need
the `BigFloat` extended-precision retry to work correctly (e.g. far from
resonance, where α(ω) is the result of very deep cancellation).

Unlike `compute_homoclinic_in.jl` (which builds its eccentricity/ω grid in
`Float64`, fine for the common near-resonance case), this script parses
`ECC`/`OMEGA` as *exact* rationals -- required for the extended-precision
retry to genuinely benefit from working past Float64's own ~16 digits: see
the IMPORTANT note in `src/AlphaHomoclinic.jl`'s module docstring.
`BigFloat(rs)` where `rs` was already rounded to `Float64` cannot recover
precision that is already lost, it only zero-pads the rounded value.

Usage:

    julia --project=. scripts/compute_alpha_single_point.jl PART L M ECC OMEGA [MAX_PRECISION] [START_PRECISION]

  * `PART`            -- `In` or `Up`.
  * `L`, `M`           -- angular numbers (positive integers, `M <= L`).
  * `ECC`              -- eccentricity, as an exact value: `1/10`, `0.1`,
                           or a bare integer. Decimal strings are converted
                           to an exact fraction (`0.1` -> `1//10`), *not*
                           rounded through `Float64`.
  * `OMEGA`            -- frequency ω, same exact-value syntax as `ECC`
                           (e.g. `-1/4`).
  * `MAX_PRECISION`    -- ceiling for the `BigFloat` retry ladder, in
                           decimal digits (default `50`). Each rung beyond
                           `40` costs on the order of tens of minutes with
                           `Vern9` -- see the README's "Known limitations".
  * `START_PRECISION`  -- first rung's target precision (default `30`,
                           matching the Mathematica implementation's own
                           `defaultprecision`).

Prints progress for the Float64 pass and every `BigFloat` retry rung (each
can take a long time; this is `flush`ed immediately so a redirected/piped
run does not look hung), then the final α(ω) and the corresponding Fourier
mode `i·α(ω)/(ω - mΩs)` (the quantity the main pipeline's CSV output uses).

Example (the case that resolved this package's long-standing far-from-
resonance discrepancy):

    julia --project=. scripts/compute_alpha_single_point.jl In 2 2 1/10 -1/4 50
"""

using RWZAlpha

"""
    parse_exact_value(s)

Parses `s` into an exact `Rational{BigInt}` (or `BigInt` for a bare
integer): `"1/10"` -> `1//10`, `"0.1"` -> `1//10` (via exact decimal
digit-counting, *not* `parse(Float64, s)` followed by `rationalize`, which
would round-trip through Float64 and defeat the entire point), `"-1/4"` ->
`-1//4`, `"3"` -> `3`.
"""
function parse_exact_value(s::AbstractString)
    s = strip(s)
    if occursin('/', s)
        num_str, den_str = split(s, '/')
        return parse(BigInt, num_str) // parse(BigInt, den_str)
    elseif occursin('.', s)
        neg = startswith(s, "-")
        s2 = neg ? s[2:end] : s
        int_part, frac_part = split(s2, '.')
        digits = length(frac_part)
        numerator = parse(BigInt, (isempty(int_part) ? "0" : int_part) * frac_part)
        value = numerator // BigInt(10)^digits
        return neg ? -value : value
    else
        return parse(BigInt, s)
    end
end

function parse_cli_args(argv)
    length(argv) >= 5 || error(
        "Usage: compute_alpha_single_point.jl PART L M ECC OMEGA [MAX_PRECISION] [START_PRECISION]",
    )
    part = Symbol(argv[1])
    part in (:In, :Up) || error("PART must be In or Up, got $(argv[1])")
    l = parse(Int, argv[2])
    m = parse(Int, argv[3])
    e = parse_exact_value(argv[4])
    ω = parse_exact_value(argv[5])
    max_precision = length(argv) >= 6 ? parse(Int, argv[6]) : 50
    start_precision = length(argv) >= 7 ? parse(Int, argv[7]) : 30
    return (; part, l, m, e, ω, max_precision, start_precision)
end

const cli = parse_cli_args(ARGS)

rs = (6 + 2 * cli.e) // (1 + cli.e)  # exact rational, matching (6+2e)/(1+e)

println("Parameters:")
println("  part            = ", cli.part)
println("  l, m            = ", cli.l, ", ", cli.m)
println("  e (exact)       = ", cli.e, "  (", Float64(cli.e), ")")
println("  rs (exact)      = ", rs, "  (", Float64(rs), ")")
println("  ω (exact)       = ", cli.ω, "  (", Float64(cli.ω), ")")
println("  start_precision = ", cli.start_precision)
println("  max_precision   = ", cli.max_precision)
flush(stdout)

invW = wronskian_inverse_interpolant(cli.l)
compute_fn = cli.part === :In ? compute_alpha_in : compute_alpha_up

t0 = time()
val = compute_fn(cli.l, cli.m, rs, cli.ω, invW, 0.0;
    start_precision=cli.start_precision, max_precision=cli.max_precision, verbose=true)
elapsed = time() - t0

Ωs = RWZAlpha.Omega_p(Float64(rs), Float64(rs))
detuning = Float64(cli.ω) - cli.m * Ωs
fourier_mode = detuning == 0 ? complex(NaN, NaN) : im * val / detuning

println()
println("alpha(ω)      = ", val, "  (|alpha| = ", abs(val), ")")
println("Fourier mode  = ", fourier_mode, "  (i*alpha/(ω - mΩs))")
println("Done in ", round(elapsed; digits=1), " s.")
