#!/usr/bin/env julia
"""
CLI entry point for the homoclinic-orbit, "in"-solution α(ω) pipeline,
computing *every* `m` from `l` down to `1` for a given `l` -- mirroring
what `homoclinic/ComputeChomoclinicInMacAir.wls` itself does (`ListModes`
loops over all `m` for the requested `l`; `m = 0` and negative `m` are not
computed, relying on the `(l,m) ↔ (l,-m)` complex-conjugate symmetry of
the source and on `m = 0` not contributing -- see `mode_list` in
`RunHomoclinic.jl`) -- and built from *exact*-rational eccentricity/ω-grid
parameters like `compute_homoclinic_in_single_mode.jl`, so the `BigFloat`
extended-precision retry genuinely benefits from them (see the IMPORTANT
note in `src/AlphaHomoclinic.jl`'s module docstring).

This is identical to `compute_homoclinic_in_single_mode.jl` except it has
no `M` argument and computes `mode_list(L)` (all of them) instead of a
single mode -- use the single-mode script instead when only one `m` is
actually needed, since computing every mode multiplies the cost by `l`.

Usage:

    julia --project=. scripts/compute_homoclinic_in_all_modes.jl L ECC OMEGA_CUTOFF DELTA_OMEGA [MIN_PRECISION] [MAX_PRECISION] [ORDER_OF_MAGNITUDE_DIVISOR] [OUTPUT_DIR] [N_WORKERS] [EXTENDED_PRECISION_RETRY] [CHUNK_SIZE]

  * `L`            -- angular number (positive integer); every
                       `m = L, L-1, ..., 1` is computed.
  * `ECC`          -- eccentricity, as an exact value: `1/10`, `0.1`, or a
                       bare integer (same exact-value syntax as
                       `compute_alpha_single_point.jl`'s `ECC`/`OMEGA`).
  * `OMEGA_CUTOFF` -- maximum |ω| to tabulate, same exact-value syntax.
  * `DELTA_OMEGA`  -- ω grid spacing, same exact-value syntax.
  * `MIN_PRECISION` -- first rung's target precision for the `BigFloat`
                        retry ladder (default `30`, matching the original
                        Wolfram pipeline's `defaultprecision`).
  * `MAX_PRECISION` -- ceiling for the `BigFloat` retry ladder (default
                        `60`, the original Wolfram pipeline's own
                        `maxprecision` for "In"). Most points never reach
                        this ladder at all -- a fast `Double64` tier is
                        tried first (see `AlphaHomoclinic.jl`'s module
                        docstring) -- but the (typically small) fraction
                        with deep enough cancellation that `Double64` can't
                        be trusted still cost tens of seconds to a few
                        minutes per rung beyond `40`; see the README's
                        "Known limitations"/"Cost" sections before raising
                        this for a wide ω_cutoff/fine Δω grid, and remember
                        this multiplies across every `m` computed here.
  * `ORDER_OF_MAGNITUDE_DIVISOR` -- per-mode noise floor divisor (default
                        `1e12`, matching `OrderOfMagnitudeIn` in the
                        original scripts): the noise floor used by
                        `find_threshold` to decide where α(ω) has decayed
                        far enough from resonance to stop being tabulated
                        is `abs(alpha_s(...)) / ORDER_OF_MAGNITUDE_DIVISOR`
                        -- found *per mode*, since `alpha_s` depends on `m`.
  * `OUTPUT_DIR`   -- where to write the CSV/flag files (default: `.`).
  * `N_WORKERS`    -- number of local worker processes to add via
                       `addprocs` before running (default: 0, i.e. serial).
  * `EXTENDED_PRECISION_RETRY` -- `true` (default) or `false`. `false`
                       computes every grid point at plain `Float64`
                       (`MachinePrecision`) only, skipping both the
                       `Double64` and `BigFloat` tiers entirely -- fast and
                       matches Wolfram's `MachinePrecision` mode, but the
                       97-point comparison in the README found plain
                       `Float64` alone silently wrong (not just imprecise)
                       for some points even after the `Double64`-tier fix
                       (see `_compute_alpha`'s docstring in
                       `AlphaHomoclinic.jl`); use this only when that
                       trade-off is acceptable for your purposes. Does
                       *not* affect `find_threshold`'s own probes (see
                       `OmegaGrid.jl`), which always use a `BigFloat`
                       rung regardless, so the active ω range this script
                       finds is unaffected either way.
  * `CHUNK_SIZE`   -- number of ω points computed (and checkpointed) per
                       chunk, per mode (default `100`). Raise this on a
                       machine with more RAM to spare to reduce
                       checkpoint/merge overhead on a large grid; lower it
                       if memory is tight or you want to resume more
                       finely after an interruption.

The output CSV has one row per `(m, ω)` pair actually computed, columns
`e,l,m,omega,ReC,ImC` -- see `run_compute_alpha`'s docstring for the
per-mode threshold-finding and chunked-checkpointing details, all of which
apply per mode here exactly as in the single-mode script.

Example:

    julia --project=. scripts/compute_homoclinic_in_all_modes.jl 2 1/10 2 1/100 30 60 1e12 results/ 8
"""

using Distributed

"""
    parse_exact_value(s)

Parses `s` into an exact `Rational{BigInt}` (or `BigInt` for a bare
integer): `"1/10"` -> `1//10`, `"0.1"` -> `1//10` (via exact decimal
digit-counting, *not* `parse(Float64, s)` followed by `rationalize`, which
would round-trip through Float64 and defeat the entire point), `"-1/4"` ->
`-1//4`, `"3"` -> `3`. Identical to `compute_alpha_single_point.jl`'s
helper of the same name.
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
    length(argv) >= 4 || error(
        "Usage: compute_homoclinic_in_all_modes.jl L ECC OMEGA_CUTOFF DELTA_OMEGA [MIN_PRECISION] [MAX_PRECISION] [ORDER_OF_MAGNITUDE_DIVISOR] [OUTPUT_DIR] [N_WORKERS] [EXTENDED_PRECISION_RETRY] [CHUNK_SIZE]",
    )
    l = parse(Int, argv[1])
    e = parse_exact_value(argv[2])
    ω_cutoff = parse_exact_value(argv[3])
    ω_spacing = parse_exact_value(argv[4])
    min_precision = length(argv) >= 5 ? parse(Int, argv[5]) : 30
    max_precision = length(argv) >= 6 ? parse(Int, argv[6]) : 60
    order_of_magnitude_divisor = length(argv) >= 7 ? parse(Float64, argv[7]) : 1e12
    output_dir = length(argv) >= 8 ? argv[8] : "."
    n_workers = length(argv) >= 9 ? parse(Int, argv[9]) : 0
    extended_precision_retry = length(argv) >= 10 ? parse(Bool, argv[10]) : true
    chunk_size = length(argv) >= 11 ? parse(Int, argv[11]) : 100
    return (; l, e, ω_cutoff, ω_spacing, min_precision, max_precision,
        order_of_magnitude_divisor, output_dir, n_workers, extended_precision_retry, chunk_size)
end

const cli = parse_cli_args(ARGS)

println("Parameters:")
println("  l                            = ", cli.l, "  (modes m = ", cli.l, ", ", cli.l - 1, ", ..., 1)")
println("  e (exact)                   = ", cli.e, "  (", Float64(cli.e), ")")
println("  ω_cutoff (exact)            = ", cli.ω_cutoff, "  (", Float64(cli.ω_cutoff), ")")
println("  Δω (exact)                  = ", cli.ω_spacing, "  (", Float64(cli.ω_spacing), ")")
println("  min_precision               = ", cli.min_precision)
println("  max_precision               = ", cli.max_precision)
println("  order_of_magnitude_divisor  = ", cli.order_of_magnitude_divisor)
println("  output_dir                  = ", cli.output_dir)
println("  n_workers                   = ", cli.n_workers)
println("  extended_precision_retry    = ", cli.extended_precision_retry)
println("  chunk_size                  = ", cli.chunk_size)
flush(stdout)

if cli.n_workers > 0 && nprocs() == 1
    addprocs(cli.n_workers; exeflags="--project=$(Base.active_project())")
end

@everywhere using RWZAlpha

start = time()
run_compute_alpha(:In, cli.l, [cli.e], cli.ω_cutoff, cli.ω_spacing;
    output_dir=cli.output_dir, label="HomoIn",
    order_of_magnitude_divisor=cli.order_of_magnitude_divisor,
    compute_kwargs=(extended_precision_retry=cli.extended_precision_retry,
        start_precision=cli.min_precision, max_precision=cli.max_precision),
    chunk_size=cli.chunk_size,
    recycle_workers=true)  # no-op when n_workers=0 (serial); see run_compute_alpha's docstring
elapsed = time() - start
println("Done in ", round(elapsed; digits=1), " s.")
