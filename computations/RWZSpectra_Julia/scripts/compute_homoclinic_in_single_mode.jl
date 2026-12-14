#!/usr/bin/env julia
"""
CLI entry point for the homoclinic-orbit, "in"-solution α(ω) pipeline,
restricted to a *single* `(l, m)` mode and built from *exact*-rational
eccentricity/ω-grid parameters -- the tool to use when a bulk run needs
the `BigFloat` extended-precision retry to genuinely help (see the
IMPORTANT note in `src/AlphaHomoclinic.jl`'s module docstring: `BigFloat`
conversion only recovers precision that was exact to begin with).

Unlike `compute_homoclinic_in.jl` (which computes every `m` from `l` down
to `1` and builds its eccentricity/ω grid in `Float64`, fine for the
common near-resonance case), this script parses `ECC`/`OMEGA_CUTOFF`/
`DELTA_OMEGA` as exact rationals and only computes the one `(l, m)` mode
requested.

Usage:

    julia --project=. scripts/compute_homoclinic_in_single_mode.jl L M ECC OMEGA_CUTOFF DELTA_OMEGA [MIN_PRECISION] [MAX_PRECISION] [ORDER_OF_MAGNITUDE_DIVISOR] [OUTPUT_DIR] [N_WORKERS] [EXTENDED_PRECISION_RETRY] [CHUNK_SIZE]

  * `L`, `M`      -- angular numbers (positive integers, `M <= L`).
  * `ECC`         -- eccentricity, as an exact value: `1/10`, `0.1`, or a
                      bare integer (same exact-value syntax as
                      `compute_alpha_single_point.jl`'s `ECC`/`OMEGA`).
  * `OMEGA_CUTOFF` -- maximum |ω| to tabulate, same exact-value syntax.
  * `DELTA_OMEGA`  -- ω grid spacing, same exact-value syntax.
  * `MIN_PRECISION` -- first rung's target precision for the `BigFloat`
                        retry ladder (default `30`, matching the original
                        Wolfram pipeline's `defaultprecision`).
  * `MAX_PRECISION` -- ceiling for the retry ladder (default `60`, the
                        original Wolfram pipeline's own `maxprecision` for
                        "In"). Each rung beyond `40` costs on the order of
                        tens of minutes *per ω point* with `Vern9` for
                        genuinely far-from-resonance frequencies -- see the
                        README's "Known limitations" before raising this
                        for a wide ω_cutoff/fine Δω grid.
  * `ORDER_OF_MAGNITUDE_DIVISOR` -- per-mode noise floor divisor (default
                        `1e12`, matching `OrderOfMagnitudeIn` in the
                        original scripts): the noise floor used by
                        `find_threshold` to decide where α(ω) has decayed
                        far enough from resonance to stop being tabulated
                        is `abs(alpha_s(...)) / ORDER_OF_MAGNITUDE_DIVISOR`.
  * `OUTPUT_DIR`  -- where to write the CSV/flag files (default: `.`).
  * `N_WORKERS`   -- number of local worker processes to add via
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
                      trade-off is acceptable. Does *not* affect
                      `find_threshold`'s own probes (`OmegaGrid.jl`),
                      which always use a `BigFloat` rung regardless, so the
                      active ω range this script finds is unaffected
                      either way.
  * `CHUNK_SIZE`  -- number of ω points computed (and checkpointed) per
                      chunk (default `100`). Each checkpoint chunk is held
                      in memory as it's computed and only written/flagged
                      done once the whole chunk finishes -- a larger value
                      means fewer, larger chunks (less checkpointing
                      overhead, coarser resume granularity if interrupted
                      mid-chunk), a smaller one the reverse. Raise this on
                      a machine with more RAM to spare to reduce
                      checkpoint/merge overhead on a large grid; lower it
                      if memory is tight or you want to resume more
                      finely after an interruption.

Note on cost: most ω points resolve in well under a second to a few
seconds, via a fast `Double64` tier that `compute_alpha_in` tries
automatically before ever reaching `BigFloat` (see `AlphaHomoclinic.jl`'s
module docstring) -- `MAX_PRECISION` above `40` mainly matters for the
(typically small) fraction of points with deep enough cancellation that
even `Double64` can't be trusted; those still cost tens of seconds to a
few minutes per rung. A run across a wide ω_cutoff/fine Δω grid should
still budget for this minority and, ideally, use several `N_WORKERS` --
see the README's "Known limitations"/"Cost" sections for measured numbers
from a 97-point reference comparison.

Example:

    julia --project=. scripts/compute_homoclinic_in_single_mode.jl 2 2 1/10 2 1/100 30 60 1e12 results/ 8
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
    length(argv) >= 5 || error(
        "Usage: compute_homoclinic_in_single_mode.jl L M ECC OMEGA_CUTOFF DELTA_OMEGA [MIN_PRECISION] [MAX_PRECISION] [ORDER_OF_MAGNITUDE_DIVISOR] [OUTPUT_DIR] [N_WORKERS] [EXTENDED_PRECISION_RETRY] [CHUNK_SIZE]",
    )
    l = parse(Int, argv[1])
    m = parse(Int, argv[2])
    e = parse_exact_value(argv[3])
    ω_cutoff = parse_exact_value(argv[4])
    ω_spacing = parse_exact_value(argv[5])
    min_precision = length(argv) >= 6 ? parse(Int, argv[6]) : 30
    max_precision = length(argv) >= 7 ? parse(Int, argv[7]) : 60
    order_of_magnitude_divisor = length(argv) >= 8 ? parse(Float64, argv[8]) : 1e12
    output_dir = length(argv) >= 9 ? argv[9] : "."
    n_workers = length(argv) >= 10 ? parse(Int, argv[10]) : 0
    extended_precision_retry = length(argv) >= 11 ? parse(Bool, argv[11]) : true
    chunk_size = length(argv) >= 12 ? parse(Int, argv[12]) : 100
    return (; l, m, e, ω_cutoff, ω_spacing, min_precision, max_precision,
        order_of_magnitude_divisor, output_dir, n_workers, extended_precision_retry, chunk_size)
end

const cli = parse_cli_args(ARGS)

println("Parameters:")
println("  l, m                        = ", cli.l, ", ", cli.m)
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
    output_dir=cli.output_dir, label="HomoIn", modes=[(cli.l, cli.m)], modes_label="_m$(cli.m)",
    order_of_magnitude_divisor=cli.order_of_magnitude_divisor,
    compute_kwargs=(extended_precision_retry=cli.extended_precision_retry,
        start_precision=cli.min_precision, max_precision=cli.max_precision),
    chunk_size=cli.chunk_size,
    recycle_workers=true)  # no-op when n_workers=0 (serial); see run_compute_alpha's docstring
elapsed = time() - start
println("Done in ", round(elapsed; digits=1), " s.")
