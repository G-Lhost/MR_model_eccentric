#!/usr/bin/env julia
"""
CLI entry point for the homoclinic-orbit, "in"-solution α(ω) pipeline --
the Julia counterpart of `homoclinic/ComputeChomoclinicInMacAir.wls`.

Usage:

    julia --project=. scripts/compute_homoclinic_in.jl L ECCS W_CUTOFF DELTA_W [OUTPUT_DIR] [N_WORKERS]

  * `L`          -- angular number l (positive integer).
  * `ECCS`       -- comma-separated eccentricities, e.g. `0.1,0.25,0.4`.
  * `W_CUTOFF`   -- maximum |ω| to tabulate.
  * `DELTA_W`    -- ω grid spacing.
  * `OUTPUT_DIR` -- where to write the CSV/flag files (default: `.`).
  * `N_WORKERS`  -- number of local worker processes to add via
                    `addprocs` before running (default: 0, i.e. serial).
                    For a Slurm allocation, launch workers yourself with
                    `ClusterManagers.jl` instead -- see
                    `scripts/slurm_launch_example.sh` -- and set this to 0.

Example (mirrors the `.wls` script's own worked example):

    julia --project=. scripts/compute_homoclinic_in.jl 2 0.25 3 0.0005 . 4
"""

using Distributed

function parse_cli_args(argv)
    length(argv) >= 4 || error(
        "Usage: compute_homoclinic_in.jl L ECCS W_CUTOFF DELTA_W [OUTPUT_DIR] [N_WORKERS]",
    )
    l = parse(Int, argv[1])
    eccs = parse.(Float64, split(argv[2], ","))
    ω_cutoff = parse(Float64, argv[3])
    ω_spacing = parse(Float64, argv[4])
    output_dir = length(argv) >= 5 ? argv[5] : "."
    n_workers = length(argv) >= 6 ? parse(Int, argv[6]) : 0
    return (; l, eccs, ω_cutoff, ω_spacing, output_dir, n_workers)
end

const cli = parse_cli_args(ARGS)

println("Received:")
println("  l          = ", cli.l)
println("  eccs       = ", cli.eccs)
println("  ω_cutoff   = ", cli.ω_cutoff)
println("  ω_spacing  = ", cli.ω_spacing)
println("  output_dir = ", cli.output_dir)
println("  n_workers  = ", cli.n_workers)

if cli.n_workers > 0 && nprocs() == 1
    addprocs(cli.n_workers; exeflags="--project=$(Base.active_project())")
end

@everywhere using RWZAlpha

start = time()
run_compute_alpha(:In, cli.l, cli.eccs, cli.ω_cutoff, cli.ω_spacing;
    output_dir=cli.output_dir, label="HomoIn")
elapsed = time() - start
println("Done in ", round(elapsed; digits=1), " s.")
