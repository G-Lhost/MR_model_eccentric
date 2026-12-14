#!/bin/bash
# Example Slurm batch script for running the homoclinic α(ω) pipeline
# across a multi-node allocation, entirely without Mathematica.
#
# Distributed.jl workers are launched via ClusterManagers.jl's
# SlurmManager, which reads the Slurm environment (SLURM_NTASKS etc.) and
# starts one Julia worker process per task through `srun`. This plays the role of
# Mathematica's `LaunchKernels[]` (which only ever launched local
# kernels on a single machine -- multi-node support there would have
# needed Mathematica's separate, license-gated gridMathematica product).
#
# Usage:
#   sbatch scripts/slurm_launch_example.sh
#
# Adjust --nodes/--ntasks-per-node/--time/--partition for your cluster,
# and the L/ECCS/W_CUTOFF/DELTA_W/OUTPUT_DIR values below.
#
# IMPORTANT -- one Slurm task per CORE, not per node: the parallelism here
# is process-level (`pmap` over independent ω points, one process per
# worker, no internal threading), so `--ntasks-per-node` should equal the
# number of cores actually available per node on your cluster, with
# `--cpus-per-task=1`. Set it to 1 task/node with a large `--cpus-per-task`
# (as an earlier version of this script did) and every worker still runs
# on a single core -- the rest of that node's allocation sits idle. Check
# your cluster's core count (e.g. `sinfo -o "%n %c"` or the docs) and set
# `--ntasks-per-node` accordingly; 32 below is just an example.

#SBATCH --job-name=rwzalpha
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=rwzalpha_%j.log

set -euo pipefail

PROJECT_DIR="$(dirname "$0")/.."
cd "$PROJECT_DIR"

# One-time setup on a LOGIN node (compute nodes on most HPC clusters,
# CECI included, have no internet access -- Pkg.instantiate() needs to
# fetch registry/package data, so it must run here, not inside the job):
#   julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.add("ClusterManagers")'

julia --project=. -e '
    using Distributed, ClusterManagers

    # One worker per allocated Slurm task, inheriting this project environment.
    n_tasks = parse(Int, ENV["SLURM_NTASKS"])
    addprocs(SlurmManager(n_tasks); exeflags="--project=$(Base.active_project())")

    @everywhere using RWZAlpha

    run_compute_alpha(
        :In,
        2,                    # l
        [1/10, 1/4, 4/10],     # eccentricities
        2,                  # ω_cutoff
        1/2000,               # ω_spacing
        # Checkpoint/CSV files must live on storage every node can see.
        # On CECI clusters that is $GLOBALSCRATCH, not $HOME -- $HOME is
        # meant for source/config, not for I/O-heavy working data.
        output_dir=joinpath(ENV["GLOBALSCRATCH"], "rwzalpha", "homoclinic_in_l2"),
        label="HomoIn",
    )
'
