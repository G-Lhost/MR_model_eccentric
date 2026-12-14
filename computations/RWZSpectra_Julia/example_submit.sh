#!/bin/bash
#
#SBATCH --job-name=rwzalpha
#SBATCH --output=outputsHomo.txt
#SBATCH --error=errorsHomo.log
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --mail-user=guillaume.lhost@umons.ac.be
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mem-per-cpu=10000

module load Julia/1.11.3-linux-x86_64

julia --project=. -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'

julia --project=. -t auto scripts/compute_critical_plunge_all_modes.jl 3 0/10 35/10 1/2000 20 30 1e12 resultsISCOHPC/ 16 true 500