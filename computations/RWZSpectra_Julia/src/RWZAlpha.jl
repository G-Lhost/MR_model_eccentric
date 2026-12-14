"""
    RWZAlpha

Computes the Fourier modes α(ω) of the Regge-Wheeler/Zerilli metric
perturbations sourced by a point particle on an eccentric (homoclinic or
critical-plunge) geodesic around a Schwarzschild black hole.

The package is organized as a set of small, single-purpose files:

  * `Constants`               — shared physical constants and algebraic helpers.
  * `SphericalHarmonics`      — Y_l^m and its θ-derivative (Condon-Shortley phase).
  * `WronskianData`           — loads the tabulated 1/(2iω A_in) Wronskian data.
  * `Quadrature`              — classical, double-exponential and Levin quadrature.
  * `RWZEquations`            — homogeneous Regge-Wheeler/Zerilli solvers.
  * `Trajectories`            — homoclinic geodesic trajectory functions.
  * `Sources`                 — odd/even parity source terms A, B (+ derivatives).
  * `Kernels`, `AlphaHomoclinic`, `OmegaGrid`, `Pipeline` — the α(ω) pipeline itself.
"""
module RWZAlpha

export wronskian_inverse_interpolant, compute_wronskian_inverse,
    regge_wheeler_in, regge_wheeler_up, zerilli_in, zerilli_up,
    alpha_s, compute_alpha_in, compute_alpha_up,
    alpha_s_critical_plunge, compute_alpha_in_critical_plunge,
    omega_table, find_threshold, find_threshold_dichotomy,
    mode_list, run_compute_alpha, run_compute_alpha_critical_plunge

include("Constants.jl")
include("SphericalHarmonics.jl")
include("WronskianData.jl")
include("Quadrature/Quadrature.jl")
include("RWZEquations/Potentials.jl")
include("RWZEquations/SeriesExpansions.jl")
include("RWZEquations/BoundaryConditionsRW.jl")
include("RWZEquations/BoundaryConditionsZerilli.jl")
include("RWZEquations/Common.jl")
include("RWZEquations/ReggeWheelerSolver.jl")
include("RWZEquations/ZerilliSolver.jl")
include("Trajectories/OrbitTypes.jl")
include("Trajectories/Homoclinic.jl")
include("Trajectories/CriticalPlunge.jl")
include("Sources/HomoclinicSources.jl")
include("Kernels.jl")
include("CriticalPlungeKernels.jl")
include("AlphaHomoclinic.jl")
include("AlphaCriticalPlunge.jl")
include("OmegaGrid.jl")
include("Pipeline/Checkpointing.jl")
include("Pipeline/RunHomoclinic.jl")
include("Pipeline/RunCriticalPlunge.jl")

end # module RWZAlpha
