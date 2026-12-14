using Test
using RWZAlpha

@testset "RWZAlpha" begin
    include("test_spherical_harmonics.jl")
    include("test_wronskian.jl")
    include("test_boundary_conditions.jl")
    include("test_homogeneous_solvers.jl")
    include("test_trajectories.jl")
    include("test_sources.jl")
    include("test_alpha_reference.jl")
    include("test_pipeline.jl")
end
