using Test
using RWZAlpha

@testset "BoundaryConditions" begin
    @testset "hyp2f1_terminating (finite-sum vs Hypergeometric2F1)" begin
        # wolframscript: N[Hypergeometric2F1[2, 2-n, 1-n, 0.3], 16]
        @test RWZAlpha.hyp2f1_terminating(3, 0.3) ≈ 1.3 atol = 1e-14
        @test RWZAlpha.hyp2f1_terminating(4, 0.3) ≈ 1.49 atol = 1e-14
    end

    @testset "Regge-Wheeler horizon/infinity series vs bchorminRW/bcinfplusRW etc." begin
        # Reference: wolframscript, HSCSolverHomogeneousRWZ`Private`bchorminRW[13, l, ω]
        # etc., tol matched to Wolfram's precision=13 -> 10^-13.
        a, rin = RWZAlpha.bchor_minus_rw(2, 0.5 + 0.0im; tol=1e-13)
        @test length(a) == 10
        @test rin ≈ 2.04 atol = 1e-14
        @test a[1:3] ≈ ComplexF64[1.0, 0.3 + 0.6im, -0.1875 + 0.1875im] atol = 1e-12

        b, rout = RWZAlpha.bcinf_plus_rw(2, 0.5 + 0.0im; tol=1e-13)
        @test length(b) == 31
        @test rout ≈ 58.643062867009476 atol = 1e-9
    end

    @testset "Zerilli horizon/infinity series term counts" begin
        az, rinz = RWZAlpha.bchor_minus_zerilli(2, 0.5 + 0.0im; tol=1e-13)
        @test length(az) == 10
        @test rinz ≈ 2.04 atol = 1e-14

        bz, routz = RWZAlpha.bcinf_plus_zerilli(2, 0.5 + 0.0im; tol=1e-13)
        @test length(bz) == 31
        @test routz ≈ 58.643062867009476 atol = 1e-9
    end
end
