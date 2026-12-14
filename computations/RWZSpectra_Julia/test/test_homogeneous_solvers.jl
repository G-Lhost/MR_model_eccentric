using Test
using RWZAlpha

@testset "HomogeneousSolvers" begin
    # Reference values from wolframscript, RWsolverIn/ZsolverIn/RWsolverUp
    # in HSCSolverHomogeneousRWZ.wl, at l=2, ω=0.7. Agreement is only
    # expected to ~1e-9..1e-11 (independent ODE solvers/tolerances,
    # OrdinaryDiffEq's Vern9 vs Mathematica's StiffnessSwitching), not to
    # machine precision.
    l = 2
    ω = 0.7 + 0.0im

    @testset "regge_wheeler_in, r1g < rout (no asymptotic matching)" begin
        R, dR, rin, rout = RWZAlpha.regge_wheeler_in(l, ω, 6.0)
        @test rin ≈ 2.04 atol = 1e-12
        @test rout ≈ 23.126345920543354 atol = 1e-6
        @test R(6.0) ≈ -0.5636490953446376 + 0.8928746040391502im rtol = 1e-8
        @test dR(6.0) ≈ 0.8428644837884903 + 0.5276824006908624im rtol = 1e-8
        @test R(3.0) ≈ 0.8448843713619454 - 0.7081701983075842im rtol = 1e-8
    end

    @testset "regge_wheeler_in, r1g >= rout (asymptotic matching)" begin
        R, dR, rin, rout = RWZAlpha.regge_wheeler_in(l, ω, 30.0)
        @test R(30.0) ≈ -0.401337875895002 + 0.9239493365994277im rtol = 1e-6
        @test R(50.0) ≈ 0.9847538829062453 - 0.14943147853134534im rtol = 1e-6
    end

    @testset "zerilli_in" begin
        R, dR, rin, rout = RWZAlpha.zerilli_in(l, ω, 6.0)
        @test R(6.0) ≈ -0.5937624796694705 + 0.8708726986522192im rtol = 1e-8
        @test dR(6.0) ≈ 0.8273860986109656 + 0.5548549239061626im rtol = 1e-8
    end

    @testset "regge_wheeler_up, rin < r2g < rout" begin
        R, dR, rin, rout = RWZAlpha.regge_wheeler_up(l, ω, 4.0)
        @test R(4.0) ≈ -0.8868748434415468 - 0.6327453995285062im rtol = 1e-8
        @test dR(4.0) ≈ 0.7646103338915737 - 1.0330615819958107im rtol = 1e-8
    end

    @testset "regge_wheeler_up, r2g < rin (horizon matching)" begin
        R, dR, rin, rout = RWZAlpha.regge_wheeler_up(l, ω, 2.01)
        @test R(2.02) ≈ -0.9750886005680055 + 0.21539794947876745im rtol = 1e-8
        @test R(2.01) ≈ -0.3734918655643977 + 0.9342995137825195im rtol = 1e-8
    end
end
