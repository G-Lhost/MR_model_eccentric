using Test
using RWZAlpha

@testset "WronskianData" begin
    invW = RWZAlpha.wronskian_inverse_interpolant(2)

    # Reference values from AinData.wl's OneOver2iwAinDataFunction[2],
    # cross-checked via wolframscript. The interpolation schemes differ
    # (Julia: cubic B-spline on a uniform grid; Mathematica: its default
    # `Interpolation[]`), so agreement is only expected to ~1e-11, not to
    # machine precision.
    cases = [
        (0.1, 0.007441804879425093, -0.004582598140051618),
        (0.7391, -0.6763897024719259, 0.011943165292568534),
        (-2.3, -0.10251713213407573, 0.19170085243695084),
        (3.14159, -0.05589635094617417, -0.14901656502789243),
        (-6.0, -0.015542507457913137, 0.08187108712094374),
        (6.0, -0.015542507457913137, -0.08187108712094374),
    ]

    for (ω, re, im) in cases
        v = invW(ω)
        @test real(v) ≈ re atol = 1e-10
        @test imag(v) ≈ im atol = 1e-10
    end
end

@testset "compute_wronskian_inverse matches tabulated data" begin
    # Direct per-ω computation (no tabulated file involved) should agree
    # with the interpolated tabulated data to close to machine precision
    # -- both ultimately trace back to the same physics, just reached
    # differently (ODE solve + asymptotic match vs. table lookup).
    for l in (2, 3)
        invW_table = RWZAlpha.wronskian_inverse_interpolant(l)
        for ω in (0.05, 0.1, 0.2, 0.3, 0.5)
            direct = RWZAlpha.compute_wronskian_inverse(l, ω)
            table = invW_table(ω)
            @test abs(direct - table) / abs(table) < 1e-8
        end
    end
end

@testset "wronskian_inverse_interpolant falls back when data file is missing" begin
    # l=13 has no OneOver2iwAinData13.csv shipped -- should warn once and
    # fall back to compute_wronskian_inverse, memoized per ω, rather than
    # erroring.
    invW = @test_logs (:warn, r"No tabulated Wronskian data") RWZAlpha.wronskian_inverse_interpolant(13)
    v1 = invW(0.1)
    @test isfinite(v1)
    v2 = invW(0.1)  # memoized: identical bits, not just numerically close
    @test v1 === v2
    @test v1 ≈ RWZAlpha.compute_wronskian_inverse(13, 0.1)
end
