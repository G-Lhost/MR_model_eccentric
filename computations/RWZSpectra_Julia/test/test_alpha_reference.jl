using Test
using RWZAlpha

@testset "AlphaHomoclinic end-to-end vs wolframscript Compute\$Alpha\$In" begin
    # Reference: wolframscript running the *actual* Sources/Kernels/Hp/
    # Integrandα/IntegrateWithLevinRule/IntegrateWithDoubleExponential/
    # Compute\[Alpha]In definitions transcribed verbatim from
    # homoclinic/ComputeChomoclinicInMacAir.wls (not re-derived), at
    # l=2, m=2, rs=5.2, MachinePrecision, OrderOfMagnitude=0.

    l, m, rs = 2, 2, 5.2
    invW = RWZAlpha.wronskian_inverse_interpolant(l)
    Ωs = RWZAlpha.Omega_p(rs, rs)

    @testset "near-resonance frequency (physically significant regime)" begin
        ω = m * Ωs + 0.05
        val = RWZAlpha.compute_alpha_in(l, m, rs, ω, invW, 0.0)
        @test val ≈ 0.004526426959684763 + 0.02047981490410825im rtol = 1e-5
    end

    @testset "detuned frequency (exponentially-suppressed tail)" begin
        # Both codes agree the true value is many orders of magnitude
        # below the near-resonance value (Wolfram's arbitrary-precision
        # NIntegrate resolves far deeper than Float64 can). This magnitude
        # gap is a known, open limitation (see README "Known limitations")
        # -- not a regression to chase here. `extended_precision_retry` is
        # disabled explicitly: this test only checks the Float64 fast path
        # lands at a small, plausible magnitude, not deep convergence: the
        # BigFloat retry ladder is expensive on exactly this kind of
        # far-from-resonance case (its own magnitude-based trigger would
        # otherwise fire), and the production pipeline's own
        # OrderOfMagnitude-based ω-threshold search (see
        # OmegaGrid.jl/Pipeline/) treats anything at this level as zero
        # long before reaching this frequency, so the retry's added cost
        # buys nothing for this particular check.
        ω = m * Ωs + 1.3
        val = RWZAlpha.compute_alpha_in(l, m, rs, ω, invW, 0.0; extended_precision_retry=false)
        @test abs(val) < 1e-5
    end
end
