using Test
using RWZAlpha

@testset "SphericalHarmonics" begin
    # Reference values from Mathematica's SphericalHarmonicY[l, m, Pi/2, 0]
    # and D[SphericalHarmonicY[l, m, θ, 0], θ] /. θ -> Pi/2 (16-digit
    # wolframscript output), confirming both the normalization and the
    # Condon-Shortley phase convention, including for negative m.
    cases = [
        # (l, m, Re Ylm, Im Ylm, Re dYlm/dθ, Im dYlm/dθ)
        (2, 0, -0.31539156525252000603, 0.0, 0.0, 0.0),
        (2, 1, 0.0, 0.0, 0.77254840404637916068, 0.0),
        (2, 2, 0.38627420202318958034, 0.0, 0.0, 0.0),
        (2, -1, 0.0, 0.0, -0.77254840404637916068, 0.0),
        (2, -2, 0.38627420202318958034, 0.0, 0.0, 0.0),
        (3, 2, 0.0, 0.0, -1.02198547643328236339, 0.0),
        (3, -1, -0.32318018411415065300, 0.0, 0.0, 0.0),
        (4, 3, 0.0, 0.0, 1.25167147089835226917, 0.0),
        (5, -4, 0.0, 0.0, -1.46771489830575116305, 0.0),
        (1, 1, -0.34549414947133547926, 0.0, 0.0, 0.0),
    ]

    for (l, m, re_y, im_y, re_dy, im_dy) in cases
        y = RWZAlpha.Ylm(l, m)
        dy = RWZAlpha.dYlm_dtheta(l, m)
        @test real(y) ≈ re_y atol = 1e-12
        @test imag(y) ≈ im_y atol = 1e-12
        @test real(dy) ≈ re_dy atol = 1e-12
        @test imag(dy) ≈ im_dy atol = 1e-12
    end
end
