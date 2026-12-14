using Test
using RWZAlpha

@testset "Homoclinic trajectory" begin
    rs = 5.2
    ra = RWZAlpha.apoapsis(rs)
    @test ra ≈ 8.666666666666666 atol = 1e-13

    # Reference values from wolframscript (literal transcription of
    # g/λp/tp/φp/Upp/Ωp/φ0 from RWZSpectra_Mathematica/Packages/HomoclinicAlpha.wl).
    cases = [
        # (rp, sr, rpdot, tp, phip, lambdap, Omega, Upp)
        (5.5, 1, 0.00901621782358796671916420855393269933, -154.12830903407181228818804479820826301894,
            -8.43063160489298338651417952057881937219, -2.404739898210316317954083004918710467,
            0.07795339119761198805513182669164136559, 1.48672830991540772731186970749684354942),
        (5.5, -1, -0.00901621782358796671916420855393269933, 154.12830903407181228818804479820826301894,
            8.43063160489298338651417952057881937219, 2.404739898210316317954083004918710467,
            0.07795339119761198805513182669164136559, 1.48672830991540772731186970749684354942),
        (6.0, 1, 0.02028602064833947, -119.07827911016884, -5.844576908335266, -1.6670977855888556,
            0.06862166910318887, 1.4191497503737984),
        (8.6566666666666666667, 1, 0.00357254920643225410062240483735374136, -5.59263227212274307455053999441958655847,
            -0.21237724783937002785551801146537082501, -0.06057814708153371743779868958290248601,
            0.03802417171623150351493224404437385766, 1.23035616815915678403070421143465738997),
    ]

    for (rp, sr, rpdot_ref, tp_ref, phip_ref, lambdap_ref, omega_ref, upp_ref) in cases
        @test RWZAlpha.rpdot(rp, rs, sr) ≈ rpdot_ref rtol = 1e-9
        @test RWZAlpha.tp(rp, rs, sr) ≈ tp_ref rtol = 1e-8
        @test RWZAlpha.phi_p(rp, rs, sr) ≈ phip_ref rtol = 1e-9
        @test RWZAlpha.lambda_p(rp, rs, sr) ≈ lambdap_ref rtol = 1e-9
        @test RWZAlpha.Omega_p(rp, rs) ≈ omega_ref rtol = 1e-9
        @test RWZAlpha.Upp(rp, rs) ≈ upp_ref rtol = 1e-9
    end

    @test RWZAlpha.phi0(rs, 1) ≈ 4.77454003074646732276452763238366107051 rtol = 1e-9
    @test RWZAlpha.phi0(rs, -1) ≈ -4.77454003074646732276452763238366107051 rtol = 1e-9

    @testset "g_homoclinic stable near apoapsis turning point" begin
        # g must stay accurate (not collapse to an incorrect exact 0.0)
        # arbitrarily close to ra, unlike the literal sqrt(4-rs(1-2/rp))
        # form -- see the docstring in Trajectories/Homoclinic.jl.
        @test RWZAlpha.g_homoclinic(ra - 1e-15, rs) > 0
        @test isfinite(RWZAlpha.g_homoclinic(ra - 1e-15, rs))
    end
end
