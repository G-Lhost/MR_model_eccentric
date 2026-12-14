using Test
using RWZAlpha

@testset "HomoclinicSources" begin
    # Reference values from wolframscript (literal transcription of
    # Bodd/Beven/Aodd/Aeven/DBodd/DBeven/DAodd/DAeven from
    # RWZSpectra_Mathematica/Packages/HomoclinicAlpha.wl). DAodd/DAeven/DBodd/DBeven
    # are computed here by automatic differentiation (see
    # src/Sources/HomoclinicSources.jl) rather than transcribed, so this
    # also validates that AD matches Wolfram's hand-derived closed forms.
    cases = [
        # (l, m, rs, rp, sr, Bodd, Beven, Aodd, Aeven, DBodd, DBeven, DAodd, DAeven)
        (2, 2, 5.2, 5.5, 1,
            0.0, 0.4869781200097957334439341580577711667,
            0.0, -0.39757757337556248475301519175803424386 - 0.00338146836316944650532447673310491538im,
            0.0, 0.11959579799908367763322603734057279243,
            0.0, 0.00987722450538801924477917227288447452 - 0.00942018994679262301676973730136108585im),
        (2, 1, 5.2, 5.5, -1,
            0.83515510966362739162300784087438789029, 0.0,
            -0.23818998259994377888622024455046884427 + 0.00144978309375073101661024142051463272im, 0.0,
            0.02071886225296898812232427731782908694, 0.0,
            0.06288692700122647653492602340128331942 + 0.00371876465469257912622421916430935054im, 0.0),
        (3, 2, 4.7, 6.0, 1,
            -0.227338185643942, 0.0,
            0.056683239468095226 + 0.0035806993694213205im, 0.0,
            0.0011532042674338566, 0.0,
            -0.013991218067692338 + 0.000424634220091631im, 0.0),
        (4, -3, 5.9, 6.0, -1,
            -0.08970288671555218, 0.0,
            0.02242495262028095 + 0.0000303094199754461im, 0.0,
            1.6109274965096001e-6, 0.0,
            -0.005606033755371413 + 0.0002134288323271011im, 0.0),
        (2, 0, 4.5, 5.0, 1,
            0.0, -0.35130285657669713,
            0.0, 0.5407843895528617,
            0.0, -0.10746147321057407,
            0.0, -0.07465333598653377),
    ]

    for (l, m, rs, rp, sr, bodd, beven, aodd, aeven, dbodd, dbeven, daodd, daeven) in cases
        @test RWZAlpha.Bodd(l, m, rs, rp) ≈ bodd atol = 1e-10
        @test RWZAlpha.Beven(l, m, rs, rp) ≈ beven atol = 1e-10
        @test RWZAlpha.Aodd(l, m, rs, rp, sr) ≈ aodd atol = 1e-8
        @test RWZAlpha.Aeven(l, m, rs, rp, sr) ≈ aeven atol = 1e-8
        @test RWZAlpha.DBodd(l, m, rs, rp) ≈ dbodd atol = 1e-8
        @test RWZAlpha.DBeven(l, m, rs, rp) ≈ dbeven atol = 1e-8
        @test RWZAlpha.DAodd(l, m, rs, rp, sr) ≈ daodd atol = 1e-8
        @test RWZAlpha.DAeven(l, m, rs, rp, sr) ≈ daeven atol = 1e-8
    end
end
