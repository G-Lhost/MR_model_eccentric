using Test
using RWZAlpha
using CSV
using DataFrames

@testset "Pipeline (OmegaGrid + checkpointing + run_compute_alpha)" begin
    @testset "omega_table ordering" begin
        t = RWZAlpha.omega_table(0.15, 0.05)
        @test t == [0.0, 0.05, 0.1, 0.15, -0.05, -0.1, -0.15]
    end

    @testset "mode_list" begin
        @test RWZAlpha.mode_list(3) == [(3, 3), (3, 2), (3, 1)]
    end

    @testset "end-to-end run_compute_alpha: output + resumability" begin
        dir = mktempdir()
        run_compute_alpha(:In, 2, [0.25], 0.15, 0.05; chunk_size=10, output_dir=dir, label="TestIn")

        csv_path = joinpath(dir, "ModesTestIn2e025000.csv")
        @test isfile(csv_path)
        df = CSV.read(csv_path, DataFrame)
        @test Set(names(df)) == Set(["e", "l", "m", "omega", "ReC", "ImC"])
        @test nrow(df) == 2 * length(RWZAlpha.omega_table(0.15, 0.05))  # 2 modes (m=2,1) x 7 ω values
        @test all(df.l .== 2)
        @test Set(df.m) == Set([1, 2])

        # temp/chunk artifacts should be cleaned up after a successful run
        @test !any(occursin("_tempmode_", f) for f in readdir(dir))
        @test !any(endswith(f, ".flag") && occursin("_chunk", f) for f in readdir(dir))

        # re-running should be a no-op (flag present) and not error
        run_compute_alpha(:In, 2, [0.25], 0.15, 0.05; chunk_size=10, output_dir=dir, label="TestIn")
    end
end
