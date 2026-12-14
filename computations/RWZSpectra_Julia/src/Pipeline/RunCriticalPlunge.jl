"""
Distributed orchestration of the critical-plunge α(ω) pipeline: for a
fixed angular number `l` and a list of eccentricities, computes
α^in(ω) over the full ω grid for every `m = l, l-1, ..., 1`, with
per-chunk checkpointing so a run can be resumed after an interruption.
Structurally identical to `run_compute_alpha` (`RunHomoclinic.jl`) --
same `pmap`-based chunked/checkpointed loop over eccentricities, modes,
and ω -- but simpler in one respect: there is only ever an "in" solution
for this orbit (see `Trajectories/OrbitTypes.jl`'s `CriticalPlungeOrbit`
docstring), so there is no `part`/`label` distinction to thread through,
and `alpha_s_critical_plunge`/`compute_alpha_in_critical_plunge`
(`AlphaCriticalPlunge.jl`) are called directly rather than selected via a
`:In`/`:Up` dispatch. Kept as a separate file rather than folding an
`orbit` dispatch into `run_compute_alpha` itself, to avoid destabilizing
that already-validated homoclinic entry point for a feature it does not
need.
"""

using Distributed
using ProgressMeter

"""
    run_compute_alpha_critical_plunge(l, eccs, ω_cutoff, ω_spacing; kwargs...)

Runs the full α(ω) pipeline for the critical-plunge orbit, angular number
`l`, over the eccentricities `eccs`. For each eccentricity, computes `rs =
(6+2e)/(1+e)` and loops over `mode_list(l)`; for each mode, finds the
positive/negative ω cutoffs via `find_threshold_dichotomy` (`OmegaGrid.jl`
-- a coarse-walk-then-bisection search, faster here than the homoclinic
pipeline's linear `find_threshold` scan; see its docstring for why it is
safe for this orbit specifically and not swapped in for the homoclinic one
too), then evaluates `compute_alpha_in_critical_plunge` in parallel
(via `pmap`) over the active ω values, in chunks of `chunk_size`, writing
and checkpointing each chunk to disk before moving on to the next. The
final per-eccentricity CSV has columns `e,l,m,omega,ReC,ImC` where
`(ReC,ImC)` is the *Fourier mode* `i·α(ω)/(ω - mΩs)`, exactly as in
`run_compute_alpha` -- see its docstring for the full keyword-argument
reference (`chunk_size`, `order_of_magnitude_divisor`, `output_dir`,
`modes`, `modes_label`, `compute_kwargs`, `recycle_workers` all behave
identically here; `label` defaults to `"Critical"`, matching the
Mathematica implementation's own filename suffix for this orbit).
"""
function run_compute_alpha_critical_plunge(l::Integer, eccs, ω_cutoff::Real, ω_spacing::Real;
    chunk_size::Integer=100, order_of_magnitude_divisor::Real=1e12,
    output_dir::AbstractString=".", label::AbstractString="Critical",
    modes=mode_list(l), modes_label::AbstractString="",
    compute_kwargs::NamedTuple=(extended_precision_retry=false,),
    recycle_workers::Bool=false)
    ωtable = omega_table(ω_cutoff, ω_spacing)
    nω = length(ωtable)
    invW = wronskian_inverse_interpolant(l)

    mkpath(output_dir)

    for (e_idx, e) in enumerate(eccs)
        println("=== eccentricity $e_idx/$(length(eccs)) (e=$e) ===")
        flush(stdout)
        rs = (6 + 2e) / (1 + e)
        final_name = joinpath(output_dir, "Modes$(label)$(l)$(modes_label)e0$(round(Int, 1e5 * e))")
        run_flag = joinpath(output_dir, "done_e_$(round(Int, 1e5*e))_mode_l_$(l)$(modes_label)$(label)")

        if is_done(run_flag)
            @info "eccentricity already computed, skipping" e run_flag
            continue
        end

        temp_filenames = String[]
        for (mode_idx, (l_, m)) in enumerate(modes)
            println("-- mode $mode_idx/$(length(modes)) (l=$l_, m=$m) --")
            flush(stdout)
            mode_temp = final_name * "_tempmode_m$(m)"
            mode_flag = joinpath(output_dir, "done_e_$(round(Int, 1e5*e))_mode_l_$(l_)_m_$(m)$(label)")
            push!(temp_filenames, mode_temp)

            if is_done(mode_flag) && isfile(mode_temp * ".csv")
                @info "mode already computed, skipping" e l_ m
                continue
            end

            order_of_magnitude = abs(alpha_s_critical_plunge(l_, m, rs, invW)) / order_of_magnitude_divisor

            ω_pos = find_threshold_dichotomy(compute_alpha_in_critical_plunge, l_, m, rs, 1, invW, order_of_magnitude, ω_cutoff)
            ω_neg = find_threshold_dichotomy(compute_alpha_in_critical_plunge, l_, m, rs, -1, invW, order_of_magnitude, ω_cutoff)

            active_pos = [i for i in 1:nω if 0 <= ωtable[i] <= ω_pos]
            active_neg = reverse([i for i in 1:nω if ωtable[i] < 0 && ωtable[i] >= ω_neg])
            active_idx = vcat(active_neg, active_pos)

            n_active = length(active_idx)
            n_chunks = cld(n_active, chunk_size)
            n_done_already = count(cn -> is_done(mode_temp * "_chunk$(cn)"), 1:n_chunks)

            println("[e=$e, l=$l_, m=$m] ω ∈ [$(round(ω_neg,sigdigits=6)), $(round(ω_pos,sigdigits=6))], ",
                "$n_active points, $n_chunks chunks", n_done_already > 0 ? " ($n_done_already already done)" : "")
            flush(stdout)

            mode_start = time()
            chunk_times = Float64[]
            for chunk_nb in 1:n_chunks
                chunk_flag = mode_temp * "_chunk$(chunk_nb)"
                if is_done(chunk_flag)
                    continue
                end

                chunk_start = time()
                start_pos = (chunk_nb - 1) * chunk_size + 1
                end_pos = min(chunk_nb * chunk_size, n_active)
                idx_chunk = active_idx[start_pos:end_pos]
                ω_chunk = ωtable[idx_chunk]

                chunk_progress = Progress(length(idx_chunk);
                    desc="[e=$e, l=$l_, m=$m] chunk $chunk_nb/$n_chunks: ", showspeed=true)
                # Named work unit, not a `do`-block closure -- see
                # `AlphaGridJob` in `RunHomoclinic.jl` for why that matters
                # when `recycle_workers` restarts workers mid-run.
                job = AlphaGridJob(compute_alpha_in_critical_plunge, ωtable, l_, m, rs, invW,
                    order_of_magnitude / 1e100, ω_pos, ω_neg, compute_kwargs)
                results_chunk = progress_pmap(job, idx_chunk; progress=chunk_progress)

                fourier_chunk = im .* results_chunk ./ (ω_chunk .- m * Omega_p(rs, rs))
                append_fourier_modes_csv(mode_temp, e, l_, m, ω_chunk, fourier_chunk)
                mark_done(chunk_flag)

                recycle_workers && _recycle_workers!()

                push!(chunk_times, time() - chunk_start)
                avg = sum(chunk_times) / length(chunk_times)
                remaining = n_chunks - (n_done_already + length(chunk_times))
                eta_s = remaining * avg
                pct = round(100 * (n_done_already + length(chunk_times)) / n_chunks; digits=1)
                println("[e=$e, l=$l_, m=$m] chunk $chunk_nb/$n_chunks done ($pct%), ",
                    "$end_pos/$n_active ω points, ",
                    "$(round(chunk_times[end],digits=1))s (avg $(round(avg,digits=1))s/chunk), ",
                    "ETA $(round(eta_s/60,digits=1))min")
                flush(stdout)
            end
            println("[e=$e, l=$l_, m=$m] mode done in $(round((time()-mode_start)/60,digits=1))min")
            flush(stdout)

            mark_done(mode_flag)
            for chunk_nb in 1:n_chunks
                rm(flag_path(mode_temp * "_chunk$(chunk_nb)"); force=true)
            end
        end

        merge_csv_files(final_name, temp_filenames)
        for (mode_temp, (l_, m)) in zip(temp_filenames, modes)
            isfile(mode_temp * ".csv") && rm(mode_temp * ".csv"; force=true)
            mode_flag = joinpath(output_dir, "done_e_$(round(Int, 1e5*e))_mode_l_$(l_)_m_$(m)$(label)")
            isfile(flag_path(mode_flag)) && rm(flag_path(mode_flag); force=true)
        end

        mark_done(run_flag)
        @info "eccentricity finished" e final_csv = final_name * ".csv"
    end

    return nothing
end
