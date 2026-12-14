"""
Distributed orchestration of the homoclinic α(ω) pipeline: for a fixed
angular number `l` and a list of eccentricities, computes α^in(ω) (or
α^up(ω)) over the full ω grid for every `m = l, l-1, ..., 1`, with
per-chunk checkpointing so a run can be resumed after an interruption.
`part`/`label` select between the "in" and "up" solutions, which differ
only in which `compute_fn` is used and in file-naming details, not in the
surrounding orchestration.

Parallelism uses `Distributed.jl`: launch workers first (locally with
`addprocs`, or on a Slurm allocation with `ClusterManagers.SlurmManager`
-- see `scripts/slurm_launch_example.sh`) and load the package on all of
them with `@everywhere using RWZAlpha` *before* calling
`run_compute_alpha`. With no extra workers, `pmap` below simply falls back
to sequential evaluation on the calling process -- the same code path
works unchanged on a laptop or a cluster.

Progress reporting, at every level: one line per eccentricity, one per
mode (with the ω range and chunk count found by `find_threshold`), a live
`ProgressMeter.jl` bar for the chunk currently being computed (percentage,
ETA, and time/point, updating as each `pmap` task -- one ω point --
finishes, not just once the whole chunk is done), and one summary line per
completed chunk (running average chunk time and an ETA for the current
mode). All of it is `flush`ed immediately -- important because a
multi-day run's `stdout` is typically redirected to a log file, and Julia
otherwise buffers that output, which can make a slow-but-healthy run look
hung for a long time before anything shows up. The live per-point bar in
particular exists because even a *healthy* chunk can take a while:
individual points occasionally escalate all the way to the `BigFloat`
retry ladder (see `AlphaHomoclinic.jl`'s module docstring), and without
per-point feedback a long-running chunk is indistinguishable from a hung
one.
"""

using Distributed
using ProgressMeter

"""
    AlphaGridJob(compute_fn, ωtable, l, m, rs, invW, noise_floor, ω_pos, ω_neg, compute_kwargs)

The per-ω work unit sent to `Distributed` workers by both pipelines'
`pmap` loops: `job(i)` returns α at `ωtable[i]`, or exactly zero when that
frequency is outside the active `[ω_neg, ω_pos]` band.

**A named top-level type, deliberately, rather than the `do`-block closure
this replaces.** An anonymous closure is serialized by its compiler-
generated type name (`RWZAlpha.var"#467#468"{...}`), and that name is a
*position-dependent gensym*: it identifies a closure only relative to one
particular compiled image of the package. `run_compute_alpha`'s
`recycle_workers` option restarts workers between chunks, and a restarted
worker reloads the package from disk -- so if the on-disk package has been
recompiled since the master loaded it, the master's `var"#467#468"` and
the worker's `var"#467#468"` are different closures, and `pmap`'s payload
fails to deserialize with a bare `TypeError: expected UnionAll`. Seen in
practice on a multi-hour run whose first chunk straddled an edit to the
package. A named type resolves by its name instead, so it survives any
recompilation that leaves its fields intact.

Every field is parametrically typed because the pipeline legitimately
passes several different types here: `rs`, the ω grid, and the noise floor
may be `Rational`/`BigFloat` on exact-input runs or `Float64` otherwise,
and `ω_pos`/`ω_neg` may be `Inf` (no cutoff found) alongside a `Rational`
counterpart on the other branch.

Declared `<: Function` because `ProgressMeter.progress_pmap` dispatches
its call-counting on `Function`; a bare callable struct is rejected there.
"""
struct AlphaGridJob{F,T,R,W,S,P,N,K} <: Function
    compute_fn::F
    ωtable::T
    l::Int
    m::Int
    rs::R
    invW::W
    noise_floor::S
    ω_pos::P
    ω_neg::N
    compute_kwargs::K
end

function (job::AlphaGridJob)(i)
    thisω = job.ωtable[i]
    if thisω >= 0
        (thisω == 0 || thisω > job.ω_pos) && return zero(ComplexF64)
        return job.compute_fn(job.l, job.m, job.rs, thisω, job.invW, job.noise_floor;
            ω_threshold=job.ω_pos, job.compute_kwargs...)
    else
        thisω < job.ω_neg && return zero(ComplexF64)
        return job.compute_fn(job.l, job.m, job.rs, thisω, job.invW, job.noise_floor;
            ω_threshold=abs(job.ω_neg), job.compute_kwargs...)
    end
end

"""
    mode_list(l)

`[(l, l), (l, l-1), ..., (l, 1)]` -- the modes actually computed. Matches
`ListModes` in the original scripts: `m = 0` and negative `m` are not
computed, relying on the (l,m) ↔ (l,-m) complex-conjugate symmetry of the
source and on `m = 0` not contributing.
"""
mode_list(l::Integer) = [(l, m) for m in l:-1:1]

"""
    _recycle_workers!()

Kills every current `Distributed` worker (`workers()`) and respawns the
same number of fresh ones with the same `--project` flags, then reloads
`RWZAlpha` on them. A no-op when running serially, i.e. no workers were
ever added with `addprocs` (checked via `nprocs() == 1`, *not*
`nworkers() == 0` -- `nworkers()` is `1`, not `0`, in that case, by
`Distributed`'s own convention of counting the calling process itself as
the sole "worker" when none other exist; using that check here would make
this function try to `rmprocs` the master process, which `Distributed`
silently refuses -- a harmless but pointless warning, not a crash, though
still worth avoiding by checking the right thing). See
`run_compute_alpha`'s `recycle_workers` keyword for why this exists:
bounding a Julia worker's resident memory growth over a long,
`BigFloat`-heavy `pmap` run by periodically starting clean processes
instead of relying on GC to reclaim everything within one.

Reloads with `remotecall_fetch(Main.eval, p, :(using RWZAlpha))` on each
new worker `p`, not the more familiar `@everywhere using RWZAlpha`: that
macro expands to a `:toplevel` expression, which is only legal directly at
a file's/REPL's top level, not nested inside a function body like this
one -- `remotecall_fetch` is the ordinary function call `@everywhere`
itself compiles down to, and has no such restriction.
"""
function _recycle_workers!()
    nprocs() == 1 && return nothing
    n = nworkers()
    exeflags = "--project=$(Base.active_project())"
    rmprocs(workers())
    new_workers = addprocs(n; exeflags=exeflags)
    for p in new_workers
        remotecall_fetch(Main.eval, p, :(using RWZAlpha))
    end
    return nothing
end

"""
    run_compute_alpha(part, l, eccs, ω_cutoff, ω_spacing; kwargs...)

Runs the full α(ω) pipeline for `part` (`:In` or `:Up`), angular number
`l`, over the eccentricities `eccs`. For each eccentricity, computes `rs =
(6+2e)/(1+e)` and loops over `mode_list(l)`; for each mode, finds the
positive/negative ω cutoffs via `find_threshold`, then evaluates
`compute_alpha_in`/`compute_alpha_up` in parallel (via `pmap`) over the
active ω values, in chunks of `chunk_size`, writing and checkpointing each
chunk to disk before moving on to the next. The final per-eccentricity
CSV has columns `e,l,m,omega,ReC,ImC` where `(ReC,ImC)` is the *Fourier
mode* `i·α(ω)/(ω - mΩs)` (matching the original `fourierChunk =
I resultsChunk/(omegaChunk - m Ωs)` conversion), not α(ω) itself.

Keyword arguments:
  * `chunk_size = 100` -- number of ω values computed per checkpoint chunk.
  * `order_of_magnitude_divisor = 1e12` -- the per-mode noise floor is
    `abs(alpha_s(...)) / order_of_magnitude_divisor`, matching
    `OrderOfMagnitudeIn = Abs[\\[Alpha]s[...]/10^12]`.
  * `output_dir = "."` -- directory for the CSV/flag files.
  * `label = string(part)` -- distinguishes output/flag file names between
    orbit types/parts (e.g. `"HomoIn"` vs `"HomoUp"` in the original scripts).
  * `modes = mode_list(l)` -- which `(l, m)` pairs to compute; defaults to
    every `m` from `l` down to `1`, but can be overridden (e.g. `[(l, m)]`)
    to restrict a run to a single mode without paying for the others.
  * `modes_label = ""` -- inserted into the per-eccentricity checkpoint
    flag and final CSV filename, right after `l`. Needed whenever `modes`
    is restricted to less than the full `mode_list(l)`: those two
    filenames are otherwise keyed only on `(part, l, e)`, so e.g. running
    with `modes=[(5,4)]` and later `modes=[(5,5)]` for the same `e` would
    see the first run's completion flag, skip entirely, and then
    overwrite its CSV -- silent data loss, not just a skipped
    recomputation. Per-mode temp files/flags (`mode_temp`, `mode_flag`
    below) already include `m` and do not need this; it is specifically
    the outer, whole-run bookkeeping that does. Leave at `""` (matching
    prior behaviour) when `modes` really is the full `mode_list(l)` --
    e.g. `modes_label="_m4"` for a `modes=[(l,4)]` call.
  * `compute_kwargs = (extended_precision_retry=false,)` -- extra keyword
    arguments forwarded to every `compute_alpha_in`/`compute_alpha_up`
    call. Defaults to *disabling* the `BigFloat` extended-precision retry
    (see `AlphaHomoclinic.jl`): confirmed by direct timing, a single retry
    can take tens of minutes at the precision needed to resolve deep
    cancellation for far-from-resonance ω (most of a typical grid), so
    leaving it enabled by default would make bulk runs impractically slow.
    This is a *cost* trade-off, not an accuracy one -- the retry does
    converge to the correct answer once precision is pushed far enough
    (confirmed against an independent reference computation), but doing
    so also requires `rs`/`ω` themselves to be exact (`Rational`, not
    `Float64` -- see the IMPORTANT note in `AlphaHomoclinic.jl`'s module
    docstring), which this driver's `Float64`-based `rs`/ω-grid
    construction does not currently provide either. Pass
    `compute_kwargs=(extended_precision_retry=true, max_precision=50)` (and
    supply exact-rational `rs`/ω upstream) to opt into the full-accuracy,
    much-slower path for a run where that cost is acceptable.
  * `recycle_workers = false` -- when `true` (and only meaningful with
    `Distributed` workers actually running, i.e. `nworkers() > 0`), kills
    and respawns every worker process (see `_recycle_workers!`) after each
    checkpoint chunk. `BigFloat`-heavy, long-running `pmap` workloads are a
    known case where a Julia worker's resident memory keeps growing over
    the process's lifetime (compiled-method-cache growth across many
    distinct call shapes, and allocator fragmentation from GMP-backed
    `BigFloat` arithmetic) without ever being reclaimed by the GC within
    that process; periodically starting fresh worker processes is the
    standard workaround. Off by default so existing single-chunk/short runs
    pay no extra cost; worth enabling for a long `max_precision`-heavy run
    with `chunk_size` small enough that the periodic respawn overhead
    (dominated by `RWZAlpha` precompilation on each fresh worker, order of
    seconds) is negligible next to a chunk's own runtime.
"""
function run_compute_alpha(part::Symbol, l::Integer, eccs, ω_cutoff::Real, ω_spacing::Real;
    chunk_size::Integer=100, order_of_magnitude_divisor::Real=1e12,
    output_dir::AbstractString=".", label::AbstractString=string(part),
    modes=mode_list(l), modes_label::AbstractString="",
    compute_kwargs::NamedTuple=(extended_precision_retry=false,),
    recycle_workers::Bool=false)
    part in (:In, :Up) || throw(ArgumentError("part must be :In or :Up, got $part"))
    compute_fn = part === :In ? compute_alpha_in : compute_alpha_up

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

            order_of_magnitude = abs(alpha_s(l_, m, rs, part, invW)) / order_of_magnitude_divisor

            ω_pos = find_threshold(compute_fn, l_, m, rs, 1, invW, order_of_magnitude, ω_cutoff)
            ω_neg = find_threshold(compute_fn, l_, m, rs, -1, invW, order_of_magnitude, ω_cutoff)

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
                job = AlphaGridJob(compute_fn, ωtable, l_, m, rs, invW,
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
