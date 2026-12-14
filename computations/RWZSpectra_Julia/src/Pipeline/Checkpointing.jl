"""
Chunked CSV output and flag-file checkpointing for long-running α(ω)
computations -- essential for multi-day cluster runs that must be able to
resume after a node failure or a wall-time limit without redoing
already-computed frequencies.
"""

using CSV
using DataFrames
using Printf

"Path of the checkpoint flag file for a computation stage identified by `name`."
flag_path(name::AbstractString) = name * ".flag"

"Whether the checkpoint flag for `name` has already been written."
is_done(name::AbstractString) = isfile(flag_path(name))

"Writes the checkpoint flag for `name`, marking it as completed."
function mark_done(name::AbstractString)
    write(flag_path(name), "done")
    return nothing
end

"""
    append_fourier_modes_csv(filename, e, l, m, ω_chunk, val_chunk)

Appends one chunk of `(ω, α)` results to `filename * ".csv"`, writing the
header only if the file does not yet exist (or is empty). Matches
`AppendFourierModesChunkCSV`.

`e`/`ω_chunk` are written through `float(...)` regardless of the type
used internally to *compute* them (`run_compute_alpha` may pass exact
`Rational` eccentricities/ω grids so the `BigFloat` extended-precision
retry genuinely benefits from them, see `AlphaHomoclinic.jl`'s module
docstring) -- the CSV is a plain-numeric interchange format, not a store
of exact values, and printing a `Rational` directly (`3//20`) would not
parse as a number in downstream tools.
"""
function append_fourier_modes_csv(filename::AbstractString, e, l, m, ω_chunk::AbstractVector, val_chunk::AbstractVector{<:Complex})
    path = filename * ".csv"
    is_new = !isfile(path) || filesize(path) == 0
    open(path, "a") do io
        is_new && println(io, "\"e\",\"l\",\"m\",\"omega\",\"ReC\",\"ImC\"")
        for k in eachindex(ω_chunk)
            println(io, format_decimal_csv(e), ",", l, ",", m, ",",
                "\"", format_exact_csv(ω_chunk[k]), "\",",
                "\"", format_wolfram_real(real(val_chunk[k])), "\",",
                "\"", format_wolfram_real(imag(val_chunk[k])), "\"")
        end
    end
    return nothing
end

"""
    format_exact_csv(ω)

Renders an ω grid value for the CSV's `omega` column, keeping it *exact*
when it is exact: a `Rational` is written as `num/den` (`-4709/2000`), an
`Integer` as itself, anything else falls back to its decimal form.

This matters beyond cosmetics. The ω grid is built from exact rationals
precisely so the extended-precision retry ladder has something exact to
re-derive from (see the IMPORTANT note in `AlphaHomoclinic.jl`'s module
docstring); writing `0.13600000000000001` into the CSV would discard that
exactness at the last step, leaving downstream consumers unable to
reconstruct which grid point a row belongs to. The Mathematica implementation
writes this column the same way, so its own outputs and this package's are
directly diffable.
"""
format_exact_csv(ω::Rational) =
    isone(denominator(ω)) ? string(numerator(ω)) : string(numerator(ω), "/", denominator(ω))
format_exact_csv(ω::Integer) = string(ω)
format_exact_csv(ω) = string(float(ω))

"""
    format_decimal_csv(x)

Renders the eccentricity for the CSV's `e` column in plain decimal
notation (`0.00001`), never scientific (`1.0e-5`) -- matching how the
Mathematica implementation writes the same column, so its files and this
package's stay directly comparable. Falls back to Julia's default
representation for magnitudes too small to survive fixed-point
formatting.
"""
function format_decimal_csv(x)
    v = float(x)
    v == 0 && return "0"
    s = Printf.@sprintf("%.15f", v)
    s = rstrip(s, '0')
    endswith(s, '.') && (s *= "0")
    # "%.15f" underflows to 0.000... for very small |v|; keep such values
    # exact rather than silently writing a zero eccentricity.
    parse(Float64, s) == 0 && return string(v)
    return s
end

"""
    format_wolfram_real(x)

Renders a real number in the `*^` exponent notation used by the Mathematica
implementation's CSV export (`-1.0934643250398413*^-13`), with exact zero as a
bare `0`. `parse_wolfram_real` in `WronskianData.jl` is the inverse, so
files written here round-trip through this package's own reader.
"""
function format_wolfram_real(x::Real)
    x == 0 && return "0"
    s = string(float(x))
    return replace(s, "e" => "*^")
end

"""
    merge_csv_files(final_filename, temp_filenames)

Concatenates the per-mode temporary CSV files into `final_filename *
".csv"`.

Done by copying data lines verbatim rather than round-tripping through a
`DataFrame`: the `omega` column holds exact rationals as strings
(`"-4709/2000"`, see `format_exact_csv`) and the value columns use `*^`
exponent notation, neither of which survives being parsed into numeric
columns and re-serialized. Copying bytes also keeps the merge cheap on the
multi-hundred-thousand-row files a full grid produces.
"""
function merge_csv_files(final_filename::AbstractString, temp_filenames::AbstractVector{<:AbstractString})
    header = "\"e\",\"l\",\"m\",\"omega\",\"ReC\",\"ImC\""
    open(final_filename * ".csv", "w") do out
        println(out, header)
        for f in temp_filenames
            path = f * ".csv"
            isfile(path) || continue
            open(path, "r") do io
                first_line = true
                for line in eachline(io)
                    # skip each part's own header, keep every data line verbatim
                    if first_line
                        first_line = false
                        startswith(line, "\"e\"") && continue
                    end
                    isempty(strip(line)) || println(out, line)
                end
            end
        end
    end
    return nothing
end
