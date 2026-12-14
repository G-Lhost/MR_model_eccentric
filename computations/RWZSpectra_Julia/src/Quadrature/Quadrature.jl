"""
Unified quadrature entry points, gathering the classical, double-exponential
and Levin (oscillatory) backends implemented alongside this file.
"""

include("ClassicalRules.jl")
include("DoubleExponential.jl")
include("LevinOscillatory.jl")
include("LevinOscillatoryAdaptatif.jl")

"""
    integrate(f, a, b; method=:double_exponential, kwargs...)

Dispatch to one of the non-oscillatory-aware quadrature backends. `method`
is one of:

  * `:double_exponential` (default) -- `DoubleExponentialFormulas.jl`
  * `:tanh_sinh` -- dependency-free fallback for `:double_exponential`
  * `:gauss_kronrod` -- adaptive, via `QuadGK.jl`
  * `:gauss_legendre` -- fixed-order (keyword `n`, default 32)
  * `:adaptive_gauss_legendre`
  * `:clenshaw_curtis` -- fixed-order (keyword `n`, default 32)
  * `:adaptive_clenshaw_curtis`

For the strongly oscillatory boundary regions, use `integrate_oscillatory`
instead, which implements the Levin method.
"""
function integrate(f, a, b; method::Symbol=:double_exponential, kwargs...)
    method === :double_exponential && return double_exponential(f, a, b; kwargs...)
    method === :tanh_sinh && return tanh_sinh_quadrature(f, a, b; kwargs...)[1]
    method === :gauss_kronrod && return adaptive_gauss_kronrod(f, a, b; kwargs...)
    method === :gauss_legendre && return gauss_legendre(f, a, b, get(kwargs, :n, 32))
    method === :adaptive_gauss_legendre && return adaptive_gauss_legendre(f, a, b; kwargs...)
    method === :clenshaw_curtis && return clenshaw_curtis_integral(f, a, b, get(kwargs, :n, 32))
    method === :adaptive_clenshaw_curtis && return adaptive_clenshaw_curtis(f, a, b; kwargs...)
    throw(ArgumentError("Unknown quadrature method: $method"))
end

"""
    integrate_oscillatory(amplitude, phase, a, b; method=:levin, dphase=nothing, kwargs...)

Integrate `∫_a^b amplitude(x) exp(i phase(x)) dx` with an oscillation-aware
method (`amplitude` and `phase` given as two separate functions, mirroring
the "explicit kernel" form of Levin's method). `method = :levin` is
presently the only backend; supply `dphase` (the analytic derivative of
`phase`) to avoid automatic differentiation.
"""
function integrate_oscillatory(amplitude, phase, a, b; method::Symbol=:levin, dphase=nothing, kwargs...)
    method === :levin || throw(ArgumentError("Unknown oscillatory quadrature method: $method"))
    return dphase === nothing ?
           levin_integrate_adaptive(amplitude, phase, a, b; kwargs...) :
           levin_integrate_adaptive(amplitude, phase, dphase, a, b; kwargs...)
end
