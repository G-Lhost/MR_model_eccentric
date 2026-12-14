"""
Classical (non-oscillatory-aware) quadrature rules: fixed-order and
adaptive Gauss-Legendre, adaptive Gauss-Kronrod (via QuadGK.jl), and
Clenshaw-Curtis. These work natively on complex-valued integrands (no need
to split real/imaginary parts): all three backing libraries (
`FastGaussQuadrature`, `QuadGK`, and our own Clenshaw-Curtis) accept any
number type supporting `+`, `*` by a real weight.

These are the right tool away from strongly oscillatory regions of the
integration domain; see `LevinOscillatory.jl` and `DoubleExponential.jl`
for the methods used near the oscillatory boundaries.
"""

using FastGaussQuadrature
using QuadGK

"""
    gauss_legendre(f, a, b, n=32)

Fixed n-point Gauss-Legendre quadrature of `f` over `[a, b]`.
"""
function gauss_legendre(f, a, b, n::Integer=32)
    x, w = gausslegendre(n)
    half = (b - a) / 2
    mid = (a + b) / 2
    return half * sum(w[i] * f(half * x[i] + mid) for i in eachindex(x))
end

"""
    adaptive_gauss_legendre(f, a, b; tol=1e-12, n=32, maxdepth=20)

Gauss-Legendre quadrature with recursive bisection, refining until the
one-level split agrees with the unsplit estimate to within `tol`.
"""
function adaptive_gauss_legendre(f, a, b; tol=1e-12, n::Integer=32, maxdepth::Integer=20, depth::Integer=0)
    I = gauss_legendre(f, a, b, n)
    m = (a + b) / 2
    I1 = gauss_legendre(f, a, m, n)
    I2 = gauss_legendre(f, m, b, n)
    if abs(I - (I1 + I2)) < tol || depth >= maxdepth
        return I1 + I2
    end
    return adaptive_gauss_legendre(f, a, m; tol=tol / 2, n=n, maxdepth=maxdepth, depth=depth + 1) +
           adaptive_gauss_legendre(f, m, b; tol=tol / 2, n=n, maxdepth=maxdepth, depth=depth + 1)
end

"""
    adaptive_gauss_kronrod(f, a, b; rtol=1e-10, atol=0.0)

Adaptive Gauss-Kronrod quadrature, delegating to `QuadGK.jl` (well tested,
supports complex-valued integrands natively). Returns the integral value
only (see `quadgk` directly if the error estimate is also needed).
"""
function adaptive_gauss_kronrod(f, a, b; rtol=1e-10, atol=0.0)
    val, _ = quadgk(f, a, b; rtol=rtol, atol=atol)
    return val
end

"""
    chebyshev_lobatto_points(n)

Chebyshev-Gauss-Lobatto points on [-1, 1] (`n` points, including both
endpoints), used by both the Clenshaw-Curtis rule below and the Levin
collocation method in `LevinOscillatory.jl`.
"""
chebyshev_lobatto_points(n::Integer) = [cos(k * pi / (n - 1)) for k in 0:(n-1)]

"""
    clenshaw_curtis_weights(N)

Weights for Clenshaw-Curtis quadrature on `N+1` Chebyshev-Gauss-Lobatto
points over `[-1, 1]` (Trefethen's `clencurt` algorithm, *Spectral Methods
in MATLAB*, ch. 12).
"""
function clenshaw_curtis_weights(N::Integer)
    N >= 2 || throw(ArgumentError("N must be >= 2, got $N"))
    theta = [k * pi / N for k in 0:N]
    w = zeros(N + 1)
    v = ones(N - 1)
    ii = 2:N
    if iseven(N)
        w[1] = 1 / (N^2 - 1)
        w[end] = w[1]
        for k in 1:(N÷2-1)
            v .-= 2 .* cos.(2k .* theta[ii]) ./ (4k^2 - 1)
        end
        v .-= cos.(N .* theta[ii]) ./ (N^2 - 1)
    else
        w[1] = 1 / N^2
        w[end] = w[1]
        for k in 1:((N-1)÷2)
            v .-= 2 .* cos.(2k .* theta[ii]) ./ (4k^2 - 1)
        end
    end
    w[ii] .= 2 .* v ./ N
    return w
end

"""
    clenshaw_curtis(f, n=32)

Clenshaw-Curtis quadrature of `f` over `[-1, 1]` using `n` points (`n`
will be rounded up to the nearest even number).
"""
function clenshaw_curtis(f, n::Integer=32)
    N = 2 * cld(n, 2)
    x = chebyshev_lobatto_points(N + 1)
    w = clenshaw_curtis_weights(N)
    return sum(w[i] * f(x[i]) for i in eachindex(x))
end

"""
    clenshaw_curtis_integral(f, a, b, n=32)

Clenshaw-Curtis quadrature of `f` over `[a, b]`.
"""
function clenshaw_curtis_integral(f, a, b, n::Integer=32)
    jac = (b - a) / 2
    rescaled(t) = f(t * jac + (a + b) / 2)
    return jac * clenshaw_curtis(rescaled, n)
end

"""
    adaptive_clenshaw_curtis(f, a, b; tol=1e-10, n=32, maxdepth=20)

Clenshaw-Curtis quadrature with recursive bisection (same refinement
strategy as `adaptive_gauss_legendre`).
"""
function adaptive_clenshaw_curtis(f, a, b; tol=1e-10, n::Integer=32, maxdepth::Integer=20, depth::Integer=0)
    I = clenshaw_curtis_integral(f, a, b, n)
    m = (a + b) / 2
    I1 = clenshaw_curtis_integral(f, a, m, n)
    I2 = clenshaw_curtis_integral(f, m, b, n)
    if abs(I - (I1 + I2)) < tol || depth >= maxdepth
        return I1 + I2
    end
    return adaptive_clenshaw_curtis(f, a, m; tol=tol / 2, n=n, maxdepth=maxdepth, depth=depth + 1) +
           adaptive_clenshaw_curtis(f, m, b; tol=tol / 2, n=n, maxdepth=maxdepth, depth=depth + 1)
end
