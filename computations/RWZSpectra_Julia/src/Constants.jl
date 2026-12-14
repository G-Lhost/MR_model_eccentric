"""
Shared physical constants and small algebraic helpers used throughout the
package (Schwarzschild geometry, angular factors that appear in both the
Regge-Wheeler/Zerilli potentials and the source terms).

Geometrized units with G = c = 1 are used throughout, and the background
black hole mass is fixed to M = 1.
"""

"Schwarzschild mass (geometrized units, G = c = 1)."
const M = 1.0

"Horizon (event horizon) areal radius r_+ = 2M."
const RP = 2.0

"Specific energy at the innermost stable circular orbit (ISCO)."
const EGISCO = 2sqrt(2) / 3

"Specific angular momentum at the ISCO."
const LGISCO = 2sqrt(3)

"""
    schwarzschild_f(r)

Schwarzschild lapse function f(r) = 1 - 2M/r.
"""
schwarzschild_f(r) = 1 - 2M / r

"""
    gamma_l(l)

Angular factor γ_l = (l + 2)(l - 1)/2, appearing throughout the odd/even
Regge-Wheeler-Zerilli potentials and source terms.
"""
gamma_l(l) = (l + 2) * (l - 1) / 2

"""
    lambda_l(l, r)

Λ_l(r) = γ_l + 3M/r, the Zerilli "angular momentum" combination evaluated at
areal radius `r`.
"""
lambda_l(l, r) = gamma_l(l) + 3M / r

"""
    lfac(l)

Ratio (l-2)!/(l+2)!, valid for integer l ≥ 2.
"""
lfac(l::Integer) = factorial(l - 2) / factorial(l + 2)

"""
    complex_type(x)

The complex type matching `x`'s own precision (`ComplexF64` for
`Float64`/`ComplexF64`, `Complex{BigFloat}` for `BigFloat`/
`Complex{BigFloat}`, etc.). Used throughout the RWZ solver/quadrature core
to build zero/one/accumulator values generically, so that the whole
pipeline can be re-run in extended (`BigFloat`) precision for the handful
of frequencies where Float64 turns out not to be accurate enough -- see
`AlphaHomoclinic.jl`.
"""
complex_type(x) = typeof(complex(x))

"""
    tortoise(r)

Schwarzschild tortoise-like coordinate used in the hyperboloidal-slicing
(HS) reformulation of the Regge-Wheeler/Zerilli equations:

    x(r) = r + 2M log((r - 2M)/(2M))

Note this is *not* the usual asymptotically-matched tortoise coordinate
(no additive constant fixing x(r) - r → 0 at infinity is applied); it is
exactly the combination used by the homogeneous solvers and by the
oscillatory phase e^{±iωx(r)} in the rescaled kernels.
"""
tortoise(r) = r + 2M * log((r - RP) / 2)
