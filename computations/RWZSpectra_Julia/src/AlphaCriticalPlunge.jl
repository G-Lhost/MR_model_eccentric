"""
Top-level α(ω) computation for the critical-plunge orbit: the
normalization/order-of-magnitude estimator `alpha_s_critical_plunge` and
the single per-frequency pipeline `compute_alpha_in_critical_plunge` (the
"up" homogeneous solution is not implemented for this orbit -- see
`Trajectories/OrbitTypes.jl`'s `CriticalPlungeOrbit` docstring -- so there
is no `compute_alpha_up_critical_plunge`).

Integration strategy: unlike the homoclinic pipeline's
`_integrate_alpha_branches` (two `sr=±1` branches, each split into a
near-`rs` and a far piece), the critical-plunge integral has only *one*
branch (`sr = +1` always, and the rescaled "in" solution's outgoing
component `Rp` is identically zero by construction -- see
`CriticalPlungeKernels.jl`) over the single physical domain between `rs`
(the unstable circular orbit) and `2M` (the horizon) -- traversed from
`rs` down to `2M`, matching the direction the particle actually falls (see
`_integrate_critical_plunge`'s docstring for why the *direction* of this
integral, not just its endpoints, has to match the Mathematica implementation).
`regge_wheeler_in_rescaled`/`zerilli_in_rescaled`'s returned `ψ, dψ`
callables are already smooth and finite across that entire domain by
construction (they switch to the analytic horizon Frobenius series below
their own ODE/series matching radius, valid all the way to the horizon)
-- so a *single* adaptive Gauss-Kronrod quadrature call covers the whole
domain, replacing the Mathematica implementation's six-piece Levin/
DoubleExponential cascade (itself needed there mainly to keep each piece's
`WorkingPrecision` request cheap, not because the integrand actually has
internal boundaries).

The lower integration bound is nudged a few `eps` above `2M` rather than
using `2M` exactly: the rescaled source terms `Aodd`/`Bodd`/etc. reused
from `Sources/HomoclinicSources.jl` (see `CriticalPlungeKernels.jl`) carry
an explicit `(rp-2)^n` prefactor that is divided back out numerically, and
while ordinary floating-point division recovers the finite rescaled value
to a few ULPs anywhere `rp` is representably different from `2` (this is
benign round-off, not the catastrophic cancellation `g_homoclinic`'s
docstring in `Trajectories/Homoclinic.jl` describes -- there is no
subtraction of nearly-equal O(1) quantities involved), the literal
floating-point value `2.0` makes `(rp-2)^n` exactly `0.0`, producing a
`0/0 = NaN`. The nudge sidesteps that one exact point at a physically
negligible cost (the integrand is finite there, so shaving an
`eps`-sized sliver off the domain changes the integral by an
`eps`-sized amount, utterly negligible next to any tolerance this package
uses).

Precision escalation mirrors `AlphaHomoclinic.jl`'s tiered design
(`Float64` -> `Double64` -> `BigFloat`), but the trustworthiness
diagnostic is simpler: with only one integral (no second branch to cancel
against), `quadgk`'s own returned error estimate is used directly, rather
than the between-branch "cancellation ratio" `_integrate_alpha_branches`
relies on (necessary there only because comparing two already-summed
branches is the sole cancellation signal available once
`_quadgk_or_fallback` has discarded `quadgk`'s own per-call error
estimate).

**The ISCO limit (`e = 0`, `rs = 6`) needs its own integration path, and
gets one** -- `_integrate_critical_plunge_isco`, which is where the
singularity structure, the method, and its measured accuracy are
documented. In short: at `rs = 6` the apoapsis collides with `rs`, the
integrand's amplitude diverges as `(rs-r)^(-1/2)` and its phase as
`~1/√(rs-r)`, and no general-purpose adaptive quadrature can resolve that
endpoint. Substituting `u = √(rs - r)` removes the amplitude divergence
exactly, and the residual infinitely-oscillating sliver is evaluated
analytically instead of numerically.

Validated end-to-end against independently computed reference values at
`l=2, m=2` (an `e = 1e-5` grid, close enough to `e = 0` to compare
directly): α(ω) agrees to `~1e-3` relative across five orders of magnitude
of ω, from `1.0895e-4` at `ω=1.1361` (reference `1.0907e-4`) down to
`4.2174e-13` at `ω=2.6361` (reference `4.2222e-13`), and the ω cutoff
`find_threshold_dichotomy` derives from those values, `2.7271`, matches
the reference grid's own extent (`2.7295`) to 0.1%.

**Cost is the real constraint at the ISCO limit, not accuracy.** Every
probe escalates past `Float64` (see below), and the escalated tiers are
expensive here: the validation run above took `~1000-1700s` *per ω point*,
and `4565s` for a single branch of a single mode's threshold search.
Budget accordingly for a full grid, and consider lowering
`find_threshold_dichotomy`'s `probe_precision` if a cutoff good to `~1e-3`
is enough (it decides only which ω to tabulate, not the tabulated values).

**Why every ISCO probe escalates**: the Float64 pass's `quadgk` error
estimate is unreliable near `rs = 6` -- `_integrate_critical_plunge_isco`
approximates its analytic tail term's error rather than measuring it -- so
it cannot be trusted to *decide whether to escalate* either, not just to
bound the final answer. `compute_alpha_in_critical_plunge` therefore
forces escalation whenever `rs >= 5999/1000`, regardless of what that
pass's own `err_untrustworthy` flag says. This was found the hard way, via
`find_threshold_dichotomy` (`OmegaGrid.jl`) reporting a plateau at
`l=2, m=2, rs=6`, back when the unescalated `Float64` value was accepted
and was wrong by orders of magnitude while self-reporting as fine. The
cross-tier agreement check below (mirroring `_compute_alpha`'s fix in
`AlphaHomoclinic.jl`) is correspondingly *not* applied in this regime:
comparing `Double64` against a `Float64` value already known to be
unreliable would reject good `Double64` results and force a needless
`BigFloat` escalation on every ISCO-adjacent point.
"""

"""
    alpha_s_critical_plunge(l, m, rs, invW)

Order-of-magnitude / normalization estimate of α for the critical-plunge
orbit, evaluated with the (non-rescaled) homogeneous solution's kernel
exactly at `rp = rs` (not integrated over r) at the exact orbital
frequency `ωs = |m| Ωs`. Mirrors `alpha_s` (`Homoclinic.jl`/
`AlphaHomoclinic.jl`), but with a single `sr=+1` term (no branch sum) and
`phi0_plunge` (light-ring zero-point) in place of `phi0` (apoapsis
zero-point).
"""
function alpha_s_critical_plunge(l, m, rs, invW)
    r0In = 6.0
    am = abs(m)
    Ωs = Omega_p(rs, rs)
    ωs = am * Ωs
    invWs = invW(ωs)

    local Ks1
    if iseven(l + am)
        ψ, dψ, _, _ = zerilli_in(l, ωs, r0In)
        Ks1 = K_even(l, am, rs, rs, 1, ψ(rs), dψ(rs))
    else
        ψ, dψ, _, _ = regge_wheeler_in(l, ωs, r0In)
        Ks1 = K_odd(l, am, rs, rs, 1, ψ(rs), dψ(rs))
    end

    PHI0 = phi0_plunge(rs)
    return -Ks1 * invWs * cis(-am * PHI0)
end

"""
    _horizon_lower_bound(rs)

Lower integration bound for the critical-plunge domain: `2M` nudged up by
a few `eps` (see this file's module docstring for why the literal
floating-point value `2.0` itself is unsafe here). Scaled off `rs` (rather
than a bare constant) so the nudge scales correctly whether `rs` is
`Float64`, `Double64`, or `BigFloat`.
"""
_horizon_lower_bound(rs) = oftype(rs, 2) + 10 * eps(oftype(rs, 2)) * oftype(rs, rs)

"""
    _integrate_critical_plunge(l, m, rs, ψ, dψ, ω, invW; atol, rtol)

The critical-plunge pipeline's single quadrature integral, over the
physical domain from `rs` down to `_horizon_lower_bound(rs)` (*not* the
other way around -- see below), using the rescaled "in" homogeneous
solution `ψ, dψ` (e.g. from `regge_wheeler_in_rescaled`/
`zerilli_in_rescaled`). Returns `(invW(ω)*val, rel_err)`, where `rel_err`
is `quadgk`'s own absolute error estimate divided by `|val|` -- used by
`_compute_alpha_critical_plunge` in place of the homoclinic pipeline's
between-branch cancellation ratio (see this file's module docstring).

Integration direction matters here and is easy to get backwards: the
Mathematica implementation's own `NIntegrate[intC[rp],{rp,r1,r2},...]` calls for
this orbit all have `r1 > r2` (e.g. `{rp,rs,4}`, `{rp,4,3}`, down to
`{rp,rin,2}` -- always the larger bound first), which computes
`∫_{r1}^{r2} = -∫_{r2}^{r1}`, i.e. the *negative* of the naively-expected
`∫_{2M}^{rs}`. Physically this matches the plunge trajectory itself, which
moves inward (decreasing `r`) as its own parameter increases -- `rs -> 2M`
is the "forward" direction, not `2M -> rs`. `quadgk(f, a, b)` honors `a >
b` the same way `NIntegrate` does (negating the result relative to `a <
b`), so this is replicated simply by integrating from `rs` to
`_horizon_lower_bound(rs)`, not the reverse.

Near the ISCO limit (`rs` close to `6`), a single whole-domain `quadgk`
call is not safe *or* reliably accurate, and is not used even as the first
attempt: `φ_p`/`t_p` (`Trajectories/CriticalPlunge.jl`) diverge as
`rp -> rs` for *any* `rs` (`atanh(x) -> ∞` as its argument `-> 1`, the
value it takes exactly at `rp = rs`), but only logarithmically for
`rs < 6` -- mild enough that plain `quadgk` over the whole domain resolves
it fine (confirmed for `rs` down to `5.2`) -- while at `rs = 6` the
corresponding formula is `~1/√(6-rp)`, a much steeper power-law
acceleration of the integrand's own oscillation frequency right at the
domain's own upper endpoint. Confirmed by direct testing at `rs = 6`: a
single `quadgk` call not only can throw a literal `DomainError` (from
`NaN` a `Double64` evaluation produced within `~1e-13` of `rp = rs`) but,
even when it does not throw, silently *under*-reports its own error --
requesting `rtol` from `1e-6` down to `1e-13` returned bit-identical
"converged" output throughout, while comparing against a `Double64`/
`BigFloat` re-evaluation of the same point found the true relative error
was actually closer to `1e-3`, three orders of magnitude worse than
`quadgk`'s own reported estimate. `5999/1000`, the threshold below, is not
an arbitrary round number: it is the Mathematica implementation's own empirically-
chosen cutoff for switching to a finer near-`rs` treatment (its own
`Compute\\[Alpha]In` branches on exactly this value) -- reused here as
independent confirmation that this acceleration is concentrated close
enough to `rs = 6` specifically that the generic (`rs < 5.999`) case does
not need to pay for the extra care.
"""
const _ISCO_NEAR_THRESHOLD = 5999 // 1000

"""
    _isco_truncation(::Type{T})

Distance `δ` from `rs = 6` at which the ISCO integration path stops
integrating numerically and switches to its analytic endpoint correction
(see `_integrate_critical_plunge_isco`). Chosen per floating-point type,
because the two error sources it balances move in opposite directions:
the neglected higher-order correction shrinks as `δ → 0` (like `δ²`),
while the oscillation `quadgk` must still resolve at its own endpoint
`rs - δ` accelerates like `δ^(-3/2)` and eventually exceeds what the type
can represent.

`1e-5` is the measured optimum, and it is deliberately the **same for
every floating-point type**. Against reference values at `l=2, m=2,
rs=6`, relative error improved steadily down to `δ = 1e-5` (`~8e-4` at
`ω=2`, `~3e-4` at `ω=1.886`) and then got *worse* at `1e-6` --
catastrophically so for the most cancellation-heavy point tested
(`ω=2.636`, `|α| ~ 4e-13`), because by then the integrand's oscillation
period at `r = rs - δ` has fallen to `~5e-11` in `r` and `quadgk` is
integrating noise rather than the function.

An earlier version gave the wider types a smaller `δ` (`1e-8`), on the
assumption that more precision buys the ability to sit closer to the
singularity. That was wrong, and measurably so: at `ω=2.636` the
`Double64` and `BigFloat` tiers then agreed with each other on
`|α| ≈ 2.64e-8` -- five orders of magnitude *worse* than the plain
`Float64` tier's `1.3e-12`, against a reference of `4.22e-13`. The limit
being hit is `quadgk`'s ability to *resolve* oscillation near its own
endpoint, which is a property of the quadrature rule and the integrand,
not of the arithmetic: at `δ = 1e-8` the period is `~5e-14` in `r`, and no
working precision makes an adaptive Gauss-Kronrod rule able to follow
that. Accuracy beyond what `δ = 1e-5` gives comes from carrying more terms
of the endpoint expansion (see `_integrate_critical_plunge_isco`), not
from moving the truncation point.
"""
_isco_truncation(::Type{T}) where {T} = T(1e-5)

"""
Width of the band below `rs` on which the ISCO path uses Levin collocation
instead of Gauss-Kronrod (see `_integrate_critical_plunge_isco`).

`1/2` comes from a direct three-way comparison (Gauss-Kronrod vs
tanh-sinh/double-exponential vs Levin) on nine subdomains spanning
`[2, 6]` at `l=2, m=2, rs=6, ω=2`, counting the integrand's own
oscillations on each:

  * Below `~15` oscillations per subdomain all three agree to `~1e-13`
    and Gauss-Kronrod is the cheapest -- so the bulk keeps it.
  * The double-exponential rule breaks down from `~250` oscillations
    onward (returning `0.0448 - 0.0458i` where the true value is
    `0.00209 + 0.00203i`, and off by a factor `~500` on the innermost
    band). It is not used anywhere on this orbit.
  * Gauss-Kronrod stays *accurate* much further but stops being
    affordable: on the three bands from `62` to `800` oscillations it
    burned its full `10^7`-evaluation budget (a flat `~16s` each, the
    signature of hitting the cap rather than converging) for what Levin
    returned in `~0.001s`, agreeing to `1e-13`.

`rs - 1/2` is where the oscillation count starts climbing steeply for the
frequencies this pipeline tabulates. End-to-end against reference values,
switching this band to Levin left the two easiest points unchanged, made
`ω=1.886` ~38x more accurate, and -- most importantly -- took the
deep-cancellation point `ω=2.636` (`|α| ~ 4e-13`, the regime that decides
the ω cutoff) from `232%` relative error down to `5.3%`, while also
running `~79x` faster there.
"""
const _ISCO_LEVIN_BAND = 1 // 2

"""
    _integrate_critical_plunge_isco(l, m, rs, ψ, dψ, ω, integration_gap; atol, rtol)

Integration path for the ISCO limit (`rs = 6`), where the integrand is
singular in a way no general-purpose quadrature can handle. Returns
`(value, abs_err_estimate)`.

At `rs = 6` the apoapsis `ra = 2rs/(rs-4)` coincides with `rs` itself, and
that root collision changes the integrand's character qualitatively rather
than by degree -- this is a bifurcation, not a limit, which is why it gets
its own path instead of a tighter tolerance on the generic one. Two
things happen at once as `rp → rs`:

  * `rpdot ∝ (rp - rs)·g` with `g ∝ √(ra - rp)`, so for `ra = rs` the
    kernel's `(Ωs - Ω_p)/rpdot` factor diverges as `(rs - rp)^(-1/2)`
    (verified numerically to 6 digits: the ratio times `√(rs-rp)` is
    constant at `1.06066`);
  * `φ_p` and `t_p` both diverge as `~1/√(rs - rp)`, so the phase does too
    (verified: `phase·√(rs-rp) → K ≈ -232.4` at `l=2, m=2, ω=2`), meaning
    the oscillation frequency grows without bound at the endpoint.

For `rs < 6` neither happens: `ra > rs` strictly, `g(rs) ≠ 0`, the
amplitude stays finite, and only a mild logarithmic phase divergence
remains -- which the generic path already handles.

The method here is a substitution plus an analytic endpoint term:

  1. Substituting `u = √(rs - r)` (`dr = -2u du`) exactly cancels the
     amplitude's `(rs-r)^(-1/2)` divergence -- confirmed numerically, the
     substituted amplitude converges to a finite constant (`≈ 10.53` for
     the case above) instead of growing. The phase becomes `≈ K/u`.
  2. `[lo, rs - δ]` is integrated normally (the substitution is not needed
     away from the endpoint, so this stays in `r` and reuses `quadgk`).
  3. The remaining sliver `u ∈ [0, √δ]` is *not* integrated numerically --
     its oscillation is unbounded. Instead it is evaluated by the leading
     asymptotic endpoint term, `A(u₀)·e^{iφ(u₀)}/(i·φ'(u₀))`, which is the
     first term of the standard non-stationary-phase (Levin) recursion
     `∫A e^{iφ} = [A e^{iφ}/(iφ')] - ∫(A/(iφ'))' e^{iφ}`. Its lower limit
     contributes nothing because `φ' → ∞` there, so the whole sliver
     reduces to one evaluation at `u₀ = √δ`.

Step 3 is what actually fixes the ISCO case, and its effect is not
marginal: at `l=2, m=2, rs=6`, dropping the sliver entirely (step 2 alone)
leaves an error *linear* in `δ`, which at the largest usable `δ` still put
|α| six orders of magnitude above the reference; adding this one term
brings `ω=2` to `1.4666e-9` against a reference `1.4655e-9`, and `ω=1.886`
to `6.3576e-9` against `6.3592e-9` -- four significant digits, in plain
`Float64`.
"""
function _integrate_critical_plunge_isco(l, m, rs, ψ, dψ, ω, integration_gap::Real; atol::Real, rtol::Real)
    integrand = integrand_alpha_critical_plunge(l, m, rs, ψ, dψ)
    amplitude_r, phase_r = integrand_alpha_critical_plunge_amplitude_phase(l, m, rs, ψ, dψ, ω)
    lo = _horizon_lower_bound(rs)

    δ = oftype(rs, _isco_truncation(typeof(float(rs))))
    u₀ = sqrt(δ)

    # Amplitude and phase in the substituted variable u = sqrt(rs - r),
    # including the `dr = -2u du` Jacobian. `A` is bounded as `u -> 0`;
    # `P` is not, which is exactly why the sliver below `u₀` is handled
    # analytically rather than by quadrature.
    A(u) = amplitude_r(rs - u^2) * (-2u)
    P(u) = phase_r(rs - u^2)
    dP(u) = ForwardDiff.derivative(P, u)

    # Three methods, each on the subdomain it is actually good at (see
    # `_ISCO_LEVIN_BAND` for the measurements behind the split):
    #   [lo, rs-band]   plain Gauss-Kronrod  -- smooth, few oscillations
    #   [rs-band, rs-δ] Levin collocation    -- hundreds to 10^4 oscillations
    #   [rs-δ, rs]      analytic endpoint    -- unbounded oscillation
    band = oftype(rs, _ISCO_LEVIN_BAND)
    gap = rs - band
    bulk, main_err = quadgk(r -> integrand(ω, r), gap, lo; atol=atol, rtol=rtol)
    near = levin_integrate_global_adaptive(amplitude_r, phase_r, rs - δ, gap;
        tol=rtol, max_panels=400)
    main = bulk + near

    # Two terms of the non-stationary-phase recursion, not one. The
    # recursion is `∫A e^{iφ} = [F e^{iφ}] - ∫F' e^{iφ}` with
    # `F₁ = A/(iφ')`, `F₂ = F₁ - (F₁)'/(iφ')`, ... ; each term shrinks by
    # `~u/K` (`K ≈ 232` here), so the one-term truncation leaves an error
    # `~|A|u₀³/K²`. At `δ = 1e-5` that is `~6e-12` -- fine for a typical
    # |α|, but *larger* than the deepest-cancellation values this pipeline
    # is expected to resolve (`|α| ~ 4e-13`), which is exactly where the
    # one-term version was measured to stall at `1.3e-12`. Carrying the
    # second term drops the residual to `~|A|u₀⁴/K³ ≈ 1e-16`, comfortably
    # below anything the surrounding tiers need, at the cost of one extra
    # derivative.
    #
    # `F₁'` is taken by central difference rather than `ForwardDiff`: `A`
    # closes over the ODE solution's dense interpolant, and this is a
    # small correction to a correction, so a few digits of derivative
    # accuracy are ample -- not worth risking autodiff through the solver's
    # interpolation.
    F₁(u) = A(u) / (im * dP(u))
    h = u₀ / 100
    dF₁ = (F₁(u₀ + h) - F₁(u₀ - h)) / (2h)
    F = F₁(u₀) - dF₁ / (im * dP(u₀))
    tail = F * cis(P(u₀))

    # Remaining error is the first *dropped* term, smaller than the second
    # kept one by another factor `~1/(φ'·u₀)`.
    tail_err = abs(dF₁ / (im * dP(u₀))) / max(abs(dP(u₀)) * u₀, one(real(typeof(δ))))
    return main + tail, main_err + tail_err
end

function _integrate_critical_plunge(l, m, rs, ψ, dψ, ω, invW; integration_gap::Real=1 // 10, atol::Real=0, rtol::Real=1e-10)
    integrand = integrand_alpha_critical_plunge(l, m, rs, ψ, dψ)
    lo = _horizon_lower_bound(rs)

    val, err = if rs >= oftype(rs, 6)
        _integrate_critical_plunge_isco(l, m, rs, ψ, dψ, ω, integration_gap; atol=atol, rtol=rtol)
    elseif rs >= oftype(rs, _ISCO_NEAR_THRESHOLD)
        _integrate_critical_plunge_split(integrand, ω, rs, lo, integration_gap; atol=atol, rtol=rtol)
    else
        try
            quadgk(r -> integrand(ω, r), rs, lo; atol=atol, rtol=rtol)
        catch e
            e isa DomainError || rethrow()
            _integrate_critical_plunge_split(integrand, ω, rs, lo, integration_gap; atol=atol, rtol=rtol)
        end
    end

    rel_err = abs(val) == 0 ? (err == 0 ? zero(rtol) : Inf) : abs(err) / abs(val)
    return invW(ω) * val, rel_err
end

"""
    _integrate_critical_plunge_split(integrand, ω, rs, lo, integration_gap; atol, rtol)

Fallback for `_integrate_critical_plunge` when the single-call `quadgk`
over the whole `[lo, rs]` domain throws a `DomainError` -- confirmed to
happen at the ISCO limit (`rs = 6`), where `φ_p`/`t_p` diverge as
`~1/√(6-rp)` approaching `rp = rs` (a *power-law* acceleration of the
integrand's own oscillation frequency, steeper than the plain logarithmic
divergence `atanh` gives for `rs < 6`, which plain `quadgk` over the whole
domain already handles fine on its own -- confirmed separately by direct
comparison against a manually-split reference at `rs = 6`, see
`AlphaCriticalPlunge.jl`'s module docstring history). Splits off a
dedicated near-`rs` piece, `[rs - integration_gap, rs]`, from the rest of
the domain -- mirroring `_integrate_alpha_branches`'s own near-`rs` split
in `AlphaHomoclinic.jl` -- and falls back further, on the near piece only,
to `tanh_sinh_quadrature_adaptive` (worst-first panel bisection, shrinking
the local oscillation count per panel as it refines toward `rs`) if
`quadgk` throws there too.
"""
function _integrate_critical_plunge_split(integrand, ω, rs, lo, integration_gap::Real; atol::Real, rtol::Real)
    gap = rs - integration_gap
    f = r -> integrand(ω, r)

    near = _quadgk_or_fallback(f, rs, gap; atol=atol, rtol=rtol,
        fallback=() -> tanh_sinh_quadrature_adaptive(f, rs, gap; tol=rtol)[1])
    far, far_err = quadgk(f, gap, lo; atol=atol, rtol=rtol)

    # `_quadgk_or_fallback` (and `tanh_sinh_quadrature_adaptive`) don't
    # return their own error estimate for the near piece -- `rtol*|near|`
    # is a conservative stand-in, so the combined estimate below doesn't
    # silently understate the total error just because that piece's own
    # uncertainty was dropped.
    return near + far, far_err + rtol * abs(near)
end

"""
    _homogeneous_solution_critical_plunge(l, m, ω, rs; kwargs...)

The critical-plunge orbit's homogeneous solution: always the *rescaled*
"in" solution (`regge_wheeler_in_rescaled`/`zerilli_in_rescaled`),
evaluated out to `r1g = 6M` (matching `r0In` in the Mathematica implementation).
`kwargs` are passed through to the solver (e.g. tighter tolerances for the
extended-precision retry below).
"""
function _homogeneous_solution_critical_plunge(l, m, ω, rs; kwargs...)
    r0In = oftype(rs, 6)
    return iseven(l + m) ? zerilli_in_rescaled(l, ω, r0In; kwargs...) : regge_wheeler_in_rescaled(l, ω, r0In; kwargs...)
end

"""
    _compute_alpha_critical_plunge_double64(l, m, rs, ω, invW; integration_gap=0.1,
                                             ode_maxiters=10^7, rel_err_digits_trigger=11.0)

Fast intermediate tier between the plain-`Float64` pass and the `BigFloat`
extended-precision ladder, mirroring `_compute_alpha_double64` in
`AlphaHomoclinic.jl`: re-runs the homogeneous-solution ODE, boundary
series, and quadrature in `Double64`. `trustworthy` is `false` when either
`quadgk`'s own relative error estimate exceeds `10^-rel_err_digits_trigger`
or `|val|` is smaller than `Double64` could plausibly certify.
"""
function _compute_alpha_critical_plunge_double64(l, m, rs, ω, invW;
    ode_maxiters::Integer=10^7, rel_err_digits_trigger::Real=11.0, double64_precision::Real=31.9)
    rsD, ωD = Double64(rs), Double64(ω)
    series_tol = DOUBLE64_SERIES_TOL   # see AlphaHomoclinic.jl for why not 1e-35
    ode_tol = Double64(10)^(-25)
    quad_tol = Double64(10)^(-15)

    ψ, dψ, _ = _homogeneous_solution_critical_plunge(l, m, ωD, rsD;
        horizon_tol=series_tol, ode_reltol=ode_tol, ode_abstol=ode_tol, ode_maxiters=ode_maxiters)

    val, rel_err = _integrate_critical_plunge(l, m, rsD, ψ, dψ, ωD, invW; atol=zero(quad_tol), rtol=quad_tol)
    val = ComplexF64(val)

    err_untrustworthy = isfinite(rel_err) && rel_err > 0 && -log10(rel_err) < rel_err_digits_trigger
    magnitude_untrustworthy = isfinite(val) && val != 0 && abs(log10(abs(val))) > double64_precision - 10
    trustworthy = isfinite(val) && !err_untrustworthy && !magnitude_untrustworthy

    return val, trustworthy
end

"""
    _compute_alpha_critical_plunge_extended(l, m, rs, ω, invW; start_precision=30,
                                             max_precision=60, precision_step=10, ode_maxiters=10^7)

`BigFloat` extended-precision retry ladder for the critical-plunge
pipeline, mirroring `_compute_alpha_extended` in `AlphaHomoclinic.jl`. A
rung is accepted once finite and plausible given the working precision
(`|log10|val|| <= precision ÷ 2`, the same criterion as the homoclinic
ladder, for the same reason: `_precision_schedule`'s `quad_tol` is what
the quadrature can actually resolve at that rung).
"""
function _compute_alpha_critical_plunge_extended(l, m, rs, ω, invW;
    start_precision::Integer=30, max_precision::Integer=60, precision_step::Integer=10,
    ode_maxiters::Integer=10^7, verbose::Bool=false)
    precision = start_precision
    val = zero(ComplexF64)

    while true
        t0 = time()
        bits = ceil(Int, (precision + 25) * log2(10))
        val = setprecision(BigFloat, bits) do
            rsT, ωT = BigFloat(rs), BigFloat(ω)
            series_tol, ode_tol, quad_tol = _precision_schedule(precision)

            ψ, dψ, _ = _homogeneous_solution_critical_plunge(l, m, ωT, rsT;
                horizon_tol=series_tol, ode_reltol=ode_tol, ode_abstol=ode_tol, ode_maxiters=ode_maxiters)

            v, _ = _integrate_critical_plunge(l, m, rsT, ψ, dψ, ωT, invW; atol=zero(quad_tol), rtol=quad_tol)
            return ComplexF64(v)
        end

        plausible = isfinite(val) && (val == 0 || abs(log10(abs(val))) <= precision ÷ 2)
        if verbose
            println("[precision=$precision] val=$val  plausible=$plausible  ($(round(time() - t0, digits=1))s)")
            flush(stdout)
        end
        (plausible || precision >= max_precision) && break
        precision += precision_step
    end

    isfinite(val) || error("compute_alpha_in_critical_plunge extended-precision retry produced a non-finite value for (l,m,rs,ω)=($l,$m,$rs,$ω) even at precision=$precision")
    return val
end

"""
    compute_alpha_in_critical_plunge(l, m, rs, ω, invW, order_of_magnitude=0.0; ω_threshold=Inf, kwargs...)

α^in(ω) for one (l, m) mode of the critical-plunge orbit at frequency `ω`.
Mirrors `compute_alpha_in`/`_compute_alpha` in `AlphaHomoclinic.jl`
(`Float64` fast path, escalating to `Double64` then `BigFloat` when
untrustworthy -- see this file's module docstring for how the
trustworthiness diagnostic differs from the homoclinic pipeline's). There
is no `compute_alpha_up_critical_plunge`: the "up" homogeneous solution is
not implemented for this orbit (see `Trajectories/OrbitTypes.jl`).
"""
function compute_alpha_in_critical_plunge(l, m, rs, ω, invW, order_of_magnitude::Real=0.0;
    ω_threshold::Real=Inf, rtol::Real=1e-10, atol::Real=0,
    extended_precision_retry::Bool=true, rel_err_digits_trigger::Real=3.0,
    float64_precision::Real=15.95, double64_rel_err_digits_trigger::Real=11.0,
    tier_agreement_rtol::Real=1e-6,
    start_precision::Integer=30, max_precision::Integer=60, precision_step::Integer=10,
    ode_maxiters::Integer=10^7, verbose::Bool=false)
    ω == 0 && return zero(ComplexF64)
    abs(ω) > ω_threshold && return zero(ComplexF64)

    rs64, ω64 = Float64(rs), Float64(ω)
    ψ, dψ, _ = _homogeneous_solution_critical_plunge(l, m, ω64, rs64)

    val, rel_err = _integrate_critical_plunge(l, m, rs64, ψ, dψ, ω64, invW; atol=atol, rtol=rtol)
    isfinite(val) || error("compute_alpha_in_critical_plunge produced a non-finite value for (l,m,rs,ω)=($l,$m,$rs,$ω): $val")

    # Near the ISCO limit, `quadgk`'s own error estimate for the Float64
    # pass cannot be trusted at face value regardless of what number it
    # reports: `_integrate_critical_plunge_split`'s near-`rs` piece (always
    # used here, see `_integrate_critical_plunge`) does not measure that
    # piece's own error, only approximates it as `rtol*|near|` -- a
    # plausible-looking but fabricated number, not a real convergence
    # check. Confirmed to matter in practice, not just in principle: at
    # `l=2, m=2, rs=6, ω=1.886`, this self-diagnostic reported
    # `err_untrustworthy=false` while the Float64 value was wrong by two
    # orders of magnitude (`5.09e-5` returned vs. `5.24e-3` true, from
    # `Double64`/`BigFloat` agreeing to ~12 digits) -- so `rs` alone, not
    # the reported error, is what should decide whether to escalate here.
    err_untrustworthy = rs64 >= _ISCO_NEAR_THRESHOLD ||
                        (isfinite(rel_err) && rel_err > 0 && -log10(rel_err) < rel_err_digits_trigger)
    magnitude_untrustworthy = val != 0 && abs(log10(abs(val))) > float64_precision - 10

    if verbose
        println("[Float64] val=$val  err_untrustworthy=$err_untrustworthy  magnitude_untrustworthy=$magnitude_untrustworthy")
        flush(stdout)
    end

    if extended_precision_retry && (err_untrustworthy || magnitude_untrustworthy)
        val_dd, dd_trustworthy = _compute_alpha_critical_plunge_double64(l, m, rs, ω, invW;
            ode_maxiters=ode_maxiters, rel_err_digits_trigger=double64_rel_err_digits_trigger)

        # Cross-tier agreement check, mirroring `_compute_alpha`'s fix in
        # `AlphaHomoclinic.jl` (see there for the general rationale): a
        # tier's own self-assessment can be structurally blind to its own
        # error, so ordinarily `Double64` is only accepted once it also
        # agrees with the Float64 pass, not merely once it certifies
        # itself.
        #
        # *Not* applied near the ISCO limit, though -- there, Float64 is
        # the tier already confirmed unreliable (the check above escalates
        # past it regardless of what it reports), so demanding `Double64`
        # match it would demand agreement with a value that has no reason
        # to be right in the first place. Confirmed this is not merely a
        # missing-digits mismatch: at `l=2, m=2, rs=6, ω=1.886`, `Double64`
        # (`5.24e-3`, agreeing with a forced `BigFloat` re-evaluation to
        # ~12 digits) and Float64 (`5.09e-5`) differ by two orders of
        # magnitude, not a handful of trailing digits -- comparing them
        # would reject a correct `Double64` result and force an
        # unnecessary `BigFloat` escalation on every single ISCO-adjacent
        # point. `Double64`'s own `rel_err_digits_trigger` check (`11`
        # digits, already the stricter of the two thresholds in this file)
        # is what actually has to catch a wrong `Double64` value there.
        near_isco = rs64 >= _ISCO_NEAR_THRESHOLD
        dd_agrees = near_isco || (isfinite(val_dd) && isfinite(val) &&
                                   (val_dd == val || abs(val_dd - val) <= tier_agreement_rtol * max(abs(val_dd), abs(val))))
        if verbose
            reldiff = (val == 0 && val_dd == 0) ? 0.0 : abs(val_dd - val) / max(abs(val_dd), abs(val))
            agree_note = near_isco ? "skipped (near ISCO)" : string(dd_agrees, " (rel. diff ", round(reldiff; sigdigits=3), ")")
            println("[Double64] val=$val_dd  self-trustworthy=$dd_trustworthy  agrees_with_Float64=$agree_note")
            flush(stdout)
        end
        if dd_trustworthy && dd_agrees
            val = val_dd
        else
            val = _compute_alpha_critical_plunge_extended(l, m, rs, ω, invW;
                start_precision=start_precision, max_precision=max_precision,
                precision_step=precision_step, ode_maxiters=ode_maxiters, verbose=verbose)
        end
    end

    return abs(val) > order_of_magnitude ? val : zero(ComplexF64)
end
