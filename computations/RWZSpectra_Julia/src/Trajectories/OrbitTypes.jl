"""
Marker types identifying which eccentric-orbit family a given α(ω)
computation is for. Used downstream (`Pipeline/`, CLI scripts) to select
the matching `Sources`/`AlphaXxx` module without duplicating the
orchestration logic -- the two orbit families share the same pipeline
shape, differing only in their trajectory and source terms, not the
surrounding driver.
"""

abstract type AbstractOrbit end

"""
    HomoclinicOrbit

The homoclinic orbit: the secondary oscillates between the double root
`rs` (periapsis, unstable circular orbit radius) and the single root `ra`
(apoapsis), with two branches `sr = ±1` (outgoing/ingoing).
"""
struct HomoclinicOrbit <: AbstractOrbit end

"""
    CriticalPlungeOrbit

The critical (marginally bound, ISCO-adjacent) plunge orbit: `sr = +1`
throughout, no outgoing branch. Only the "in" homogeneous solution is
currently supported for this orbit; the "up" case is not yet implemented.
"""
struct CriticalPlungeOrbit <: AbstractOrbit end
