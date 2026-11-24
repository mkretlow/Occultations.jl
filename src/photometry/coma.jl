# ---------------------------------------------------------------------------
# Dust comae of comets and active centaurs: extinction of the starlight
#
# The star seen through the coma is dimmed by exp(−τ), τ being the optical depth of the dust
# along the line of sight at the offset (x, y) [km] from the nucleus in the fundamental plane
# (x towards East, y towards North). Refraction by the gas is negligible (a column of 10¹⁷ cm⁻²
# bends the light by ~10⁻¹³ rad), so the coma is a transparent screen of smoothly varying
# opacity in front of the nucleus.
# ---------------------------------------------------------------------------

"""
    ComaModel

A model of the optical depth of a dust coma in the fundamental plane: [`PowerLawComa`](@ref).
Used with `coma=` in [`LimbProblem`](@ref) / [`fit_limb`](@ref); evaluated with
[`optical_depth`](@ref), [`transmission`](@ref) and [`coma_transmission`](@ref).
"""
abstract type ComaModel end

"""
    PowerLawComa(; tau=0.01, rho0=100.0, k=1.0, core=0.0, asym=0.0, pa=0.0, rmax=Inf,
                 A=0.16, Qext=2.0, afrho=nothing, fit=(:tau,))

Optical depth of a dust coma as a power law of the projected distance ρ [km] from the nucleus,
with an optional cosine asymmetry,

    τ(ρ, θ) = tau · (rho0 / √(ρ² + core²))^k · (1 + asym · cos(θ − pa)),   ρ ≤ rmax,

θ being the position angle of the point seen from the nucleus (north through east) and `pa` the
direction of the largest optical depth, e.g. the sunward direction ([`sun_position_angle`](@ref)).
`k = 1` is a steady, isotropic outflow at constant speed (density ∝ r⁻², column density
Q/(4vρ)); `k < 1` describes the acceleration zone near the nucleus. The `core` radius [km] keeps τ
finite at the nucleus. `asym` lies in [0, 1].

`A` (the albedo–phase product of Afρ, ≈ 4 p Φ(α)) and `Qext` (extinction efficiency, ≈ 2 for grains
much larger than the wavelength whose diffracted light leaves the photometric aperture) link the
optical depth to Afρ: give `afrho` [cm] instead of `tau` to set τ at `rho0` from it
([`afrho_to_tau`](@ref)).

`fit` lists the parameters that are free in a limb fit: `:tau` (fit parameter `coma_tau`), `:k`
(`coma_k`) and `:asym` (the asymmetry as its east and north components `coma_asym_e = asym·sin(pa)`,
`coma_asym_n = asym·cos(pa)`, which stay well defined when the asymmetry vanishes; derived
`coma_asym` and `coma_pa`); the others are fixed at the given values.
"""
struct PowerLawComa <: ComaModel
    tau::Float64
    rho0::Float64
    k::Float64
    core::Float64
    asym::Float64
    pa::Float64
    rmax::Float64
    A::Float64
    Qext::Float64
    fit::Vector{Symbol}
end

function PowerLawComa(; tau::Real=0.01, rho0::Real=100.0, k::Real=1.0, core::Real=0.0, asym::Real=0.0, pa::Real=0.0,
                      rmax::Real=Inf, A::Real=0.16, Qext::Real=2.0, afrho=nothing, fit=(:tau,))
    rho0 > 0 || throw(ArgumentError("rho0 must be positive"))
    core >= 0 || throw(ArgumentError("core must be ≥ 0"))
    0 <= asym <= 1 || throw(ArgumentError("asym must lie in [0, 1]"))
    fs = Symbol.(collect(fit))
    all(in((:tau, :k, :asym)), fs) || throw(ArgumentError("fit: parameters are :tau, :k, :asym"))
    if afrho !== nothing
        k == 1 || throw(ArgumentError("afrho sets the optical depth of a k = 1 coma"))
        tau = afrho_to_tau(afrho; rho=rho0, A=A, Qext=Qext)
    end
    tau >= 0 || throw(ArgumentError("tau must be ≥ 0"))
    return PowerLawComa(tau, rho0, k, core, asym, pa, rmax, A, Qext, fs)
end

Base.show(io::IO, c::PowerLawComa) =
    @printf(io, "PowerLawComa(τ = %.4g at %g km, k = %g, core %g km, asym %g at PA %g°)", c.tau, c.rho0, c.k, c.core,
            c.asym, c.pa)

# optical depth for explicit parameter values (generic in their number type, for derivatives); the
# asymmetry as its east and north components: 1 + asym cos(θ − pa) = 1 + (ae x + an y)/ρ
@inline function _coma_tau(c::PowerLawComa, tau, k, ae, an, x, y)
    ρ = hypot(x, y)
    ρ > c.rmax && return zero(tau * k * ae * an)
    τ = tau * (c.rho0 / sqrt(ρ^2 + c.core^2))^k
    (iszero(ae) && iszero(an) || ρ == 0) && return τ
    return τ * max(1 + (ae * x + an * y) / ρ, zero(τ))
end
_asym_en(c::PowerLawComa) = (c.asym * sind(c.pa), c.asym * cosd(c.pa))

"""
    optical_depth(coma, x, y) -> τ

Optical depth of the coma along the line of sight at the offset (`x` east, `y` north) [km] from
the nucleus in the fundamental plane.
"""
optical_depth(c::PowerLawComa, x::Real, y::Real) = _coma_tau(c, c.tau, c.k, _asym_en(c)..., x, y)

"""
    transmission(coma, x, y) -> exp(−τ)

Fraction of the starlight transmitted through the coma at (`x`, `y`) [km] (see [`optical_depth`](@ref)).
"""
transmission(c::ComaModel, x::Real, y::Real) = exp(-optical_depth(c, x, y))

"""
    afrho_to_tau(afrho; rho, A=0.16, Qext=2.0, k=1.0) -> τ

Line-of-sight extinction optical depth at the projected distance `rho` [km] of a power-law coma
τ ∝ ρ^(−k) (k < 2) whose Afρ [cm], measured in an aperture of radius `rho`, is `afrho`:
the filling factor of the dust within the aperture is f = 2 τ_geo(ρ)/(2 − k), so

    τ(ρ) = Qext · (2 − k) · Afρ / (2 A ρ)

(for k = 1: τ = Qext Afρ /(2Aρ); Afρ = 1000 cm at 10 km gives τ = 0.006 with the defaults).
`A` is the albedo–phase product of Afρ (≈ 4 p Φ(α)), `Qext` the extinction efficiency.
"""
function afrho_to_tau(afrho::Real; rho::Real, A::Real=0.16, Qext::Real=2.0, k::Real=1.0)
    k < 2 || throw(ArgumentError("Afρ is finite only for k < 2"))
    return Qext * (2 - k) * (afrho * 1e-5) / (2 * A * rho)
end

"""
    tau_to_afrho(tau; rho, A=0.16, Qext=2.0, k=1.0) -> Afρ [cm]

Inverse of [`afrho_to_tau`](@ref): Afρ in an aperture of radius `rho` [km] of a power-law coma with
optical depth `tau` at `rho`.
"""
tau_to_afrho(tau::Real; rho::Real, A::Real=0.16, Qext::Real=2.0, k::Real=1.0) =
    k < 2 ? 2 * A * rho * tau / (Qext * (2 - k)) * 1e5 : oftype(float(tau), NaN)

# Gauss–Legendre nodes and weights on [−1, 1], 8 points
const _GL8_X = (-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363)
const _GL8_W = (0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763)

"""
    column_density(n, rho; rmax=Inf, panels=200) -> N

Column density through a spherically symmetric coma with number density `n(r)` (any units, `r`
[km]) along the line of sight at the projected distance `rho` [km] from the nucleus, out to
the radius `rmax`: N = 2 ∫ n(√(ρ² + z²)) dz, in units of `n` × km. Composite Gauss–Legendre
quadrature in θ = atan(z/ρ), which makes the integrand constant for n ∝ r⁻²; `n` must fall off
at least as r⁻² when `rmax = Inf`. With the optical-depth cross-section `σ` [km²] per particle,
τ = σ N.

For n = Q/(4π v r²) (steady outflow, production rate Q, speed v) N = Q/(4 v ρ); with a decay
e^(−r/L) N = Q/(2π v ρ) Ki₁(ρ/L), Ki₁ being the Bickley function.
"""
function column_density(n, rho::Real; rmax::Real=Inf, panels::Integer=200)
    rho > 0 || throw(ArgumentError("rho must be positive"))
    rmax > rho || return 0.0
    θmax = isinf(rmax) ? π / 2 : acos(rho / rmax)
    h = θmax / panels
    acc = 0.0
    for i in 0:panels-1, j in 1:8
        θ = (i + (1 + _GL8_X[j]) / 2) * h
        c = cos(θ)
        acc += _GL8_W[j] * n(rho / c) * rho / c^2
    end
    return 2 * acc * h / 2
end

"""
    sun_position_angle(body, t) -> (pa, phase)

Position angle [deg, north through east] of the direction towards the Sun as seen at the body in
the sky of the geocentre, and the solar phase angle [deg], at epoch `t` (from the body's
ephemeris). The sunward direction of a coma asymmetry ([`PowerLawComa`](@ref)); the dust tail
points roughly the opposite way.
"""
function sun_position_angle(body, t)
    t = _epoch(t)
    B = geocentric_vector(_ephem(body), t)                     # Earth → body [km]
    S = -(earth_heliocentric(t) .* AU_KM .+ B)                 # body → Sun [km]
    u = B ./ norm(B)
    e, n = sky_basis(u)
    pa = mod(atan(dot(S, e), dot(S, n)) * RAD2DEG, 360.0)
    phase = acos(clamp(dot(-u, S ./ norm(S)), -1, 1)) * RAD2DEG
    return pa, phase
end
sun_position_angle(ev::Event) = sun_position_angle(ev.body, ev.tref)

# number of sub-samples of an exposure of length L [km in the shadow] for the coma transmission,
# resolving the scale s [km]: fixed per light curve, so that the model is continuous in the parameters
_coma_nsub(L, s) = L > 0 ? clamp(ceil(Int, 2L / max(s, 1e-3)), 1, 64) : 1

# exposure-averaged transmission at the light-curve times `t` [s, relative to the track epoch]
# along the track `tr`, for the coma centred at (cf, cg) and the parameter values (tau, k, ae, an)
function _coma_mean(c::ComaModel, tr, t, texp, ns, cf, cg, tau, k, ae, an)
    map(t) do τ0
        acc = zero(promote_type(typeof(tau), typeof(k), typeof(ae), typeof(an), typeof(cf), typeof(cg)))
        for j in 1:ns
            τ = τ0 + (ns == 1 ? 0.0 : texp * ((j - 0.5) / ns - 0.5))
            f, g = tr(τ)
            acc += exp(-_coma_tau(c, tau, k, ae, an, f - cf, g - cg))
        end
        acc / ns
    end
end

"""
    coma_transmission(event, observer, coma, t; center=(0, 0), exptime=0, scale=nothing) -> Vector

Transmission of the starlight through the `coma` seen by `observer` at the times `t` [s relative
to `event.tref`], averaged over exposures of `exptime` [s]; `center` is the offset of the nucleus
(f, g) [km] from the ephemeris. The exposure is sub-sampled finely enough to resolve `scale` [km]
(default: the larger of the coma's core radius and a quarter of the body radius, or a tenth of the
coma's reference distance if the body has no radius).
Multiply a simulated light curve of the nucleus by it to simulate an occultation by a comet.
"""
function coma_transmission(ev::Event, obs::AbstractObserver, c::PowerLawComa, t::AbstractVector{<:Real};
                           center=(0.0, 0.0), exptime::Real=0.0, scale=nothing)
    tr = Track(ev.star, ev.body, obs, ev.tref, minimum(t) - exptime - 60, maximum(t) + exptime + 60)
    sp = hypot(velocity(tr, t[(end + 1) ÷ 2])...)
    s = scale === nothing ? _coma_scale(c, ev.body.radius) : Float64(scale)
    ns = _coma_nsub(sp * exptime, s)
    return _coma_mean(c, tr, t, exptime, ns, center[1], center[2], c.tau, c.k, _asym_en(c)...)
end

_coma_scale(c::PowerLawComa, R) = max(c.core, isfinite(R) ? R / 4 : c.rho0 / 10, 0.05)
