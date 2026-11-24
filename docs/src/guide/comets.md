# Comets and active Centaurs

A comet or an active Centaur is a small nucleus inside a coma of dust and gas. The coma dims the
star when the star passes behind it, before and after the drop of the nucleus, and also when the
nucleus is missed. The keyword `coma` of [`LimbProblem`](@ref) and [`fit_limb`](@ref) adds a
dust coma to a joint fit of light curves. The nucleus can be any [`LimbModel`](@ref).

## The model

**Extinction by dust.** The star seen through the coma keeps the fraction

```
T = exp(−τ(x, y))
```

of its light, where τ is the optical depth of the dust along the line of sight at the offset
(x east, y north) from the nucleus in the fundamental plane. [`PowerLawComa`](@ref) gives

```
τ(ρ, θ) = τ₀ (ρ₀ / √(ρ² + ρ_c²))^k (1 + a cos(θ − θ_a)),   ρ ≤ ρ_max,
```

with ρ the projected distance from the nucleus, θ the position angle of the point (north
through east) and ρ_c a core radius. A steady, isotropic outflow at constant speed has density
n ∝ r⁻² and column density N(ρ) = Q/(4vρ), so k = 1. In the acceleration zone near the nucleus
the dust is still speeding up, so k < 1 there. The asymmetry a points towards θ_a, usually the
Sun ([`sun_position_angle`](@ref)). For a spherical coma of any density profile,
[`column_density`](@ref) computes the line-of-sight integral.

**Afρ.** For k < 2 the filling factor of the dust in an aperture of radius ρ is
f = 2 τ_geo(ρ)/(2 − k), so

```
τ(ρ) = Q_ext (2 − k) Afρ / (2 A ρ),
```

with A ≈ 4 p Φ(α) and Q_ext ≈ 2 for grains much larger than the wavelength ([`afrho_to_tau`](@ref),
[`tau_to_afrho`](@ref)). Afρ = 1000 cm gives τ = 0.006 at 10 km. A quiescent coma is therefore
hard to detect against the noise of a light curve. Measured dimmings come from jets, dust
clouds and outbursts: τ ≈ 0.18 within 23 km of the nucleus of 29P (Pereira et al. 2024), and
τ = 0.40 at 3500 km on the sunward side of comet Levy (1990).

**What the model neglects.**

* *Refraction by the gas.* A column of 10¹⁷ molecules cm⁻² bends the light by about 10⁻¹³ rad,
  which moves it by micrometres in the shadow.
* *Diffraction by the coma.* T is applied geometrically. This is exact where τ varies slowly on
  the Fresnel scale (0.4–0.5 km at 5 au), but not for narrow jets close to the nucleus.
* *The stellar disc.* T is taken at the centre of the star.
* *Scattered light of the coma.* Its surface brightness also falls as 1/ρ. Local sky
  subtraction removes most of it.

## Fitting

```julia
coma = PowerLawComa(; tau=0.01, rho0=100.0, core=1.0, fit=(:tau, :k, :asym))
r = fit_limb(ev; photometry=true, coma=coma, init=init)    # init: the nucleus from a timing fit
r[:coma_tau], r[:coma_k], r[:coma_asym], r[:coma_pa], r[:coma_afrho]
```

The model flux of each light curve is the model of the body (opaque outline, rings, atmosphere)
times the transmission of the coma along the observer's track. Each factor is averaged over the
exposure separately. The coma is centred on the body. Fit parameters:

| Parameter | Meaning |
|---|---|
| `coma_tau` | τ at the reference distance `rho0` [km] of the coma |
| `coma_k` | the exponent k |
| `coma_asym_e`, `coma_asym_n` | the asymmetry as its east and north components, a sin θ_a and a cos θ_a |

Only the parameters listed in `fit` are free; the others keep the values given in
[`PowerLawComa`](@ref). The derived quantities are `coma_asym` (a), `coma_pa` (θ_a) and
`coma_afrho` (Afρ [cm] in an aperture of radius `rho0`). The components stay well defined when
the asymmetry vanishes. An amplitude and an angle would not: the fit would stall at a = 0.

**Practical points.**

* The unocculted level of every light curve is profiled. Only the *variation* of τ along a
  track counts, and a constant optical depth is absorbed by that level.
* τ₀ and k are strongly correlated (−0.9 in the [synthetic example](../generated/sim_comet.md)).
  Afρ is better determined than either. Fixing k = 1 assumes a steady outflow.
* Without timed contacts, the starting values of the nucleus come from the drops below half the
  baseline (`detect_occultations(lc; method=:threshold)`). The broad dimming by the coma would
  mislead the box search. Joint fits of a small nucleus can stop in local minima of its edges,
  so start them from a fit of the timings, as in the example.
* If all chords miss the nucleus, its size is bounded only by the negative chords. The centre
  is then poorly constrained by the coma alone: use a prior from the ephemeris uncertainty.

To simulate an occultation by a comet, multiply a light curve of the nucleus by
[`coma_transmission`](@ref)`(event, observer, coma, t; center, exptime)`.

## Example and real cases

* [A comet nucleus with a dust coma](../generated/sim_comet.md): a synthetic 29P-like event.
* Planned: 29P/Schwassmann–Wachmann 1, three events in December 2022 and January 2023
  ([Pereira et al. 2024](https://doi.org/10.48550/arXiv.2411.16358)).
