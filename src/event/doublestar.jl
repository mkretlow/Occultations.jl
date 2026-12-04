# ---------------------------------------------------------------------------
# Predictions for double stars: the companion's own shadow path and the
# two-step light curve of an observer
# ---------------------------------------------------------------------------

"""
    companion_star(star; sep, pa, mag=Dict(), name=star.name * " B") -> Star

The companion of a double star: `sep` [mas] from `star` in position angle `pa` [deg, from north
through east], with the same proper motion, parallax and catalogue epoch (a bound pair whose
orbital motion is neglected), so the separation and position angle hold at any epoch. The
catalogue position of an unresolved pair is its photocentre: to place the primary exactly, shift
it first (e.g. `companion_star(star; sep=-q/(1+q) * sep, pa)` for a flux ratio `q`).

Use it for predictions: its [`Event`](@ref) ([`companion_event`](@ref)) gives the companion's
shadow path (maps: `geomap(occ_map(ev); overlays=[occ_map(companion_event(ev; sep, pa))],
overlay_labels=["companion"])`), and [`predict_lightcurve`](@ref) the two-step light curve of an
observer.
"""
function companion_star(s::Star; sep::Real, pa::Real, mag=Dict{String,Float64}(), name=nothing)
    ra, dec = offset_radec(s.ra, s.dec, sep * sind(pa), sep * cosd(pa))
    return Star(ra, dec; name=something(name, isempty(s.name) ? "B" : s.name * " B"), source_id=s.source_id,
                pmra=s.pmra, pmdec=s.pmdec, parallax=s.parallax, rv=s.rv, epoch=s.epoch,
                ra_err=s.ra_err, dec_err=s.dec_err, pmra_err=s.pmra_err, pmdec_err=s.pmdec_err,
                parallax_err=s.parallax_err, corr=s.corr, mag=mag, diameter=NaN)
end

"""
    companion_event(event; sep, pa, window=600) -> Event

The occultation of the companion ([`companion_star`](@ref)) of `event.star` by the same body: its
own closest approach (searched within `event.tref ± window` s) and the chords of `event`.
"""
function companion_event(ev::Event; sep::Real, pa::Real, window::Real=600.0)
    s2 = companion_star(ev.star; sep=sep, pa=pa)
    return Event(s2, ev.body, ev.tref; chords=copy(ev.chords), window=window, name=ev.name * " (companion)")
end

"""
    predict_lightcurve(event, observer, times; outline=nothing, center=(0, 0), companion=nothing,
                       flux_ratio=1, photocentre=false, exptime=0, λ=0.7, Δλ=0.3, body_flux=0) -> NamedTuple

Predicted normalised light curve of `observer` at `times` [s from `event.tref`]: the occultation by
`outline` (default: a circle of the body's radius) centred at `center` = (f, g) [km] from the
ephemeris position (an ephemeris offset; e.g. from a fit) with diffraction, the
projected stellar disc, passband `λ ± Δλ/2` [µm] and exposure `exptime` [s]. With
`companion = (sep, pa)` [mas, deg] the star is double: both stars are occulted along their own
tracks and the flux is `(I_A + q I_B)/(1 + q)` with `q = flux_ratio` (companion/primary), a
two-step event (or a single shallow drop where only one star is occulted). The primary is at the
catalogue position of `event.star`; with `photocentre = true` that position is taken as the
photocentre of the unresolved pair, and the primary is placed `q/(1 + q) · sep` from it, opposite to
the companion (and the companion `sep/(1 + q)` from it). `body_flux` is the
flux of the body in units of the total stellar flux (it fills in the bottom of the drops).

Returns `(lightcurve, contacts_A, contacts_B, depth_A, depth_B)`: the [`LightCurve`](@ref), the
immersion/emersion Epochs of each star ([`predicted_contacts`](@ref); `contacts_B` empty without a
companion) and the drop depth each star alone produces.
"""
function predict_lightcurve(ev::Event, obs::AbstractObserver, times::AbstractVector{<:Real}; outline=nothing,
                            center=(0.0, 0.0), companion=nothing, flux_ratio::Real=1.0, photocentre::Bool=false, exptime::Real=0.0, λ::Real=0.7, Δλ::Real=0.3,
                            body_flux::Real=0.0, window::Real=600.0)
    O = something(outline, ellipse_outline(; equatorial_radius=_radius(ev.body)))
    dist = ev.ca.dist_km
    function star_curve(e::Event)
        cts = predicted_contacts(e, obs, O; center=center, window=window)
        isempty(cts) && return ones(length(times)), cts
        v = shadow_velocity(e.star, e.body, e.tref; observer=obs)
        sd = isfinite(e.star.diameter) ? apparent_diameter(e.star, dist) : 0.0
        drops = [(a - ev.tref, b - ev.tref) for (a, b) in cts]
        return occultation_flux(collect(Float64, times), drops; vel=v, dist=dist, star_diam=sd, λ=λ, Δλ=Δλ,
                                exptime=exptime), cts
    end
    if companion === nothing
        IA, cA = star_curve(ev)
        IB, cB, q = ones(length(times)), Tuple{Epoch,Epoch}[], 0.0
    else
        sep, pa = companion
        q = Float64(flux_ratio)
        evA = photocentre ? companion_event(ev; sep=-q / (1 + q) * sep, pa=pa, window=window) : ev
        IA, cA = star_curve(evA)
        IB, cB = star_curve(companion_event(ev; sep=photocentre ? sep / (1 + q) : sep, pa=pa, window=window))
    end
    f = (IA .+ q .* IB) ./ (1 + q)
    f = (f .+ body_flux) ./ (1 + body_flux)
    # a dense, noiseless model: built directly (no check of the exposure against the sampling)
    lc = LightCurve(obs isa Observer ? obs.name : "prediction", ev.tref, collect(Float64, times), f,
                    zeros(length(times)), Optics(λ, Δλ, exptime))
    return (lightcurve=lc, contacts_A=cA, contacts_B=cB, depth_A=1 / (1 + q) / (1 + body_flux),
            depth_B=q / (1 + q) / (1 + body_flux))
end
