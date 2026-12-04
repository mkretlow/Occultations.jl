# Stellar occultation by Triton on 2022 October 6
#
# The event of B. Sicardy et al. (2024), "Constraints on the evolution of the Triton atmosphere
# from occultations: 1989–2022", A&A 682, L24 (doi:10.1051/0004-6361/202348756): the star, Triton's
# parameters and the result (Table 1), the stations (Table A.1, Appendix A). Their fit used four
# light curves: CHEOPS (not used here), the 2.0 m Himalayan Chandra Telescope (HCT, J band) and the
# 0.7 m GROWTH-India Telescope (egress only) at the Indian Astronomical Observatory, Hanle (Mt.
# Saraswati), and the 0.7 m telescope of Yanqi Lake Observatory (UCAS, China).
# Y. Yuan et al. (2024), A&A 684, L13 (doi:10.1051/0004-6361/202348460) analysed 23 other light
# curves of the same event (stations in China): their pressure is a second comparison value.
#
# The light curves in triton_20221006/ were reduced for this example from the raw images submitted
# to the Lucky Star Occultation Portal: aperture photometry with Lightcurves.jl; see
# triton_20221006/README.md for the observers, the reduction and the
# timing of each station. Times are UTC at mid-exposure.
#
# Ephemeris: JPL Horizons (Triton, 801), stored in triton_horizons_20221006.txt.
# Star: Gaia DR3 (catalogue epoch 2016.0); its apparent diameter from the stellar radius in
# Yuan et al. (2024), Table 1 (0.3362 km at Triton's distance).
#
# `TRITON22_STATIONS` lists the three light curves; `TRITON22_PAPER` holds the published results.

using Occultations

const TRITON22_DIR = joinpath(@__DIR__, "triton_20221006")
const TRITON22_CA = "2022-10-06T14:39:46"      # geocentric closest approach (Sicardy et al. 2024, Table 1)

"Published results of Sicardy et al. (2024, Table 1) and Yuan et al. (2024, Table 1)."
const TRITON22_PAPER = (
    p1400=(1.211, 0.039),          # µbar, pressure at r = 1400 km (Sicardy), 4 light curves, χ²/dof = 0.84
    p_surf=(14.54, 0.47),          # µbar, surface pressure (p_surf/p1400 = 12.01)
    ca_km=(4067.0, 3.0),           # km, geocentric closest approach of the shadow centre
    ca_time="2022-10-06T14:39:46.26", ca_time_err=0.04,
    half_light=(1442.0, 1420.0),   # km, half-light layer in Triton's atmosphere and in the shadow plane
    n_points=2398, n_params=7,     # data points and free parameters of their fit
    yuan_p1400=(1.173, 0.018, 0.011),   # µbar, +σ, −σ (Yuan et al. 2024, 23 light curves)
    yuan_ca_km=(4068.98, 0.64), yuan_ca_time="2022-10-06T14:39:46.223",
    radius=1353.0, GM=1428.0,      # km, km³/s²
    distance=4.33409e9,            # km
    pole_pa=298.2,                 # deg, position angle of Triton's north pole
    star_radius_km=0.3362,         # stellar radius projected at Triton (Yuan et al. 2024)
)

# station, longitude, latitude, altitude [m] (Sicardy et al. 2024, Table A.1), file, telescope/
# instrument/filter, exposure [s], cycle [s], λ [µm], Δλ [µm]
const TRITON22_STATIONS = [
    ("Yanqi Lake", "116 40 14.0", "40 24 29.3",   96.0, "yanqi",  "0.7 m, Andor iKon-L, Rc", 1.0,      1.698,    0.65, 0.15),
    ("HCT",        "78 57 49.8",  "32 46 46.4", 4520.0, "hct",    "2.0 m, TIRSPEC, J",       0.210367, 0.210367, 1.25, 0.16),
    ("GROWTH",     "78 57 52.6",  "32 46 45.2", 4517.0, "growth", "0.7 m, Andor iKon-XL, R", 3.0,      4.0771,   0.65, 0.15),
]

"Gaia DR3 2639239368824994944 (catalogue values), apparent diameter 2 × 0.3362 km at Triton (0.032 mas)."
triton22_star() = Star(354.2185434916782, -3.8360111950014284; name="Gaia DR3 2639239368824994944",
                       source_id="2639239368824994944", epoch=2016.0, pmra=2.2792, pmdec=-22.9231, parallax=2.2717,
                       ra_err=0.1158, dec_err=0.0961, pmra_err=0.1449, pmdec_err=0.1092,
                       mag=Dict("G" => 11.548, "BP" => 11.850, "RP" => 11.084),
                       diameter=2 * TRITON22_PAPER.star_radius_km / TRITON22_PAPER.distance * 206264806.247)

"Ephemeris of Triton from the stored Horizons table."
function triton22_ephemeris()
    rows = [split(l) for l in eachline(joinpath(@__DIR__, "triton_horizons_20221006.txt")) if !startswith(l, "#")]
    return EphemTable([r[1] for r in rows], parse.(Float64, getindex.(rows, 2)), parse.(Float64, getindex.(rows, 3)),
                      parse.(Float64, getindex.(rows, 4)); name="Triton")
end

"Triton as a `Body`: radius 1353 km, GM = 1428 km³/s²."
triton22_body(eph=triton22_ephemeris()) =
    Body("Triton", eph; radius=TRITON22_PAPER.radius,
         density=TRITON22_PAPER.GM * 1e9 / (6.6743e-11 * 4π / 3 * (TRITON22_PAPER.radius * 1e3)^3))

triton22_station(name) = TRITON22_STATIONS[findfirst(s -> s[1] == name, TRITON22_STATIONS)]
triton22_observer(name) = (s = triton22_station(name); Observer(s[1], s[2], s[3], s[4]))

"""
    triton22_lightcurve(name; t1, t2) -> LightCurve

The reduced light curve of a station (flux of star + Triton normalised to 1 outside the event),
optionally restricted to the epochs `t1` … `t2`.
"""
function triton22_lightcurve(name; t1=nothing, t2=nothing)
    s = triton22_station(name)
    rows = [split(l) for l in eachline(joinpath(TRITON22_DIR, s[5] * ".txt")) if !startswith(l, "#")]
    t = Epoch.(String.(getindex.(rows, 1)))
    k = trues(length(t))
    t1 === nothing || (k .&= t .>= Epoch(t1))
    t2 === nothing || (k .&= t .<= Epoch(t2))
    return LightCurve(t[k], parse.(Float64, getindex.(rows, 2))[k]; σ=parse.(Float64, getindex.(rows, 3))[k],
                      exptime=s[7], λ=s[9], Δλ=s[10], name=name)
end

"""
    triton22_event(; t1, t2) -> Event

The occultation of 2022 October 6 with the three light curves (by default 14:35–14:46 UTC).
"""
function triton22_event(; t1="2022-10-06T14:35:00", t2="2022-10-06T14:46:00", body=triton22_body())
    ev = Event(triton22_star(), body, TRITON22_CA; window=1200, name="Triton, 2022-10-06")
    for s in TRITON22_STATIONS
        push!(ev, Chord(s[1], triton22_observer(s[1]), triton22_lightcurve(s[1]; t1=t1, t2=t2)))
    end
    return ev
end
