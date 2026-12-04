# Stellar occultation by 29P/Schwassmann–Wachmann 1 on 2022 December 5 (SOAR)
#
# C. L. Pereira et al., "Centaur 29P/Schwassmann–Wachmann 1 and its near-nucleus environment from a
# stellar occultation", Phil. Trans. R. Soc. A 383 (2025), preprint arXiv:2411.16358: one chord,
# observed with the 4.1 m SOAR telescope (Cerro Pachón, Chile), 0.5 s exposures, GPS timing. The
# light curve (CDS J/other/RSPTA/383.189) is in 29p_cds/ (see its README.md). The star, the timings
# and the results are from the preprint (Sections 2–6, Table 1).
# Ephemeris: JPL Horizons (record 90000396, the 2022 solution of 29P), stored in
# 29p_horizons_20221205.txt; the paper used the Lucky Star NIMAv2 ephemeris.
#
# Notes:
# * The coordinates of SOAR are not given in the paper; the observatory's position is used
#   (30°14′16.8″ S, 70°44′01.4″ W, 2713 m).
# * The star (Gaia DR3 888441442906065536, G = 16.95) is taken from Gaia DR3 (epoch 2016.0);
#   apparent diameter 0.003 mas (paper).
# * The contact times of the paper's text are 0.50 s earlier than the times of the published
#   light curve and model (see 29p_cds/README.md).

using Occultations

const P29_DIR = joinpath(@__DIR__, "29p_cds")

"Published results of Pereira et al. (2025)."
const P29_PAPER = (
    immersion="2022-12-05T08:11:23.00", immersion_err=0.06,     # box fit (Sect. 3)
    emersion="2022-12-05T08:11:26.64", emersion_err=0.07,
    duration=(3.65, 0.09), chord_km=(54.2, 1.3), chi2pdf=0.902, n_points=40,
    dust_tau=(0.18, 0.02),          # dust before the immersion, a "semi-transparent screen" (Sect. 5), "taking into account the Airy diffraction"
    dust_height_km=23.4,            # its minimum extent above the limb
    chord_with_dust_km=51.7,        # nucleus chord of the fit with dust
    radius=32.3,                    # km, equivalent radius (Spitzer), used for the circle fits
    centre_south=(-6.8, 0.7, -71.6, 1.1),   # f, σf, g, σg [km] (NIMAv2 ephemeris)
    centre_north=(-4.4, 0.7, -38.7, 1.1),
    ca_time="2022-12-05T08:11:24.8",        # local closest approach, epoch of Table 1
    astrometry_north=("06 50 43.9298", "+29 23 46.4766"), astrometry_south=("06 50 43.9299", "+29 23 46.4678"),
    astrometry_err=(0.5, 0.6),              # mas
    E_limit=2.3, p_limit=0.3,               # 3σ upper limits, full resolution (Sect. 6)
    features=[(1715.0, 2.8, 3.6), (1730.0, 2.4, 3.0)],              # r [km], E′ [km], σ (single points)
    features_25km=[(1352.3, 29.4, 0.11), (1796.8, 28.0, 0.13)],     # r [km], width [km], τ (25-km bins)
    velocity=14.8,                          # km/s, geocentric
    distance_au=5.16,
)

"Gaia DR3 888441442906065536 (catalogue values), apparent diameter 0.003 mas (paper)."
p29_star() = Star(102.68285609824393, 29.396636270149227; name="Gaia DR3 888441442906065536",
                  source_id="888441442906065536", epoch=2016.0, pmra=-0.64457, pmdec=-1.92314, parallax=0.35042,
                  ra_err=0.0695, dec_err=0.0633, pmra_err=0.0883, pmdec_err=0.0737,
                  mag=Dict("G" => 16.951, "BP" => 17.302, "RP" => 16.423), diameter=0.003)

"Ephemeris of 29P from the stored Horizons table."
function p29_ephemeris()
    rows = [split(l) for l in eachline(joinpath(@__DIR__, "29p_horizons_20221205.txt")) if !startswith(l, "#")]
    return EphemTable([r[1] for r in rows], parse.(Float64, getindex.(rows, 2)), parse.(Float64, getindex.(rows, 3)),
                      parse.(Float64, getindex.(rows, 4)); name="29P")
end

"29P as a `Body` with the equivalent radius 32.3 km."
p29_body(eph=p29_ephemeris()) = Body("29P", eph; radius=P29_PAPER.radius)

"SOAR (position of the observatory; not given in the paper)."
p29_soar() = Observer("SOAR", "-70 44 01.4", "-30 14 16.8", 2713.0)

"""
    p29_lightcurve(; t1, t2, table="soarn") -> LightCurve

The SOAR light curve from the CDS table (times: mid-exposure, UTC), optionally restricted to the
epochs `t1` … `t2`; `model=true` returns the authors' model (`Ffit`) instead of the data.
"""
function p29_lightcurve(; t1=nothing, t2=nothing, table="soarn", model::Bool=false)
    rows = [split(l, '\t') for l in eachline(joinpath(P29_DIR, table * ".tsv")) if occursin(r"^\s+\d", l)]
    t = parse.(Float64, getindex.(rows, 3))
    f = parse.(Float64, getindex.(rows, model ? 5 : 4))
    tref = Epoch("2022-12-05T00:00:00")
    k = trues(length(t))
    t1 === nothing || (k .&= t .>= Epoch(t1) - tref)
    t2 === nothing || (k .&= t .<= Epoch(t2) - tref)
    return LightCurve(t[k], f[k]; tref=tref, exptime=0.5, λ=0.65, Δλ=0.4, name=model ? "SOAR (paper's model)" : "SOAR")
end

"""
    p29_event(lc=p29_lightcurve(); kw...) -> Event

The occultation with the SOAR chord built from the light curve `lc`.
"""
function p29_event(lc=p29_lightcurve(); body=p29_body())
    ev = Event(p29_star(), body, P29_PAPER.ca_time; window=900, name="29P, 2022-12-05")
    push!(ev, Chord("SOAR", p29_soar(), lc))
    return ev
end
